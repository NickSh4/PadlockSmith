"""Step 5: Results — browse designed probes (Apple Glass UI)."""
from __future__ import annotations
import tkinter as tk
from tkinter import ttk
import customtkinter as ctk
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton


class ResultsStep(ctk.CTkFrame):
    """Display pipeline results in an interactive table with filtering."""

    COLUMNS = [
        ("gene",   "Gene",    80),
        ("probe",  "Probe #", 60),
        ("score",  "Score",   65),
        ("tm5",    "Tm 5\u2032",   55),
        ("tm3",    "Tm 3\u2032",   55),
        ("gc5",    "GC 5\u2032",   55),
        ("gc3",    "GC 3\u2032",   55),
        ("kmer",   "K-mer",   55),
        ("blast",  "BLAST",   55),
        ("length", "Length",  55),
        ("qc",     "QC",      50),
    ]

    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app
        self._all_rows: list[dict] = []
        self._filtered_rows: list[dict] = []

        # Header
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=28, pady=(20, 0))

        ctk.CTkLabel(header, text="Results",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w")
        ctk.CTkLabel(header, text="Browse designed probes. Click a row for details.",
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w").pack(anchor="w", pady=(4, 12))

        # ── Filter bar (glass card) ──
        filter_card = GlassCard(self)
        filter_card.pack(fill="x", padx=28, pady=(0, 8))

        frow = ctk.CTkFrame(filter_card, fg_color="transparent")
        frow.pack(fill="x", padx=16, pady=10)

        ctk.CTkLabel(frow, text="Gene:", font=FONTS["body"],
                     text_color=p["text"]).pack(side="left", padx=(0, 8))
        self.gene_var = tk.StringVar(value="All")
        self.gene_menu = ctk.CTkOptionMenu(
            frow, variable=self.gene_var,
            values=["All"], width=140,
            fg_color=p["surface"], button_color=p["accent"],
            button_hover_color=p["accent_hover"],
            text_color=p["text"], font=FONTS["body"],
            corner_radius=8,
            command=lambda _: self._apply_filter(),
        )
        self.gene_menu.pack(side="left", padx=(0, 16))

        self.qc_var = tk.BooleanVar(value=False)
        ctk.CTkCheckBox(frow, text="QC pass only",
                        variable=self.qc_var, font=FONTS["body"],
                        fg_color=p["accent"], border_color=p["glass_border"],
                        text_color=p["text"], corner_radius=6,
                        checkbox_width=20, checkbox_height=20,
                        command=self._apply_filter).pack(side="left")

        self.count_var = tk.StringVar(value="")
        ctk.CTkLabel(frow, textvariable=self.count_var,
                     font=FONTS["caption"], text_color=p["text_tertiary"]).pack(side="right")

        # ── Treeview (inside glass card for border effect) ──
        tree_card = GlassCard(self)
        tree_card.pack(fill="both", expand=True, padx=28, pady=(0, 4))

        # We use standard ttk.Treeview styled to match glass theme
        style = ttk.Style()
        style.theme_use("clam")
        style.configure("Glass.Treeview",
                        background=p["glass"],
                        foreground=p["text"],
                        fieldbackground=p["glass"],
                        rowheight=30,
                        font=FONTS["mono"],
                        borderwidth=0)
        style.configure("Glass.Treeview.Heading",
                        background=p["surface"],
                        foreground=p["text"],
                        font=(*FONTS["body"][:2], "bold"),
                        borderwidth=0,
                        relief="flat")
        style.map("Glass.Treeview",
                  background=[("selected", p["row_selected"])],
                  foreground=[("selected", p["accent"])])

        cols = [c[0] for c in self.COLUMNS]
        self.tree = ttk.Treeview(tree_card, columns=cols, show="headings",
                                  selectmode="browse", style="Glass.Treeview")
        for col_id, heading, width in self.COLUMNS:
            self.tree.heading(col_id, text=heading,
                              command=lambda c=col_id: self._sort_by(c))
            self.tree.column(col_id, width=width, minwidth=40)

        vsb = ttk.Scrollbar(tree_card, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=vsb.set)
        self.tree.pack(side="left", fill="both", expand=True, padx=(8, 0), pady=8)
        vsb.pack(side="right", fill="y", pady=8, padx=(0, 4))

        self.tree.bind("<<TreeviewSelect>>", self._on_row_select)

        # ── Detail panel ──
        self.detail_var = tk.StringVar(value="Select a probe to see details.")
        detail = ctk.CTkLabel(self, textvariable=self.detail_var,
                              font=FONTS["mono_small"],
                              text_color=p["text_secondary"],
                              wraplength=700, justify="left",
                              anchor="w")
        detail.pack(anchor="w", padx=28, pady=(4, 4))

        # ── Nav ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))

        GlassButton(nav, text="\u2190  Back", accent=False,
                    command=self.app.go_prev, width=90).pack(side="left")
        GlassButton(nav, text="Next: Export  \u2192",
                    command=self._go_next, width=160).pack(side="right")

        self._sort_col = "score"
        self._sort_reverse = True

    # ── Data loading ──

    def on_show(self):
        result = getattr(self.app, "pipeline_result", None)
        if result is None or not result.candidates:
            self.count_var.set("No results available.")
            return
        self._build_rows(result.candidates)
        self._populate_gene_filter()
        self._apply_filter()

    def _build_rows(self, candidates):
        self._all_rows = []
        gene_counters: dict[str, int] = {}
        for c in candidates:
            gene = c.target.gene_symbol
            gene_counters[gene] = gene_counters.get(gene, 0) + 1
            self._all_rows.append({
                "gene": gene,
                "probe": gene_counters[gene],
                "score": f"{c.score.total:.3f}",
                "tm5": f"{c.arm5_tm:.1f}",
                "tm3": f"{c.arm3_tm:.1f}",
                "gc5": f"{c.arm5_gc:.2f}",
                "gc3": f"{c.arm3_gc:.2f}",
                "kmer": self._bool(c.qc_report.kmer_pass),
                "blast": self._bool(c.qc_report.blast_pass),
                "length": str(c.total_length),
                "qc": "\u2713" if c.passes_qc else "\u2717",
                "_candidate": c,
                "_score_val": c.score.total,
                "_passes_qc": c.passes_qc,
            })

    @staticmethod
    def _bool(val):
        return "-" if val is None else ("\u2713" if val else "\u2717")

    def _populate_gene_filter(self):
        genes = sorted(set(r["gene"] for r in self._all_rows))
        vals = ["All"] + genes
        self.gene_menu.configure(values=vals)
        self.gene_var.set("All")

    # ── Filtering / Sorting ──

    def _apply_filter(self):
        gene_f = self.gene_var.get()
        qc_only = self.qc_var.get()
        self._filtered_rows = [
            r for r in self._all_rows
            if (gene_f == "All" or r["gene"] == gene_f)
            and (not qc_only or r["_passes_qc"])
        ]
        self._sort_rows()
        self._refresh_tree()
        self.count_var.set(f"{len(self._filtered_rows)} / {len(self._all_rows)} probes")

    def _sort_by(self, col):
        if self._sort_col == col:
            self._sort_reverse = not self._sort_reverse
        else:
            self._sort_col = col
            self._sort_reverse = (col == "score")
        self._sort_rows()
        self._refresh_tree()

    def _sort_rows(self):
        col, rev = self._sort_col, self._sort_reverse
        def key(r):
            v = r.get(col, "")
            try:
                return float(v)
            except (ValueError, TypeError):
                return str(v).lower()
        self._filtered_rows.sort(key=key, reverse=rev)

    def _refresh_tree(self):
        self.tree.delete(*self.tree.get_children())
        col_ids = [c[0] for c in self.COLUMNS]
        p = get_palette()
        for i, row in enumerate(self._filtered_rows):
            values = [row.get(c, "") for c in col_ids]
            tag = "pass" if row["_passes_qc"] else "fail"
            self.tree.insert("", "end", iid=str(i), values=values, tags=(tag,))

        self.tree.tag_configure("pass", foreground=p["green"])
        self.tree.tag_configure("fail", foreground=p["red"])

    # ── Detail ──

    def _on_row_select(self, event):
        sel = self.tree.selection()
        if not sel:
            return
        idx = int(sel[0])
        if idx >= len(self._filtered_rows):
            return
        c = self._filtered_rows[idx]["_candidate"]
        lines = [
            f"Gene: {c.target.gene_symbol}  |  Transcript: {c.target.transcript_id}",
            f"Protocol: {c.protocol.value}  |  Score: {c.score.total:.4f}",
            f"5\u2032 arm ({len(c.arm5)} nt): {c.arm5}   Tm={c.arm5_tm:.1f}\u00b0C  GC={c.arm5_gc:.2f}",
            f"3\u2032 arm ({len(c.arm3)} nt): {c.arm3}   Tm={c.arm3_tm:.1f}\u00b0C  GC={c.arm3_gc:.2f}",
            f"Junction: pos={c.junction_pos}  shift={c.junction_shift}",
            f"Barcode: {c.lbar_id}  |  Anchor: {c.anchor_name}  |  Length: {c.total_length} nt",
        ]
        if c.qc_errors:
            lines.append(f"QC errors: {'; '.join(c.qc_errors)}")
        if c.qc_warnings:
            lines.append(f"Warnings: {'; '.join(c.qc_warnings)}")
        self.detail_var.set("\n".join(lines))

    def _go_next(self):
        self.app.mark_step_done("results")
        self.app.go_next()
