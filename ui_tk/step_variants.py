"""Step 2b: Variant Input — HGVS text and structured table for allele-specific probes.

Allows users to enter variants in HGVS coding DNA notation (e.g. KRAS c.35G>A)
or via a structured table. Each variant gets a per-row WT toggle. When the user
clicks "Parse & Validate", variants are parsed and mapped, then stored on
`self.app.parsed_variants` for the Design step to pick up.
"""
from __future__ import annotations
import tkinter as tk
import customtkinter as ctk
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton, LogPanel


class VariantsStep(ctk.CTkFrame):
    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app
        self._parsed = []       # list[VariantSpec]
        self._table_rows = []   # list of (frame, gene_var, pos_var, ref_var, alt_var, protein_var, wt_var)
        self._input_mode = "text"  # "text" or "table"

        # ── Header ──
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=28, pady=(20, 0))

        ctk.CTkLabel(header, text="Variant Input",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w")
        ctk.CTkLabel(header,
                     text="Enter SNVs in HGVS notation or use the structured table. "
                          "The junction will be locked at the variant position.",
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w", wraplength=700).pack(anchor="w", pady=(4, 12))

        # ── Mode toggle ──
        mode_row = ctk.CTkFrame(self, fg_color="transparent")
        mode_row.pack(fill="x", padx=28, pady=(0, 8))

        self._mode_var = tk.StringVar(value="text")
        ctk.CTkLabel(mode_row, text="Input mode:",
                     font=FONTS["body"], text_color=p["text_secondary"]
                     ).pack(side="left", padx=(0, 8))
        self._seg = ctk.CTkSegmentedButton(
            mode_row,
            values=["HGVS Text", "Structured Table"],
            font=FONTS["body"],
            fg_color=p["glass"],
            selected_color=p["accent"],
            unselected_color=p["surface"],
            corner_radius=10,
            command=self._on_mode_switch,
        )
        self._seg.set("HGVS Text")
        self._seg.pack(side="left")

        # ── Content frames (text / table) ──
        self._content_area = ctk.CTkFrame(self, fg_color="transparent")
        self._content_area.pack(fill="both", expand=True, padx=28, pady=(0, 4))

        # --- Text mode ---
        self._text_card = GlassCard(self._content_area, title="HGVS Notation (one variant per line)")
        self._text_card.pack(fill="both", expand=True)

        self.variant_text = tk.Text(
            self._text_card, height=8, wrap="word",
            bg=p["glass"], fg=p["text"],
            insertbackground=p["accent"],
            font=FONTS["mono"],
            borderwidth=0, highlightthickness=0,
            padx=16, pady=12, relief="flat",
        )
        self.variant_text.insert("1.0",
            "# Examples — edit or replace:\n"
            "KRAS c.35G>C\n"
            "KRAS kodon 12 (c.34G>T; p.G12C)\n"
            "KRAS kodon 12 (c.35G>A; p.G12D)\n"
        )
        self.variant_text.pack(fill="both", expand=True, padx=4, pady=(4, 8))

        # --- Table mode ---
        self._table_card = GlassCard(self._content_area, title="Structured Variant Table")
        # hidden initially

        self._table_inner = ctk.CTkScrollableFrame(
            self._table_card,
            fg_color="transparent",
            corner_radius=0,
        )
        self._table_inner.pack(fill="both", expand=True, padx=4, pady=(4, 8))

        # Table header row
        hdr = ctk.CTkFrame(self._table_inner, fg_color="transparent")
        hdr.pack(fill="x", padx=4, pady=(0, 4))
        cols = [("Gene", 80), ("CDS pos", 70), ("Ref", 40), ("Alt", 40),
                ("Protein", 90), ("WT?", 40)]
        for label, w in cols:
            ctk.CTkLabel(hdr, text=label, font=FONTS["caption"],
                         text_color=p["text_secondary"], width=w,
                         anchor="w").pack(side="left", padx=2)

        # Initial 3 empty rows
        for _ in range(3):
            self._add_table_row()

        # Table buttons
        tbl_btns = ctk.CTkFrame(self._table_card, fg_color="transparent")
        tbl_btns.pack(fill="x", padx=8, pady=(0, 8))
        GlassButton(tbl_btns, text="+ Add Row", accent=False, width=100,
                    command=self._add_table_row).pack(side="left", padx=(0, 8))
        GlassButton(tbl_btns, text="Remove Last", accent=False, width=110,
                    command=self._remove_last_row).pack(side="left")

        # ── Action buttons ──
        btn_row = ctk.CTkFrame(self, fg_color="transparent")
        btn_row.pack(fill="x", padx=28, pady=(4, 4))

        GlassButton(btn_row, text="Load from file\u2026", accent=False,
                    command=self._load_file, width=140).pack(side="left", padx=(0, 8))
        GlassButton(btn_row, text="Clear", accent=False,
                    command=self._clear, width=70).pack(side="left")

        self.parse_btn = GlassButton(btn_row, text="Parse & Validate",
                                      command=self._parse, width=170)
        self.parse_btn.pack(side="right")

        # ── Summary ──
        self.summary_var = tk.StringVar(value="")
        ctk.CTkLabel(self, textvariable=self.summary_var,
                     font=FONTS["body"], text_color=p["text"],
                     anchor="w").pack(anchor="w", padx=28, pady=2)

        # ── Log ──
        self.log = LogPanel(self, height=100)
        self.log.pack(fill="x", padx=28, pady=(4, 4))

        # ── Nav ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))

        GlassButton(nav, text="\u2190  Back", accent=False,
                    command=self.app.go_prev, width=90).pack(side="left")
        self.next_btn = GlassButton(nav, text="Next: Parameters  \u2192",
                                     command=self._go_next, width=180)
        self.next_btn.configure(state="disabled")
        self.next_btn.pack(side="right")

    # ── Mode switching ──────────────────────────────────────

    def _on_mode_switch(self, value: str):
        if value == "HGVS Text":
            self._input_mode = "text"
            self._table_card.pack_forget()
            self._text_card.pack(fill="both", expand=True)
        else:
            self._input_mode = "table"
            self._text_card.pack_forget()
            self._table_card.pack(fill="both", expand=True)

    # ── Table helpers ───────────────────────────────────────

    def _add_table_row(self):
        p = get_palette()
        row = ctk.CTkFrame(self._table_inner, fg_color="transparent")
        row.pack(fill="x", padx=4, pady=1)

        gene_var = tk.StringVar(value="")
        pos_var = tk.StringVar(value="")
        ref_var = tk.StringVar(value="")
        alt_var = tk.StringVar(value="")
        protein_var = tk.StringVar(value="")
        wt_var = tk.BooleanVar(value=True)

        entry_kw = dict(
            fg_color=p["input_bg"],
            border_color=p["input_border"],
            text_color=p["text"],
            corner_radius=6,
            height=30,
            font=FONTS["mono_small"],
        )

        ctk.CTkEntry(row, textvariable=gene_var, width=80, placeholder_text="KRAS",
                      **entry_kw).pack(side="left", padx=2)
        ctk.CTkEntry(row, textvariable=pos_var, width=70, placeholder_text="35",
                      **entry_kw).pack(side="left", padx=2)
        ctk.CTkEntry(row, textvariable=ref_var, width=40, placeholder_text="G",
                      **entry_kw).pack(side="left", padx=2)
        ctk.CTkEntry(row, textvariable=alt_var, width=40, placeholder_text="A",
                      **entry_kw).pack(side="left", padx=2)
        ctk.CTkEntry(row, textvariable=protein_var, width=90, placeholder_text="p.G12D",
                      **entry_kw).pack(side="left", padx=2)
        ctk.CTkCheckBox(row, variable=wt_var, text="",
                         width=40, height=28,
                         fg_color=p["accent"],
                         border_color=p["input_border"],
                         corner_radius=4).pack(side="left", padx=2)

        self._table_rows.append(
            (row, gene_var, pos_var, ref_var, alt_var, protein_var, wt_var)
        )

    def _remove_last_row(self):
        if len(self._table_rows) > 1:
            row_data = self._table_rows.pop()
            row_data[0].destroy()

    # ── Parsing ─────────────────────────────────────────────

    def _parse(self):
        from core.variants import parse_hgvs_batch, VariantSpec

        self.log.clear()
        self.summary_var.set("")
        variants = []
        errors = []

        if self._input_mode == "text":
            text = self.variant_text.get("1.0", "end").strip()
            if not text:
                self.log.log("No variants entered.")
                return
            variants, errors = parse_hgvs_batch(text)

        else:  # table mode
            for i, (_, gene_var, pos_var, ref_var, alt_var, protein_var, wt_var) in enumerate(self._table_rows):
                gene = gene_var.get().strip().upper()
                pos_str = pos_var.get().strip()
                ref = ref_var.get().strip().upper()
                alt = alt_var.get().strip().upper()
                protein = protein_var.get().strip()

                if not gene and not pos_str:
                    continue  # skip blank rows

                if not gene or not pos_str or not ref or not alt:
                    errors.append(f"Row {i + 1}: incomplete (need Gene, Pos, Ref, Alt)")
                    continue

                try:
                    pos = int(pos_str)
                except ValueError:
                    errors.append(f"Row {i + 1}: CDS position must be a number")
                    continue

                if ref not in "ACGT" or alt not in "ACGT":
                    errors.append(f"Row {i + 1}: Ref/Alt must be A, C, G, or T")
                    continue

                if ref == alt:
                    errors.append(f"Row {i + 1}: Ref and Alt are the same ({ref})")
                    continue

                codon = (pos - 1) // 3 + 1
                v = VariantSpec(
                    gene=gene,
                    cds_pos=pos,
                    ref_base=ref,
                    alt_base=alt,
                    protein_change=protein if protein else "",
                    codon=codon,
                    generate_wt=wt_var.get(),
                )
                variants.append(v)

        # Update WT toggle from table to parsed text variants
        if self._input_mode == "text":
            # Text mode: all default to generate_wt=True (VariantSpec default)
            pass

        # Report errors
        for err in errors:
            self.log.log(f"\u2717 {err}")

        if not variants:
            self.summary_var.set("\u26a0  No valid variants found")
            self.next_btn.configure(state="disabled")
            return

        # Log parsed variants
        self.log.log(f"\nParsed {len(variants)} variant(s):\n")
        for v in variants:
            wt_tag = "  [+WT]" if v.generate_wt else "  [MUT only]"
            self.log.log(f"  \u2713 {v.hgvs}{wt_tag}")

        if errors:
            self.log.log(f"\n\u26a0 {len(errors)} line(s) could not be parsed")

        # Store on app for downstream steps
        self._parsed = variants
        self.app.parsed_variants = variants

        n_wt = sum(1 for v in variants if v.generate_wt)
        total_probes = len(variants) + n_wt  # mut + wt per variant
        self.summary_var.set(
            f"\u2713 {len(variants)} variant(s)  \u2022  "
            f"~{total_probes} probe sets expected (MUT + WT)"
        )

        self.next_btn.configure(state="normal")
        self.app.mark_step_done("variants")
        self.log.log(f"\nReady for design.")

    # ── File loading ────────────────────────────────────────

    def _load_file(self):
        from tkinter import filedialog
        path = filedialog.askopenfilename(
            title="Load variant list",
            filetypes=[("Text files", "*.txt"), ("CSV files", "*.csv"),
                       ("All files", "*.*")]
        )
        if not path:
            return
        try:
            with open(path, "r") as f:
                content = f.read()
            self.variant_text.delete("1.0", "end")
            self.variant_text.insert("1.0", content.strip())
            self.log.log(f"Loaded from {path}")
            # Switch to text mode
            self._seg.set("HGVS Text")
            self._on_mode_switch("HGVS Text")
        except Exception as e:
            self.log.log(f"Error loading file: {e}")

    def _clear(self):
        if self._input_mode == "text":
            self.variant_text.delete("1.0", "end")
        else:
            for row_data in self._table_rows:
                row_data[0].destroy()
            self._table_rows.clear()
            for _ in range(3):
                self._add_table_row()
        self.summary_var.set("")
        self._parsed = []
        self.next_btn.configure(state="disabled")

    # ── Navigation ──────────────────────────────────────────

    def _go_next(self):
        self.app.go_next()

    def on_show(self):
        pass
