"""Step 2: Gene List — paste genes, fetch transcripts (Apple Glass UI)."""
from __future__ import annotations
import tkinter as tk
import customtkinter as ctk
import threading
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton, LogPanel
from core.pipeline import fetch_sequences_for_genes
from core.regions import build_designable_regions
from data.models import Protocol, TranscriptSource


class GenesStep(ctk.CTkFrame):
    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app
        self._cancel_event: threading.Event | None = None

        # Header
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=28, pady=(20, 0))

        ctk.CTkLabel(header, text="Gene List",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w")
        ctk.CTkLabel(header, text="Paste gene symbols (one per line) or load from a file.",
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w").pack(anchor="w", pady=(4, 12))

        # ── Gene text area inside glass card ──
        card = GlassCard(self, title="Gene Symbols")
        card.pack(fill="both", expand=True, padx=28, pady=(0, 8))

        self.gene_text = tk.Text(card, height=10, wrap="word",
                                  bg=p["glass"],
                                  fg=p["text"],
                                  insertbackground=p["accent"],
                                  font=FONTS["mono"],
                                  borderwidth=0, highlightthickness=0,
                                  padx=16, pady=12, relief="flat")
        self.gene_text.insert("1.0", "PDGFRA\nACTA2\nVIM\nGAPDH\nACTB")
        self.gene_text.pack(fill="both", expand=True, padx=4, pady=(4, 8))

        # ── Buttons row ──
        btn_row = ctk.CTkFrame(self, fg_color="transparent")
        btn_row.pack(fill="x", padx=28, pady=(0, 8))

        GlassButton(btn_row, text="Load from file...", accent=False,
                    command=self._load_file, width=140).pack(side="left", padx=(0, 8))
        GlassButton(btn_row, text="Clear", accent=False,
                    command=self._clear, width=70).pack(side="left")

        self.cancel_btn = GlassButton(btn_row, text="Cancel", accent=False,
                                       command=self._cancel, width=80)
        self.cancel_btn.pack(side="right", padx=(8, 0))
        self.cancel_btn.configure(state="disabled")

        self.fetch_btn = GlassButton(btn_row, text="Fetch Sequences",
                                      command=self._fetch, width=160)
        self.fetch_btn.pack(side="right")

        # ── Progress bar (determinate) ──
        self.progress = ctk.CTkProgressBar(self, mode="determinate",
                                            progress_color=get_palette()["accent"],
                                            fg_color=get_palette()["surface"],
                                            corner_radius=4, height=4)
        self.progress.set(0)
        # hidden initially

        # ── Summary ──
        self.summary_var = tk.StringVar(value="")
        ctk.CTkLabel(self, textvariable=self.summary_var,
                     font=FONTS["body"], text_color=p["text"],
                     anchor="w").pack(anchor="w", padx=28, pady=2)

        # ── Log panel ──
        self.log = LogPanel(self, height=100)
        self.log.pack(fill="x", padx=28, pady=(4, 8))

        # ── Nav ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))

        GlassButton(nav, text="\u2190  Back", accent=False,
                    command=self.app.go_prev, width=90).pack(side="left")
        self.next_btn = GlassButton(nav, text="Next: Parameters  \u2192",
                                     command=self._go_next, width=180)
        self.next_btn.configure(state="disabled")
        self.next_btn.pack(side="right")

    # ── Helpers ──

    def _safe_after(self, callback):
        """Schedule callback on main thread only if widget still exists."""
        try:
            if self.winfo_exists():
                self.after(0, callback)
        except tk.TclError:
            pass  # widget destroyed

    def _get_gene_list(self) -> list[str]:
        raw = self.gene_text.get("1.0", "end").strip()
        genes = []
        for line in raw.splitlines():
            g = line.strip().strip(",").strip()
            if g and not g.startswith("#"):
                genes.append(g)
        return genes

    def _load_file(self):
        from tkinter import filedialog
        path = filedialog.askopenfilename(
            title="Load gene list",
            filetypes=[("Text files", "*.txt"), ("CSV files", "*.csv"),
                       ("All files", "*.*")]
        )
        if not path:
            return
        try:
            with open(path, "r") as f:
                content = f.read()
            self.gene_text.delete("1.0", "end")
            lines = content.strip().splitlines()
            genes = [parts[0].strip()
                     for line in lines
                     for parts in [line.split(",")]
                     if parts[0].strip() and not parts[0].strip().startswith("#")]
            self.gene_text.insert("1.0", "\n".join(genes))
            self.log.log(f"Loaded {len(genes)} genes from {path}")
        except Exception as e:
            self.log.log(f"Error loading file: {e}")

    def _clear(self):
        self.gene_text.delete("1.0", "end")
        self.summary_var.set("")

    def _cancel(self):
        if self._cancel_event:
            self._cancel_event.set()
            self.cancel_btn.configure(state="disabled")
            self.log.log("Cancelling...")

    def _fetch(self):
        genes = self._get_gene_list()
        if not genes:
            self.log.log("No genes entered.")
            return

        self._cancel_event = threading.Event()
        self.fetch_btn.configure(state="disabled")
        self.cancel_btn.configure(state="normal")
        self.progress.set(0)
        self.progress.pack(fill="x", padx=28, pady=4)
        self.log.clear()
        self.log.log(f"Fetching sequences for {len(genes)} genes...")

        proj = self.app.project
        source = (proj.transcript_source.value
                  if isinstance(proj.transcript_source, TranscriptSource)
                  else proj.transcript_source)

        cancel_evt = self._cancel_event

        def _on_gene_progress(i: int, n: int):
            frac = (i + 1) / n if n else 1.0
            def _update(f=frac, idx=i, tot=n):
                self.progress.set(f)
                self.summary_var.set(f"Fetching gene {idx + 1}/{tot}...")
            self._safe_after(_update)

        def _worker():
            try:
                all_seqs, found, not_found = fetch_sequences_for_genes(
                    gene_symbols=genes,
                    species=proj.species,
                    transcript_source=source,
                    local_fasta_path=proj.local_fasta_path,
                    on_progress=lambda msg: self._safe_after(lambda m=msg: self.log.log(m)),
                    on_gene_progress=_on_gene_progress,
                    cancel_event=cancel_evt,
                )
                if cancel_evt.is_set():
                    self._safe_after(self._on_cancelled)
                    return
                region_info = {}
                for gene in found:
                    regions = build_designable_regions(gene, all_seqs[gene])
                    region_info[gene] = len(regions)
                self._safe_after(lambda: self._on_done(all_seqs, found, not_found, region_info))
            except Exception as e:
                self._safe_after(lambda: self._on_error(str(e)))

        threading.Thread(target=_worker, daemon=True).start()

    def _on_done(self, all_seqs, found, not_found, region_info):
        self.progress.set(1.0)
        self.progress.pack_forget()
        self.fetch_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self._cancel_event = None
        self.app.gene_sequences = all_seqs

        total = len(found) + len(not_found)
        self.summary_var.set(
            f"\u2713 {len(found)}/{total} genes found  \u2022  "
            f"{sum(region_info.values())} designable regions"
        )
        if not_found:
            self.log.log(f"Not found: {', '.join(not_found)}")
        for gene, n in region_info.items():
            self.log.log(f"  {gene}: {n} region(s)")
        self.log.log(f"\nReady for design.")

        if found:
            self.next_btn.configure(state="normal")
            self.app.mark_step_done("genes")

    def _on_error(self, msg):
        self.progress.set(0)
        self.progress.pack_forget()
        self.fetch_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self._cancel_event = None
        self.log.log(f"ERROR: {msg}")
        self.app.mark_step_error("genes")

    def _on_cancelled(self):
        self.progress.set(0)
        self.progress.pack_forget()
        self.fetch_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self._cancel_event = None
        self.summary_var.set("Fetch cancelled.")
        self.log.log("Fetch cancelled by user.")

    def _go_next(self):
        self.app.go_next()

    def on_show(self):
        pass
