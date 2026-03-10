"""Step 5: Design — run the probe design pipeline (Apple Glass UI).

Supports two modes:
  1. Standard pipeline: designs probes for all genes from Gene List step
  2. Variant pipeline: designs allele-specific probes from Variants step

Uses PipelineLogger for SCRINSHOT-style structured output with boxed
step headers, per-gene breakdowns, and summary tables.
"""
from __future__ import annotations
import re
import tkinter as tk
import customtkinter as ctk
import threading
from pathlib import Path
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton, LogPanel
from data.models import Protocol
from core.pipeline import run_pipeline, run_variant_pipeline

_STEP_RE = re.compile(r'Step (\d+)/(\d+)')


class DesignStep(ctk.CTkFrame):
    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app
        self._result = None
        self._cancel_event: threading.Event | None = None

        # Header
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=28, pady=(20, 0))

        ctk.CTkLabel(header, text="Design Probes",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w")
        self._subtitle_var = tk.StringVar(
            value="Run the full design pipeline on your gene list."
        )
        ctk.CTkLabel(header, textvariable=self._subtitle_var,
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w").pack(anchor="w", pady=(4, 16))

        # ── Run + Cancel buttons ──
        btn_row = ctk.CTkFrame(self, fg_color="transparent")
        btn_row.pack(pady=8)

        self.design_btn = GlassButton(btn_row, text="\u25b6  Design Probes",
                                       command=self._run_design, width=220)
        self.design_btn.pack(side="left", padx=(0, 8))

        self.cancel_btn = GlassButton(btn_row, text="Cancel", accent=False,
                                       command=self._cancel, width=100)
        self.cancel_btn.pack(side="left")
        self.cancel_btn.configure(state="disabled")

        # ── Progress (determinate) ──
        self.progress = ctk.CTkProgressBar(self, mode="determinate",
                                            progress_color=p["accent"],
                                            fg_color=p["surface"],
                                            corner_radius=4, height=4)
        self.progress.set(0)
        # hidden initially

        # ── Summary ──
        self.summary_var = tk.StringVar(value="")
        ctk.CTkLabel(self, textvariable=self.summary_var,
                     font=FONTS["subheading"], text_color=p["text"],
                     anchor="w").pack(anchor="w", padx=28, pady=6)

        # ── Log ──
        self.log = LogPanel(self, height=300)
        self.log.pack(fill="both", expand=True, padx=28, pady=(4, 4))

        # ── Log file indicator ──
        self.logfile_var = tk.StringVar(value="")
        ctk.CTkLabel(self, textvariable=self.logfile_var,
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="w").pack(anchor="w", padx=28, pady=(0, 4))

        # ── Nav ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))

        GlassButton(nav, text="\u2190  Back", accent=False,
                    command=self.app.go_prev, width=90).pack(side="left")
        self.next_btn = GlassButton(nav, text="Next: Results  \u2192",
                                     command=self._go_next, width=160)
        self.next_btn.configure(state="disabled")
        self.next_btn.pack(side="right")

    # ── Safe threading helper ────────────────────────────────

    def _safe_after(self, callback):
        """Schedule callback on main thread only if widget still exists."""
        try:
            if self.winfo_exists():
                self.after(0, callback)
        except tk.TclError:
            pass  # widget destroyed

    def _parse_step_progress(self, msg: str):
        """Extract Step X/Y from PipelineLogger output and update progress bar."""
        m = _STEP_RE.search(msg)
        if m:
            step, total = int(m.group(1)), int(m.group(2))
            frac = step / total
            self._safe_after(lambda f=frac: self.progress.set(f))

    def _progress_callback(self, msg: str):
        """Combined progress callback: update bar + log the message."""
        self._parse_step_progress(msg)
        self._safe_after(lambda m=msg: self.log.log(m))

    # ── Controls ─────────────────────────────────────────────

    def _cancel(self):
        if self._cancel_event:
            self._cancel_event.set()
            self.cancel_btn.configure(state="disabled")
            self.log.log("Cancelling...")

    def _get_log_dir(self) -> Path:
        """Return a logs directory next to the project or in user's home."""
        project_dir = getattr(self.app, "project_dir", None)
        if project_dir:
            log_dir = Path(project_dir) / "logs"
        else:
            log_dir = Path.home() / "padlock_designer_logs"
        log_dir.mkdir(parents=True, exist_ok=True)
        return log_dir

    def _has_variants(self) -> bool:
        """Check if user entered variants in the Variants step."""
        variants = getattr(self.app, "parsed_variants", None)
        return bool(variants)

    def _run_design(self):
        # Decide which pipeline to run
        if self._has_variants():
            self._run_variant_design()
        else:
            self._run_standard_design()

    # ── Standard gene-list pipeline ─────────────────────────

    def _run_standard_design(self):
        gene_seqs = getattr(self.app, "gene_sequences", None)
        if not gene_seqs:
            self.log.log("No gene sequences loaded. Go back to the Gene List step.")
            return

        # Params step is index 3 (after variants step)
        params_step = self.app.get_step_frame(3)
        active = params_step.get_active_restraints()

        proto = self.app.project.protocol
        if not isinstance(proto, Protocol):
            proto = Protocol(proto)

        setup_step = self.app.get_step_frame(0)
        run_blast = getattr(setup_step, "blast_var", tk.BooleanVar(value=False)).get()

        self._start_progress("Running standard pipeline...")

        gene_symbols = list(gene_seqs.keys())
        log_dir = self._get_log_dir()
        cancel_evt = self._cancel_event

        def _worker():
            try:
                result = run_pipeline(
                    gene_symbols=gene_symbols,
                    active=active,
                    protocol=proto,
                    species=self.app.project.species,
                    anchor_name=self.app.project.anchor_name,
                    strict=self.app.project.strict_mode,
                    run_blast=run_blast,
                    enable_provenance=True,
                    transcript_source=(
                        self.app.project.transcript_source.value
                        if hasattr(self.app.project.transcript_source, "value")
                        else str(self.app.project.transcript_source)
                    ),
                    local_fasta_path=self.app.project.local_fasta_path,
                    isoform_sequences=gene_seqs,
                    on_progress=self._progress_callback,
                    log_dir=log_dir,
                    cancel_event=cancel_evt,
                )
                if cancel_evt and cancel_evt.is_set():
                    self._safe_after(self._on_cancelled)
                else:
                    self._safe_after(lambda: self._on_done(result))
            except Exception as e:
                self._safe_after(lambda: self._on_error(str(e)))

        threading.Thread(target=_worker, daemon=True).start()

    # ── Variant-specific pipeline ───────────────────────────

    def _run_variant_design(self):
        variants = getattr(self.app, "parsed_variants", [])
        if not variants:
            self.log.log("No parsed variants. Go back to the Variants step.")
            return

        gene_seqs = getattr(self.app, "gene_sequences", None)

        # Params step is index 3
        params_step = self.app.get_step_frame(3)
        active = params_step.get_active_restraints()

        proto = self.app.project.protocol
        if not isinstance(proto, Protocol):
            proto = Protocol(proto)

        setup_step = self.app.get_step_frame(0)
        run_blast = getattr(setup_step, "blast_var", tk.BooleanVar(value=False)).get()

        self._start_progress(
            f"Running variant pipeline for {len(variants)} variant(s)..."
        )

        log_dir = self._get_log_dir()
        cancel_evt = self._cancel_event

        def _worker():
            try:
                result = run_variant_pipeline(
                    variants=variants,
                    active=active,
                    protocol=proto,
                    species=self.app.project.species,
                    anchor_name=self.app.project.anchor_name,
                    run_blast=run_blast,
                    enable_provenance=True,
                    transcript_source=(
                        self.app.project.transcript_source.value
                        if hasattr(self.app.project.transcript_source, "value")
                        else str(self.app.project.transcript_source)
                    ),
                    local_fasta_path=self.app.project.local_fasta_path,
                    isoform_sequences=gene_seqs,
                    on_progress=self._progress_callback,
                    log_dir=log_dir,
                    cancel_event=cancel_evt,
                )
                if cancel_evt and cancel_evt.is_set():
                    self._safe_after(self._on_cancelled)
                else:
                    self._safe_after(lambda: self._on_done(result))
            except Exception as e:
                self._safe_after(lambda: self._on_error(str(e)))

        threading.Thread(target=_worker, daemon=True).start()

    # ── Shared helpers ──────────────────────────────────────

    def _start_progress(self, msg: str = "Running..."):
        self._cancel_event = threading.Event()
        self.design_btn.configure(state="disabled")
        self.cancel_btn.configure(state="normal")
        self.progress.set(0)
        self.progress.pack(fill="x", padx=28, pady=4)
        self.log.clear()
        self.summary_var.set(msg)
        self.logfile_var.set("")

    def _on_done(self, result):
        self.progress.set(1.0)
        self.progress.pack_forget()
        self.design_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self._cancel_event = None
        self._result = result
        self.app.pipeline_result = result

        n_total = len(result.candidates)
        n_pass = sum(1 for c in result.candidates if c.passes_qc)
        n_genes = len(set(c.target.gene_symbol for c in result.candidates))

        # Show log file location
        if result.log_file:
            self.logfile_var.set(f"\u2022 Log saved: {result.log_file}")

        if result.success and n_total > 0:
            self.summary_var.set(
                f"\u2713  {n_total} probes  \u2022  {n_pass} passing QC  \u2022  {n_genes} genes"
            )
            self.next_btn.configure(state="normal")
            self.app.mark_step_done("design")
        else:
            self.summary_var.set(f"\u26a0  {n_total} candidates found")
            if not result.success:
                self.app.mark_step_error("design")

    def _on_error(self, msg):
        self.progress.set(0)
        self.progress.pack_forget()
        self.design_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self._cancel_event = None
        self.log.log(f"FATAL ERROR: {msg}")
        self.summary_var.set("\u2717  Design failed")
        self.app.mark_step_error("design")

    def _on_cancelled(self):
        self.progress.set(0)
        self.progress.pack_forget()
        self.design_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self._cancel_event = None
        self.summary_var.set("Design cancelled.")
        self.log.log("Pipeline cancelled by user.")

    def _go_next(self):
        self.app.go_next()

    def on_show(self):
        """Update subtitle based on whether variants are available."""
        if self._has_variants():
            n = len(self.app.parsed_variants)
            self._subtitle_var.set(
                f"Variant mode: {n} variant(s) loaded. "
                f"Junction will be locked at each variant position."
            )
        else:
            self._subtitle_var.set(
                "Run the full design pipeline on your gene list."
            )
