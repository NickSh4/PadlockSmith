"""Structured pipeline logger — SCRINSHOT-style step-by-step output.

Produces formatted log output with:
- Boxed step headers (numbered, timestamped)
- Indented sub-steps and per-gene breakdowns
- Summary tables at pipeline completion
- Dual output: file + callback for UI integration

Inspired by oligo-designer-toolsuite pipeline logging style.
"""
from __future__ import annotations
import logging
import time
import datetime
from pathlib import Path
from typing import Callable, Optional

# ── Box-drawing characters ──────────────────────────────────

BOX_TL = "\u250c"  # ┌
BOX_TR = "\u2510"  # ┐
BOX_BL = "\u2514"  # └
BOX_BR = "\u2518"  # ┘
BOX_H  = "\u2500"  # ─
BOX_V  = "\u2502"  # │
BOX_LT = "\u251c"  # ├
BOX_RT = "\u2524"  # ┤
CHECK  = "\u2713"  # ✓
CROSS  = "\u2717"  # ✗
WARN   = "\u26a0"  # ⚠
DOT    = "\u2022"  # •
ARROW  = "\u2192"  # →


class PipelineLogger:
    """Structured logger for the probe design pipeline.

    Usage:
        log = PipelineLogger(log_dir="./logs", on_message=ui_callback)
        log.pipeline_start("KOD", "Homo sapiens", 5)
        log.step_start(1, "Fetching transcript sequences")
        log.info("Fetched 3 transcripts for TP53")
        log.step_end(1, success=True)
        ...
        log.pipeline_end(results)
    """

    def __init__(
        self,
        log_dir: str | Path | None = None,
        on_message: Callable[[str], None] | None = None,
        log_level: int = logging.INFO,
    ):
        self._on_message = on_message
        self._step_times: dict[int, float] = {}
        self._pipeline_start_time: float = 0.0
        self._messages: list[str] = []

        # Python logger for file output
        self._logger = logging.getLogger("padlock_designer.pipeline")
        self._logger.setLevel(log_level)
        self._logger.handlers.clear()

        # Console handler only without a callback; callers that pass one already print it.
        if on_message is None:
            console = logging.StreamHandler()
            console.setLevel(log_level)
            console.setFormatter(logging.Formatter("%(message)s"))
            self._logger.addHandler(console)

        # File handler (if log_dir provided)
        self._log_file: Path | None = None
        if log_dir:
            log_path = Path(log_dir)
            log_path.mkdir(parents=True, exist_ok=True)
            ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
            self._log_file = log_path / f"pipeline_{ts}.log"
            fh = logging.FileHandler(self._log_file, encoding="utf-8")
            fh.setLevel(log_level)
            fh.setFormatter(logging.Formatter(
                "%(asctime)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
            ))
            self._logger.addHandler(fh)

    @property
    def log_file(self) -> Path | None:
        return self._log_file

    @property
    def messages(self) -> list[str]:
        return list(self._messages)

    # ── Output methods ──────────────────────────────────────

    def _emit(self, msg: str):
        """Write to all outputs."""
        self._messages.append(msg)
        self._logger.info(msg)
        if self._on_message:
            try:
                self._on_message(msg)
            except Exception:
                pass

    # ── Pipeline lifecycle ──────────────────────────────────

    def pipeline_start(self, protocol: str, species: str, n_genes: int):
        """Log pipeline header."""
        self._pipeline_start_time = time.time()
        now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        w = 62

        self._emit("")
        self._emit(f"{BOX_TL}{BOX_H * w}{BOX_TR}")
        self._emit(f"{BOX_V}  {'PADLOCK PROBE DESIGNER v3':^{w-2}}{BOX_V}")
        self._emit(f"{BOX_LT}{BOX_H * w}{BOX_RT}")
        self._emit(f"{BOX_V}  Protocol:  {protocol:<{w-14}}{BOX_V}")
        self._emit(f"{BOX_V}  Species:   {species:<{w-14}}{BOX_V}")
        self._emit(f"{BOX_V}  Genes:     {str(n_genes):<{w-14}}{BOX_V}")
        self._emit(f"{BOX_V}  Started:   {now:<{w-14}}{BOX_V}")
        self._emit(f"{BOX_BL}{BOX_H * w}{BOX_BR}")
        self._emit("")

    def pipeline_end(self, n_probes: int, n_genes_found: int,
                     n_genes_not_found: int, n_genes_no_consensus: int,
                     n_qc_pass: int):
        """Log pipeline summary table."""
        elapsed = time.time() - self._pipeline_start_time
        w = 62

        self._emit("")
        self._emit(f"{BOX_TL}{BOX_H * w}{BOX_TR}")
        self._emit(f"{BOX_V}  {'PIPELINE COMPLETE':^{w-2}}{BOX_V}")
        self._emit(f"{BOX_LT}{BOX_H * w}{BOX_RT}")
        self._emit(f"{BOX_V}  Genes found:          {n_genes_found:<{w-26}}{BOX_V}")
        self._emit(f"{BOX_V}  Genes not found:      {n_genes_not_found:<{w-26}}{BOX_V}")
        self._emit(f"{BOX_V}  Genes no consensus:   {n_genes_no_consensus:<{w-26}}{BOX_V}")
        self._emit(f"{BOX_V}  Total probes:         {n_probes:<{w-26}}{BOX_V}")
        self._emit(f"{BOX_V}  QC passing:           {n_qc_pass:<{w-26}}{BOX_V}")
        self._emit(f"{BOX_V}  Elapsed:              {_fmt_time(elapsed):<{w-26}}{BOX_V}")
        self._emit(f"{BOX_BL}{BOX_H * w}{BOX_BR}")

        if self._log_file:
            self._emit(f"\n{DOT} Full log saved to: {self._log_file}")

    # ── Step lifecycle ──────────────────────────────────────

    def step_start(self, step_num: int, title: str, total_steps: int = 7):
        """Log a major pipeline step header."""
        self._step_times[step_num] = time.time()
        bar = BOX_H * 50
        self._emit(f"\n{BOX_TL}{bar}")
        self._emit(f"{BOX_V}  Step {step_num}/{total_steps}: {title}")
        self._emit(f"{BOX_BL}{bar}")

    def step_end(self, step_num: int, success: bool = True, summary: str = ""):
        """Log step completion with timing."""
        elapsed = time.time() - self._step_times.get(step_num, time.time())
        icon = CHECK if success else CROSS
        status = "done" if success else "FAILED"
        msg = f"  {icon} Step {step_num} {status} ({_fmt_time(elapsed)})"
        if summary:
            msg += f" — {summary}"
        self._emit(msg)

    # ── Message levels ──────────────────────────────────────

    def info(self, msg: str):
        """Normal info message (indented)."""
        self._emit(f"  {DOT} {msg}")

    def detail(self, msg: str):
        """Detail/sub-info (double-indented)."""
        self._emit(f"      {msg}")

    def gene_result(self, gene: str, n_candidates: int, n_selected: int):
        """Log per-gene probe design result."""
        if n_candidates > 0:
            self._emit(f"  {CHECK} {gene}: {n_candidates} candidates {ARROW} {n_selected} selected")
        else:
            self._emit(f"  {CROSS} {gene}: no candidates generated")

    def success(self, msg: str):
        """Success message."""
        self._emit(f"  {CHECK} {msg}")

    def warning(self, msg: str):
        """Warning message."""
        self._emit(f"  {WARN} {msg}")

    def error(self, msg: str):
        """Error message."""
        self._emit(f"  {CROSS} {msg}")

    def table(self, headers: list[str], rows: list[list[str]]):
        """Log a simple aligned table."""
        if not rows:
            return
        # Compute column widths
        widths = [len(h) for h in headers]
        for row in rows:
            for i, cell in enumerate(row):
                if i < len(widths):
                    widths[i] = max(widths[i], len(str(cell)))

        # Header
        hdr = "  " + "  ".join(h.ljust(widths[i]) for i, h in enumerate(headers))
        sep = "  " + "  ".join(BOX_H * widths[i] for i in range(len(headers)))
        self._emit(hdr)
        self._emit(sep)
        for row in rows:
            line = "  " + "  ".join(
                str(cell).ljust(widths[i]) for i, cell in enumerate(row)
            )
            self._emit(line)

    def blank(self):
        """Emit a blank line."""
        self._emit("")


def _fmt_time(seconds: float) -> str:
    """Format elapsed time nicely."""
    if seconds < 1:
        return f"{seconds * 1000:.0f}ms"
    elif seconds < 60:
        return f"{seconds:.1f}s"
    else:
        m, s = divmod(int(seconds), 60)
        return f"{m}m {s}s"
