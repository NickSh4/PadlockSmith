"""Step 6: Export — save designed probes (Apple Glass UI)."""
from __future__ import annotations
import tkinter as tk
import customtkinter as ctk
from tkinter import filedialog, messagebox
from pathlib import Path
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton
from export.csv_export import export_csv, export_tsv
from export.idt_export import export_idt_order


class ExportStep(ctk.CTkFrame):
    """Export probe results in various formats."""

    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app

        # Header
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=28, pady=(20, 0))

        ctk.CTkLabel(header, text="Export",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w")
        ctk.CTkLabel(header, text="Save your designed probes to file.",
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w").pack(anchor="w", pady=(4, 16))

        # ── Format selection (glass card) ──
        fmt_card = GlassCard(self, title="Export Format")
        fmt_card.pack(fill="x", padx=28, pady=(0, 8))

        self.format_var = tk.StringVar(value="csv")
        formats = [
            ("csv",   "CSV  —  comma-separated"),
            ("tsv",   "TSV  —  tab-separated"),
            ("idt",   "IDT Order Sheet"),
            ("fasta", "FASTA  —  probe sequences"),
        ]
        for val, label in formats:
            ctk.CTkRadioButton(
                fmt_card, text=label, variable=self.format_var,
                value=val, font=FONTS["body"],
                fg_color=p["accent"], text_color=p["text"],
                border_color=p["glass_border"],
                radiobutton_width=16, radiobutton_height=16,
            ).pack(anchor="w", padx=16, pady=3)

        # ── Filter (glass card) ──
        filter_card = GlassCard(self, title="Filter")
        filter_card.pack(fill="x", padx=28, pady=(0, 8))

        self.qc_filter_var = tk.BooleanVar(value=True)
        ctk.CTkCheckBox(filter_card, text="Export only QC-passing probes",
                        variable=self.qc_filter_var, font=FONTS["body"],
                        fg_color=p["accent"], border_color=p["glass_border"],
                        text_color=p["text"], corner_radius=6,
                        checkbox_width=20, checkbox_height=20).pack(
            anchor="w", padx=16, pady=(8, 4))

        self.include_controls_var = tk.BooleanVar(value=True)
        ctk.CTkCheckBox(filter_card, text="Include control probes",
                        variable=self.include_controls_var, font=FONTS["body"],
                        fg_color=p["accent"], border_color=p["glass_border"],
                        text_color=p["text"], corner_radius=6,
                        checkbox_width=20, checkbox_height=20).pack(
            anchor="w", padx=16, pady=(0, 12))

        # ── Output location (glass card) ──
        out_card = GlassCard(self, title="Output")
        out_card.pack(fill="x", padx=28, pady=(0, 8))

        dir_row = ctk.CTkFrame(out_card, fg_color="transparent")
        dir_row.pack(fill="x", padx=16, pady=(8, 4))

        ctk.CTkLabel(dir_row, text="Directory:", font=FONTS["body"],
                     text_color=p["text"]).pack(side="left", padx=(0, 8))
        self.dir_var = tk.StringVar(value=str(Path.home() / "Desktop"))
        ctk.CTkEntry(dir_row, textvariable=self.dir_var, width=340,
                     corner_radius=8, fg_color=p["input_bg"],
                     border_color=p["input_border"],
                     text_color=p["text"]).pack(side="left", padx=(0, 8))
        GlassButton(dir_row, text="Browse...", accent=False,
                    command=self._browse_dir, width=90).pack(side="left")

        name_row = ctk.CTkFrame(out_card, fg_color="transparent")
        name_row.pack(fill="x", padx=16, pady=(4, 12))

        ctk.CTkLabel(name_row, text="Filename:", font=FONTS["body"],
                     text_color=p["text"]).pack(side="left", padx=(0, 8))
        self.name_var = tk.StringVar(value="padlock_probes")
        ctk.CTkEntry(name_row, textvariable=self.name_var, width=200,
                     corner_radius=8, fg_color=p["input_bg"],
                     border_color=p["input_border"],
                     text_color=p["text"]).pack(side="left", padx=(0, 8))
        ctk.CTkLabel(name_row, text="(extension auto-added)",
                     font=FONTS["caption"],
                     text_color=p["text_tertiary"]).pack(side="left")

        # ── Export button ──
        self.export_btn = GlassButton(self, text="Export", width=160,
                                       command=self._do_export)
        self.export_btn.pack(pady=12)

        # ── Status ──
        self.status_var = tk.StringVar(value="")
        ctk.CTkLabel(self, textvariable=self.status_var,
                     font=FONTS["body"], text_color=p["text"],
                     anchor="w").pack(anchor="w", padx=28, pady=(0, 4))

        # ── Nav ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))

        GlassButton(nav, text="\u2190  Back", accent=False,
                    command=self.app.go_prev, width=90).pack(side="left")

    def _browse_dir(self):
        d = filedialog.askdirectory(title="Select output directory",
                                     initialdir=self.dir_var.get())
        if d:
            self.dir_var.set(d)

    def _get_candidates(self):
        result = getattr(self.app, "pipeline_result", None)
        if result is None or not result.candidates:
            return []
        candidates = list(result.candidates)
        if self.qc_filter_var.get():
            candidates = [c for c in candidates if c.passes_qc]
        if not self.include_controls_var.get():
            candidates = [c for c in candidates if not c.is_control]
        return candidates

    def _do_export(self):
        candidates = self._get_candidates()
        if not candidates:
            self.status_var.set("\u2717  No probes to export.")
            return

        fmt = self.format_var.get()
        base = self.name_var.get().strip() or "padlock_probes"
        out_dir = Path(self.dir_var.get())

        if not out_dir.exists():
            messagebox.showerror("Error", f"Directory not found:\n{out_dir}")
            return

        ext_map = {"csv": ".csv", "tsv": ".tsv", "idt": "_IDT.csv", "fasta": ".fasta"}
        out_path = out_dir / f"{base}{ext_map.get(fmt, '.csv')}"

        try:
            if fmt == "csv":
                export_csv(candidates, out_path)
            elif fmt == "tsv":
                export_tsv(candidates, out_path)
            elif fmt == "idt":
                export_idt_order(candidates, out_path)
            elif fmt == "fasta":
                self._export_fasta(candidates, out_path)

            self.status_var.set(f"\u2713  Exported {len(candidates)} probes \u2192 {out_path.name}")
            self.app.mark_step_done("export")
            self.app.set_status(f"Exported to {out_path}")
        except Exception as e:
            self.status_var.set(f"\u2717  Export failed: {e}")
            messagebox.showerror("Export Error", str(e))

    @staticmethod
    def _export_fasta(candidates, path: Path):
        with open(path, "w") as f:
            for i, c in enumerate(candidates):
                hdr = (f">{c.target.gene_symbol}_{c.protocol.value}_probe{i+1} "
                       f"score={c.score.total:.3f} tm5={c.arm5_tm:.1f} "
                       f"tm3={c.arm3_tm:.1f} len={c.total_length}")
                f.write(hdr + "\n")
                f.write(c.full_sequence + "\n")

    def on_show(self):
        result = getattr(self.app, "pipeline_result", None)
        if result and result.candidates:
            n = len(result.candidates)
            n_pass = sum(1 for c in result.candidates if c.passes_qc)
            self.status_var.set(f"{n} probes available ({n_pass} passing QC)")
        else:
            self.status_var.set("No results. Run the design pipeline first.")
