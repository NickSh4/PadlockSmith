"""Export page — write probes to CSV / TSV / IDT order sheet / FASTA."""
from __future__ import annotations
from pathlib import Path

from nicegui import ui

from export.csv_export import export_csv, export_tsv
from export.idt_export import export_idt_order

from .layout import page_shell, page_title, section_label, primary_button, secondary_button
from .state import state


def render():
    with page_shell("export"):
        page_title("Export",
                   "Write probes to disk in CSV, TSV, IDT order sheet, or FASTA.")

        result = state.pipeline_result
        if not result or not result.candidates:
            ui.label("Nothing to export — run a design first.") \
                .style("color: var(--padlock-text-secondary)")
            with ui.row().style("margin-top: 16px"):
                primary_button("Go to Design  →",
                               on_click=lambda: ui.navigate.to("/design"))
            return

        section_label("Format")
        fmt = ui.radio({
            "csv":   "CSV (.csv)",
            "tsv":   "TSV (.tsv)",
            "idt":   "IDT order sheet (.csv)",
            "fasta": "FASTA (.fa)",
        }, value="csv").props("dense")

        passing_only = ui.checkbox("QC passing only", value=True)

        section_label("Output directory")
        dir_input = ui.input(placeholder="/path/to/output").props("outlined dense") \
            .classes("w-full")

        status = ui.label("").style(
            "color: var(--padlock-text-secondary); font-size: 12px; padding-top: 8px")

        def on_export():
            d = (dir_input.value or "").strip()
            if not d:
                status.set_text("Enter an output directory first.")
                return
            out = Path(d)
            try:
                out.mkdir(parents=True, exist_ok=True)
            except Exception as e:  # noqa: BLE001
                status.set_text(f"Cannot create directory: {e}")
                return

            cands = result.candidates
            if passing_only.value:
                cands = [c for c in cands if c.passes_qc]
            if not cands:
                status.set_text("No probes after QC filter.")
                return

            try:
                if fmt.value == "csv":
                    path = out / "padlock_probes.csv"
                    export_csv(cands, str(path))
                elif fmt.value == "tsv":
                    path = out / "padlock_probes.tsv"
                    export_tsv(cands, str(path))
                elif fmt.value == "idt":
                    path = out / "padlock_probes_idt.csv"
                    export_idt_order(cands, str(path))
                else:
                    path = out / "padlock_probes.fa"
                    with open(path, "w", encoding="utf-8") as f:
                        for c in cands:
                            seq = (c.arm3 or "") + (c.lbar_seq or "") \
                                  + (c.anchor_seq or "") + (c.arm5 or "")
                            if c.rn_bases:
                                seq += " " + c.rn_bases
                            f.write(f">{c.target.gene_symbol}|{c.lbar_id}\n{seq}\n")
                status.set_text(f"Wrote {len(cands)} probes → {path}")
                state.step_status["export"] = "done"
            except Exception as e:  # noqa: BLE001
                status.set_text(f"Export failed: {e}")

        ui.element("div").style("height: 16px")
        with ui.row().classes("w-full justify-between"):
            secondary_button("←  Back", on_click=lambda: ui.navigate.to("/results"))
            primary_button("Export", on_click=on_export)
