"""Presets — the SOP presets each protocol designs with (read-only)."""

from __future__ import annotations

from nicegui import ui

from core.restraints import load_all_presets

from .layout import page_shell, title


def render():
    with page_shell("/presets"):
        title("Presets", "SOP presets. A project's Parameters override them per panel.")
        rows = []
        for pid, p in sorted(load_all_presets().items()):
            buffer = ", ".join(
                x
                for x in [
                    f"{p.na_conc * 1000:g} mM Na⁺" if p.na_conc else "",
                    f"{p.k_conc * 1000:g} mM K⁺" if p.k_conc else "",
                    f"{p.tris_conc * 1000:g} mM Tris" if p.tris_conc else "",
                    f"{p.mg_conc * 1000:g} mM Mg²⁺" if p.mg_conc else "",
                    f"{p.formamide_pct:g}% formamide" if p.formamide_pct else "",
                    f"{p.dmso_pct:g}% DMSO" if p.dmso_pct else "",
                    f"{p.oligo_conc * 1e9:g} nM probe",
                ]
                if x
            )
            rows.append(
                {
                    "id": pid,
                    "protocol": p.protocol.value,
                    "arms": f"{p.arm_length_min}–{p.arm_length_max} nt",
                    "tm": f"{p.tm_min:g}–{p.tm_max:g} °C (Δ ≤ {p.tm_delta_max:g})",
                    "gc": f"{p.gc_min:.0%}–{p.gc_max:.0%}",
                    "hp": p.homopolymer_max,
                    "buffer": buffer,
                    "about": p.description,
                }
            )
        cols = [
            {"name": n, "label": l, "field": n, "align": "left"}
            for n, l in [
                ("protocol", "Protocol"),
                ("arms", "Arms"),
                ("tm", "Arm Tm"),
                ("gc", "Target GC"),
                ("hp", "Max run"),
                ("buffer", "Tm buffer"),
                ("about", "Source"),
            ]
        ]
        ui.table(columns=cols, rows=rows, row_key="id").props("flat dense wrap-cells").classes(
            "w-full"
        ).style("margin-top: 16px")
