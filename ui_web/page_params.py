"""Parameters page — restraints overrides on top of the SOP preset."""
from __future__ import annotations
from nicegui import ui

from data.models import Protocol
from core.restraints import load_all_presets, build_active

from .layout import page_shell, page_title, section_label, primary_button, secondary_button
from .state import state


def render():
    presets = load_all_presets()
    proto = state.project.protocol
    if isinstance(proto, str):
        proto = Protocol(proto)
    target_id = {
        Protocol.KOD:       "kod_sop_default",
        Protocol.T4RNL2:    "t4rnl2_sop_default",
        Protocol.SCRINSHOT: "scrinshot_sop_default",
    }[proto]
    state.preset_id = target_id
    preset = presets.get(target_id)

    with page_shell("params"):
        page_title("Parameters",
                   "SOP defaults are loaded from the selected protocol. "
                   "Overrides below; safety rules still apply.")

        if preset is None:
            ui.label("No SOP preset found for this protocol.")
            return

        # ── Arm geometry ──
        section_label("Arm geometry")
        with ui.row():
            arm_min = ui.number("Arm length min", value=preset.arm_length_min,
                                min=10, max=30).props("outlined dense")
            arm_max = ui.number("Arm length max", value=preset.arm_length_max,
                                min=10, max=30).props("outlined dense")

        # ── Thermo ──
        section_label("Thermodynamics")
        with ui.row():
            tm_min = ui.number("Tm min (°C)", value=preset.tm_min,
                               min=40, max=90, step=0.5).props("outlined dense")
            tm_max = ui.number("Tm max (°C)", value=preset.tm_max,
                               min=40, max=90, step=0.5).props("outlined dense")
            tm_delta = ui.number("ΔTm max", value=preset.tm_delta_max,
                                 min=0, max=10, step=0.5).props("outlined dense")

        # ── Composition ──
        section_label("Composition")
        with ui.row():
            gc_min = ui.number("GC min", value=preset.gc_min,
                               min=0, max=1, step=0.05).props("outlined dense")
            gc_max = ui.number("GC max", value=preset.gc_max,
                               min=0, max=1, step=0.05).props("outlined dense")
            hp_max = ui.number("Homopolymer max", value=preset.homopolymer_max,
                               min=2, max=10).props("outlined dense")

        # ── Selection ──
        section_label("Selection")
        with ui.row():
            top_n = ui.number("Top-N per gene", value=preset.top_n_per_gene,
                              min=1, max=200).props("outlined dense")
            min_spacing = ui.number("Min spacing (nt)", value=0,
                                    min=0, max=200).props("outlined dense")

        # ── Scoring weights ──
        section_label("Scoring weights")
        ui.html(
            '<div style="font-size:12px;color:var(--padlock-text-secondary);'
            'margin-bottom:8px">Relative importance of each sub-score when '
            'ranking candidates. These are normalised to sum to 1.0.</div>')

        w = preset.weights
        weight_defs = [
            ("tm_balance",       "Tm balance",       w.tm_balance),
            ("gc_content",       "GC content",       w.gc_content),
            ("junction_quality", "Junction quality", w.junction_quality),
            ("specificity",      "Specificity",      w.specificity),
            ("structure",        "Structure",        w.structure),
        ]
        sliders: dict = {}
        readouts: dict = {}
        total_label = ui.html("")

        def refresh_total():
            raw = sum(s.value for s in sliders.values())
            for key, s in sliders.items():
                pct = (s.value / raw * 100) if raw else 0
                readouts[key].set_content(
                    f'<span style="font-size:11px;color:var(--padlock-text-secondary);'
                    f'min-width:64px;display:inline-block">{s.value:.2f}'
                    f'<span style="color:var(--padlock-text-tertiary)"> '
                    f'({pct:.0f}%)</span></span>')
            colour = ("var(--padlock-pass)" if abs(raw - 1.0) <= 0.05
                      else "var(--padlock-warn)")
            note = ("" if abs(raw - 1.0) <= 0.05
                    else " — will be normalised on run")
            total_label.set_content(
                f'<div style="font-size:12px;color:{colour};padding-top:6px">'
                f'Sum: {raw:.2f}{note}</div>')

        for key, label, default in weight_defs:
            with ui.row().classes("items-center w-full").style("gap:12px"):
                ui.label(label).style(
                    "font-size:12px;min-width:120px;color:var(--padlock-text)")
                sliders[key] = ui.slider(min=0, max=1, step=0.05, value=default) \
                    .props("label-always").style("flex:1;max-width:320px")
                readouts[key] = ui.html("")
            sliders[key].on("update:model-value", lambda _e: refresh_total())
        refresh_total()

        def reset_weights():
            for key, _label, default in weight_defs:
                sliders[key].set_value(default)
            refresh_total()

        secondary_button("Reset weights to SOP", on_click=reset_weights)

        ui.html(f'<div style="font-size:11px;color:var(--padlock-text-tertiary);'
                f'padding-top:12px">Restraints hash: {preset.compute_hash()[:12]}…</div>')

        def commit_overrides():
            # Normalise weights so they always sum to 1.0.
            raw = {k: s.value for k, s in sliders.items()}
            total = sum(raw.values())
            weights = ({k: v / total for k, v in raw.items()} if total
                       else {k: 0.2 for k in raw})
            state.scoring_weights = weights

            state.param_overrides = {
                "arm_length_min":  int(arm_min.value),
                "arm_length_max":  int(arm_max.value),
                "tm_min":          float(tm_min.value),
                "tm_max":          float(tm_max.value),
                "tm_delta_max":    float(tm_delta.value),
                "gc_min":          float(gc_min.value),
                "gc_max":          float(gc_max.value),
                "homopolymer_max": int(hp_max.value),
                "top_n_per_gene":  int(top_n.value),
            }
            state.active = build_active(preset, state.param_overrides)
            # Apply normalised weights onto the active profile.
            try:
                pw = state.active.profile.weights
                pw.tm_balance = weights["tm_balance"]
                pw.gc_content = weights["gc_content"]
                pw.junction_quality = weights["junction_quality"]
                pw.specificity = weights["specificity"]
                pw.structure = weights["structure"]
            except Exception:  # noqa: BLE001 — weights are best-effort
                pass
            state.step_status["params"] = "done"

        ui.element("div").style("height: 24px")
        with ui.row().classes("w-full justify-between"):
            secondary_button("←  Back", on_click=lambda: ui.navigate.to("/variants"))

            def go_next():
                commit_overrides()
                ui.navigate.to("/design")
            primary_button("Next: Design  →", on_click=go_next)
