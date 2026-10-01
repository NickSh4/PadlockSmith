"""Variants page — allele-specific (SNV) probe design via HGVS input.

The backend has supported ``run_variant_pipeline`` from the start; this
page is what finally exposes it. Enabling variant mode here switches the
Design page from tiling probes to allele-discriminating probes whose
junction is locked onto the variant base.
"""
from __future__ import annotations
from nicegui import ui

from core.variants import parse_hgvs_batch
from data.models import Protocol

from .layout import (
    page_shell, page_title, section_label, primary_button, secondary_button,
)
from .state import state


EXAMPLE = """KRAS c.35G>A p.G12D
BRAF c.1799T>A p.V600E
TP53 c.818G>A p.R273H"""


def render():
    with page_shell("variants"):
        page_title(
            "Variants (optional)",
            "Design allele-specific probes for point mutations. Leave this "
            "empty to design ordinary tiling probes across each gene.")

        proto = state.project.protocol
        if isinstance(proto, str):
            proto = Protocol(proto)

        # SCRINSHOT is pure DNA with no discriminatory rN — it cannot do
        # allele discrimination. Say so rather than letting the user
        # design probes that silently won't distinguish alleles.
        if proto == Protocol.SCRINSHOT:
            ui.html(
                '<div class="padlock-card" style="border-color:var(--padlock-warn)">'
                '  <div style="display:flex;align-items:center;gap:8px;'
                'margin-bottom:6px">'
                '    <span class="padlock-badge warn">NOT APPLICABLE</span>'
                '    <span style="font-size:13px;font-weight:500">'
                'SCRINSHOT cannot discriminate alleles</span>'
                '  </div>'
                '  <div style="font-size:12px;color:var(--padlock-text-secondary)">'
                'SCRINSHOT uses pure DNA probes with no discriminatory '
                'ribonucleotide, so it detects expression rather than single '
                'nucleotide variants. Switch to KOD or T4 RNA Ligase 2 on the '
                'Setup page to design allele-specific probes.</div>'
                '</div>')
            ui.element("div").style("height: 24px")
            with ui.row().classes("w-full justify-between"):
                secondary_button("←  Back", on_click=lambda: ui.navigate.to("/panel"))
                primary_button("Skip to Parameters  →",
                               on_click=lambda: ui.navigate.to("/params"))
            return

        section_label("HGVS variants — one per line")
        ui.html(
            '<div style="font-size:12px;color:var(--padlock-text-secondary);'
            'margin-bottom:8px">Format: <code>GENE c.POSREF&gt;ALT [p.Protein]</code>'
            ' &nbsp;·&nbsp; only substitutions are supported (indels are not '
            'yet parsed).</div>')

        variant_box = ui.textarea(placeholder=EXAMPLE) \
            .props("outlined").classes("w-full").style("min-height: 160px")
        if state.variants:
            variant_box.set_value(
                "\n".join(f"{v.gene} c.{v.cds_pos}{v.ref_base}>{v.alt_base}"
                          + (f" {v.protein_change}" if v.protein_change else "")
                          for v in state.variants))

        generate_wt = ui.checkbox(
            "Also generate matched wild-type probes (recommended controls)",
            value=True)

        with ui.row().classes("items-center w-full"):
            secondary_button("Load example", on_click=lambda: variant_box.set_value(EXAMPLE))
            ui.element("div").style("flex: 1")
            parse_btn = primary_button("Parse variants")

        feedback = ui.html("").classes("w-full")

        def on_parse():
            text = (variant_box.value or "").strip()
            if not text:
                state.variants = []
                state.variant_mode = False
                feedback.set_content(
                    '<div style="font-size:12px;color:var(--padlock-text-secondary);'
                    'padding-top:8px">Variant mode off — Design will produce '
                    'tiling probes.</div>')
                return

            specs, errors = parse_hgvs_batch(text)
            for s in specs:
                s.generate_wt = generate_wt.value

            state.variants = specs
            state.variant_mode = bool(specs)

            parts = []
            if specs:
                n_probes = sum(2 if s.generate_wt else 1 for s in specs)
                rows = "".join(
                    f'<div style="display:flex;gap:12px;padding:3px 0;font-size:12px">'
                    f'<span class="padlock-badge variant">{s.gene}</span>'
                    f'<span style="font-family:var(--font-mono, monospace);'
                    f'color:var(--padlock-text)">c.{s.cds_pos}{s.ref_base}&gt;{s.alt_base}</span>'
                    f'<span style="color:var(--padlock-text-secondary)">'
                    f'{s.protein_change or ""}</span>'
                    f'<span style="color:var(--padlock-text-tertiary)">'
                    f'{"MUT + WT" if s.generate_wt else "MUT only"}</span>'
                    f'</div>'
                    for s in specs)
                parts.append(
                    f'<div class="padlock-card" style="margin-top:12px">'
                    f'<div style="font-size:13px;font-weight:500;margin-bottom:8px">'
                    f'{len(specs)} variant(s) parsed → up to {n_probes} probes</div>'
                    f'{rows}</div>')

            if errors:
                err_rows = "".join(
                    f'<div style="font-size:12px;color:var(--padlock-fail);'
                    f'padding:2px 0">{e}</div>' for e in errors)
                parts.append(
                    f'<div class="padlock-card" style="border-color:var(--padlock-fail);'
                    f'margin-top:12px">'
                    f'<div style="display:flex;align-items:center;gap:8px;'
                    f'margin-bottom:6px">'
                    f'<span class="padlock-badge fail">UNPARSED</span>'
                    f'<span style="font-size:13px;font-weight:500">'
                    f'{len(errors)} line(s) could not be read</span></div>'
                    f'{err_rows}</div>')

            feedback.set_content("".join(parts))
            if specs:
                state.step_status["variants"] = "done"
                ui.notify(f"Variant mode ON — {len(specs)} variant(s)",
                          type="positive")

        parse_btn.on("click", on_parse)

        ui.element("div").style("height: 24px")
        with ui.row().classes("w-full justify-between"):
            secondary_button("←  Back", on_click=lambda: ui.navigate.to("/panel"))

            def go_next():
                on_parse()
                ui.navigate.to("/params")
            primary_button("Next: Parameters  →", on_click=go_next)
