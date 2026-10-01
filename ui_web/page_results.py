"""Results page — sortable, filterable probe table powered by Quasar QTable."""
from __future__ import annotations
from nicegui import ui

from .layout import page_shell, page_title, primary_button, secondary_button, badge
from .state import state


COLUMNS = [
    {"name": "gene",    "label": "Gene",     "field": "gene",    "sortable": True, "align": "left"},
    {"name": "probe",   "label": "Probe",    "field": "probe",   "sortable": True, "align": "left"},
    {"name": "score",   "label": "Score",    "field": "score",   "sortable": True, "align": "right"},
    {"name": "tm5",     "label": "Arm5 Tm",  "field": "tm5",     "sortable": True, "align": "right"},
    {"name": "tm3",     "label": "Arm3 Tm",  "field": "tm3",     "sortable": True, "align": "right"},
    {"name": "dtm",     "label": "ΔTm",      "field": "dtm",     "sortable": True, "align": "right"},
    {"name": "gc5",     "label": "GC5 %",    "field": "gc5",     "sortable": True, "align": "right"},
    {"name": "gc3",     "label": "GC3 %",    "field": "gc3",     "sortable": True, "align": "right"},
    {"name": "rn",      "label": "rN",       "field": "rn",      "sortable": False, "align": "left"},
    {"name": "junc",    "label": "Junction", "field": "junc",    "sortable": True, "align": "right"},
    {"name": "length",  "label": "Length",   "field": "length",  "sortable": True, "align": "right"},
    {"name": "qc",      "label": "QC",       "field": "qc",      "sortable": True, "align": "left"},
    {"name": "blast",   "label": "BLAST",    "field": "blast",   "sortable": True, "align": "left"},
    {"name": "allele",  "label": "Allele",   "field": "allele",  "sortable": True, "align": "left"},
]


def _candidate_row(c) -> dict:
    if c.target.variant_alt is not None:
        allele = "MUT"
    elif c.target.variant_pos is not None:
        allele = "WT"
    else:
        allele = ""
    # BLAST is tri-state: True / False / None (could not determine).
    # An unknown result must never render as a pass.
    blast = getattr(c.qc_report, "blast_pass", None)
    if blast is True:
        blast_cell = "<span class='padlock-badge pass'>CLEAN</span>"
    elif blast is False:
        blast_cell = "<span class='padlock-badge fail'>OFF-TARGET</span>"
    else:
        blast_cell = "<span class='padlock-badge muted'>UNKNOWN</span>"

    return {
        "gene":   c.target.gene_symbol,
        "probe":  c.lbar_id or "",
        "score":  f"{getattr(c, 'composite_score', 0):.3f}",
        "tm5":    f"{c.arm5_tm:.1f}",
        "tm3":    f"{c.arm3_tm:.1f}",
        "dtm":    f"{abs(c.arm5_tm - c.arm3_tm):.1f}",
        "gc5":    f"{c.arm5_gc * 100:.0f}",
        "gc3":    f"{c.arm3_gc * 100:.0f}",
        "rn":     c.rn_bases or "",
        "junc":   c.junction_pos,
        "length": len(c.arm5) + len(c.arm3),
        # Render badges as raw HTML inside Quasar table cells
        "qc":     ("<span class='padlock-badge pass'>PASS</span>" if c.passes_qc
                   else "<span class='padlock-badge fail'>FAIL</span>"),
        "blast":  blast_cell,
        "allele": ("<span class='padlock-badge variant'>" + allele + "</span>"
                   if allele else ""),
        "_cand":  c,
    }


def render():
    with page_shell("results"):
        page_title("Results",
                   "Click a column header to sort. Filter by gene or QC status. "
                   "Click a row to inspect the full probe sequence below.")

        result = state.pipeline_result
        if not result or not result.candidates:
            ui.label("No results yet. Run a design first.") \
                .style("color: var(--padlock-text-secondary)")
            with ui.row().classes("w-full justify-start").style("margin-top: 16px"):
                primary_button("Go to Design  →",
                               on_click=lambda: ui.navigate.to("/design"))
            return

        all_rows = [_candidate_row(c) for c in result.candidates]
        all_genes = sorted({r["gene"] for r in all_rows})

        # ── Filter bar ──
        with ui.row().classes("items-center w-full"):
            gene_select = ui.select(["All genes"] + all_genes, value="All genes") \
                .props("outlined dense").style("min-width: 180px")
            pass_only = ui.checkbox("QC passing only", value=False)
            ui.element("div").style("flex: 1")
            summary = ui.label(
                f"{len(all_rows)} probes · "
                f"{sum(1 for c in result.candidates if c.passes_qc)} pass QC overall"
            ).style("color: var(--padlock-text-secondary); font-size: 12px")

        ui.element("div").style("height: 12px")

        table = ui.table(columns=COLUMNS, rows=all_rows, row_key="probe") \
            .props("flat dense bordered").classes("w-full")
        # Quasar lets us render columns as HTML via slots
        for col in ("qc", "blast", "allele"):
            table.add_slot(
                f"body-cell-{col}",
                '<q-td :props="props"><span v-html="props.value"></span></q-td>')

        def apply_filters():
            gene = gene_select.value
            only = pass_only.value
            rows = all_rows
            if gene and gene != "All genes":
                rows = [r for r in rows if r["gene"] == gene]
            if only:
                rows = [r for r in rows if r["_cand"].passes_qc]
            table.update_rows(rows)
            summary.set_text(
                f"{len(rows)} of {len(all_rows)} probes shown · "
                f"{sum(1 for c in result.candidates if c.passes_qc)} pass QC overall"
            )

        gene_select.on("update:model-value", lambda _e: apply_filters())
        pass_only.on("update:model-value", lambda _e: apply_filters())

        # ── Detail panel ──
        ui.element("div").style("height: 16px")
        detail = ui.html('<div class="padlock-log">Select a row to see full probe details.</div>') \
            .classes("w-full")

        def on_row_click(e):
            args = e.args
            row = args[1] if len(args) > 1 else None
            if not row:
                return
            c = row.get("_cand")
            if c is None:
                return
            qc = c.qc_report
            blast = getattr(qc, "blast_pass", None)
            blast_txt = ("clean — no off-targets" if blast is True
                         else "OFF-TARGETS FOUND" if blast is False
                         else "UNKNOWN (BLAST did not run)")

            lines = [
                f"Gene:        {c.target.gene_symbol}",
                f"Transcript:  {c.target.transcript_id}",
                f"Junction:    {c.junction_pos}  (shift {c.junction_shift:+d})",
                "",
                f"Arm 5':      {c.arm5}",
                f"             Tm={c.arm5_tm:.1f}°C  GC={c.arm5_gc * 100:.0f}%  "
                f"len={len(c.arm5)}",
                f"Arm 3':      {c.arm3}",
                f"             Tm={c.arm3_tm:.1f}°C  GC={c.arm3_gc * 100:.0f}%  "
                f"len={len(c.arm3)}",
                f"ΔTm:         {abs(c.arm5_tm - c.arm3_tm):.1f}°C",
                "",
                f"rN bases:    {c.rn_bases or '— (none, pure DNA)'}",
                f"Anchor:      {c.anchor_name}",
                f"Lbar:        {c.lbar_id or '—'}",
                f"Total len:   {c.total_length or len(c.arm5) + len(c.arm3)}",
                "",
                "── QC ──",
                f"Overall:     {'PASS' if c.passes_qc else 'FAIL'}",
                f"K-mer:       {'pass' if qc.kmer_pass else 'fail'}"
                f"  (arm5 hits={qc.kmer_hits_arm5}, arm3 hits={qc.kmer_hits_arm3})",
                f"BLAST:       {blast_txt}",
            ]
            if qc.hairpin_dg:
                lines.append(f"Hairpin ΔG:  {qc.hairpin_dg:.1f} kcal/mol")
            if c.qc_errors:
                lines += ["", "Errors:"] + [f"  • {e}" for e in c.qc_errors]
            if c.qc_warnings:
                lines += ["", "Warnings:"] + [f"  • {w}" for w in c.qc_warnings]

            if c.target.variant_alt is not None:
                lines += ["", "── Allele-specific ──",
                          f"Ref base:    {c.target.variant_ref}",
                          f"Alt base:    {c.target.variant_alt}"]

            if c.idt_notation:
                lines += ["", "── Order as ──", c.idt_notation]

            if c.provenance:
                p = c.provenance
                lines += ["", "── Provenance ──",
                          f"App:         {p.app_version}",
                          f"Genome:      {p.genome_build or '(unset)'}",
                          f"Source:      {p.transcript_source or '(unset)'}",
                          f"Restraints:  {p.restraints_profile_id} "
                          f"v{p.restraints_version} [{(p.restraints_hash or '')[:12]}]"]

            from .page_design import escape
            detail.set_content(
                f'<div class="padlock-log">{escape(chr(10).join(lines))}</div>')

        table.on("row-click", on_row_click)

        ui.element("div").style("height: 16px")
        with ui.row().classes("w-full justify-between"):
            secondary_button("←  Back", on_click=lambda: ui.navigate.to("/design"))
            primary_button("Next: Export  →",
                           on_click=lambda: ui.navigate.to("/export"))
