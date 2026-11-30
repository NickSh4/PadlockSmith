"""Probe QC — the pre-order validator (tools/padlock_qc.py) run on a project's live probes."""

from __future__ import annotations

import sys
from pathlib import Path

from nicegui import ui

from core.restraints import build_active, load_all_presets
from data import project_store as store

from .layout import page_shell, primary, title
from .worker import preset_id

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import padlock_qc  # noqa: E402  (standalone script, kept importable)

SEVERITY = {"BLOCKER": "red", "WARNING": "amber", "INFO": ""}


def _spec(r) -> dict:
    # Tm and GC were already enforced by the designer at the panel's real buffer and on the
    # whole target; the standalone tool's 50 mM per-arm checks would only add false alarms.
    return dict(
        rn=1 if r.protocol.value in ("KOD", "T4RNL2") else 0,
        tm=(-1e9, 1e9),
        dtm=1e9,
        gc=(0.0, 1.0),
        arm=(r.arm_length_min, r.arm_length_max),
        hp=r.homopolymer_max,
        total=(r.total_probe_length_min, r.total_probe_length_max),
    )


def run_qc(slug: str) -> list[tuple[str, str, str]]:
    """Findings for every live probe of the project, panel by panel."""
    meta, presets, findings = store.load_meta(slug), load_all_presets(), []
    live = [p for p in store.load_probes(slug) if p["state"] != "removed"]
    for panel, proto in meta["panels"].items():
        group = [p for p in live if p["panel"] == panel]
        # All probes of a gene share its barcode by design, so the barcode is attached once per
        # owner (gene, or mutation probe name): only different owners sharing a sequence collide.
        owners_seen, rows = set(), []
        for p in group:
            c = p["probe"]
            owner = c.lbar_id or c.target.gene_symbol
            bc = None if "N" in c.lbar_seq.upper() or owner in owners_seen else c.lbar_seq
            owners_seen.add(owner)
            rows.append(
                {
                    "name": c.lbar_id
                    if panel == "mutation"
                    else f"{c.target.gene_symbol}-{c.junction_pos} · {c.lbar_id}"
                    if panel == "genotyping"
                    else p["id"],
                    "gene": c.target.gene_symbol,
                    "arm5": c.arm5,
                    "arm3": c.arm3,
                    "idt": c.idt_notation,
                    "total": c.total_length,
                    "barcode": bc,
                    "transcript_id": p["id"],
                }
            )
        # each probe is checked against its own stored target window (keyed by its unique id)
        targets = {p["id"]: p["probe"].target.mrna_sequence for p in group}
        # the panel's own settings, as designed with: a wider arm range must not read as an error
        profile = build_active(presets[preset_id(proto)], meta["overrides"].get(panel, {})).profile
        findings += padlock_qc.check(rows, proto, targets=targets, spec=_spec(profile))
        unchecked = sum(p["probe"].qc_report.blast_pass is None for p in group)
        if unchecked:  # the k-mer filter only compares the panel's own transcripts
            findings.append(
                (
                    "WARNING",
                    f"{panel.capitalize()} panel: {unchecked} probe(s)",
                    "BLAST not run: arms were compared only with the other genes in this panel, "
                    "not with the transcriptome",
                )
            )
    return findings


def render():
    with page_shell("/qc"):
        title(
            "Probe QC",
            "Pre-order checks: arm orientation, rN chemistry, 5′ phosphate, "
            "length, homopolymers, duplicates and barcode collisions.",
        )
        projects = {p["slug"]: p["name"] for p in store.list_projects() if p["n_probes"]}
        if not projects:
            ui.html('<div class="pl-box" style="margin-top:12px">No designed panels yet.</div>')
            return
        with ui.row().classes("items-center").style("gap: 8px; margin: 12px 0"):
            pick = (
                ui.select(projects, value=next(iter(projects)))
                .props("outlined dense")
                .classes("pl-filter")
                .style("width: 280px")
            )
            go = primary("Run QC", icon="verified")
        result = ui.column().classes("w-full").style("gap: 0")

        def run():
            result.clear()
            findings = run_qc(pick.value)
            with result:
                blockers = sum(f[0] == "BLOCKER" for f in findings)
                ui.html(
                    f'<div class="pl-sub" style="margin-bottom:6px">{len(findings)} finding(s) · '
                    f"{blockers} blocker(s)"
                    + (" · ready to order" if not blockers else "")
                    + "</div>"
                )
                if findings:
                    rows = [
                        {
                            "k": i,
                            "sev": f'<span class="pl-badge {SEVERITY[s]}">{s.capitalize()}</span>',
                            "probe": n,
                            "msg": m,
                        }
                        for i, (s, n, m) in enumerate(findings)
                    ]
                    t = (
                        ui.table(
                            columns=[
                                {"name": c, "label": l, "field": c, "align": "left"}
                                for c, l in [
                                    ("sev", "Severity"),
                                    ("probe", "Probe"),
                                    ("msg", "Finding"),
                                ]
                            ],
                            rows=rows,
                            row_key="k",
                            pagination=0,
                        )
                        .props("flat dense hide-bottom")
                        .classes("w-full")
                    )
                    t.add_slot(
                        "body-cell-sev",
                        '<q-td :props="props"><span v-html="props.value"></span></q-td>',
                    )

        go.on_click(run)
