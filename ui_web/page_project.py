"""An opened project: breadcrumb, header with actions, summary cards, and tabs
Probes · Genes · Barcodes · Files · History · Design."""

from __future__ import annotations

import datetime
from html import escape

from nicegui import run, ui

from core import expression
from core.genotyping import species_label
from core.protocols import three_prime_tail
from core.restraints import SafetyError, build_active, load_all_presets
from core.variants import parse_hgvs_batch
from data import project_store as store
from data.models import SPECIES_REGISTRY, Protocol
from export import plates
from export.idt_export import barcode_problems, closest_pair
from qc import blast

from .anatomy import anatomy_html
from .layout import ago, badge, label, page_shell, primary, secondary
from .page_qc import qc_table, run_qc
from .worker import preset_id, runner

PANEL_NAME = {
    "expression": "Expression panel",
    "mutation": "Mutation panel",
    "genotyping": "Genotyping panel",
}
TABS = ["probes", "genes", "barcodes", "files", "history", "settings"]
PARAMS = [  # (field, label, kind)
    ("arm_length_min", "Arm min (nt)", int),
    ("arm_length_max", "Arm max (nt)", int),
    ("tm_min", "Tm min (°C)", float),
    ("tm_max", "Tm max (°C)", float),
    ("tm_delta_max", "ΔTm max", float),
    ("gc_min", "GC min", float),
    ("gc_max", "GC max", float),
    ("homopolymer_max", "Homopolymer max", int),
    ("top_n_per_gene", "Probes per gene", int),
]
# The 3' end of a KOD expression probe: the lab's KODFISH ligation times at 45 °C
KOD_3PRIME = {
    "rna": "Chimeric (3′ rN, 2 h ligation)",
    "dna": "All DNA (24 h ligation)",
}


def panel_overrides(preset, values: dict, three_prime: str | None = None) -> dict:
    """Overrides to store for a panel: the PARAMS that differ from the preset, plus
    kod_3prime="dna" when chosen (omitted for the default "rna")."""
    out = {
        f: kind(values[f])
        for f, _, kind in PARAMS
        if values[f] is not None and kind(values[f]) != getattr(preset, f)
    }
    if three_prime and three_prime != preset.kod_3prime:
        out["kod_3prime"] = three_prime
    return out


def _buffer(p) -> str:
    parts = [
        f"{p.na_conc * 1000:g} mM Na⁺" if p.na_conc else "",
        f"{p.mg_conc * 1000:g} mM Mg²⁺" if p.mg_conc else "",
        f"{p.formamide_pct:g}% FA" if p.formamide_pct else "",
        f"{p.dmso_pct:g}% DMSO" if p.dmso_pct else "",
    ]
    return ", ".join(x for x in parts if x)


def render(slug: str, tab: str = ""):
    meta, probes = store.load_meta(slug), store.load_probes(slug)
    live = [p for p in probes if p["state"] != "removed"]
    presets = load_all_presets()
    with page_shell(""):
        ui.html(f'<div class="pl-crumb"><a href="/">Projects</a> / {escape(meta["name"])}</div>')
        with ui.row().classes("w-full items-start no-wrap").style("gap: 12px"):
            with ui.column().style("gap: 2px; min-width: 0"):
                with ui.row().classes("items-center no-wrap").style("gap: 8px"):
                    ui.html(f'<span class="pl-h1">{escape(meta["name"])}</span>')
                    ui.button(icon="edit", on_click=lambda: _rename_dialog(slug), color=None).props(
                        "flat dense round size=xs"
                    ).style("color: var(--pl-text-3)")
                    ui.html(badge(store.status(meta, probes)))
                build = getattr(SPECIES_REGISTRY.get(meta["species"]), "genome_build", "")
                species = (
                    f"{meta['species']} vs {meta['species_b']}"
                    if meta.get("species_b")
                    else meta["species"]
                )
                bits = [" + ".join(dict.fromkeys(meta["panels"].values())), species, build]
                for panel, proto in meta["panels"].items():
                    pre = presets[preset_id(proto)]
                    bits.append(
                        f'{pre.id} <span class="mono t-muted">#{pre.compute_hash()[:6]}</span> · '
                        f"{_buffer(pre)}"
                    )
                ui.html('<div class="pl-sub">' + " · ".join(b for b in bits if b) + "</div>")
            ui.element("div").style("flex: 1")
            with ui.row().classes("no-wrap").style("gap: 6px; flex-shrink: 0"):
                with (
                    ui.button(icon="more_horiz", color=None)
                    .props("flat dense size=sm")
                    .classes("pl-icon")
                ):
                    with ui.menu().props("auto-close"):
                        ui.menu_item("Rename", on_click=lambda: _rename_dialog(slug))
                        ui.menu_item(
                            "Duplicate",
                            on_click=lambda: ui.navigate.to(f"/project/{store.duplicate(slug)}"),
                        )
                        ui.menu_item(
                            "Unarchive" if meta.get("archived") else "Archive",
                            on_click=lambda: (
                                store.set_archived(slug, not meta.get("archived")),
                                ui.navigate.to("/"),
                            ),
                        )

        next_steps(slug, lambda t: tabs.set_value(t))
        _run_bar(slug)

        tab = tab if tab in TABS else ("probes" if probes else "settings")
        with (
            ui.tabs(value=tab)
            .props("dense align=left no-caps inline-label")
            .classes("w-full") as tabs
        ):
            for t in TABS:
                ui.tab(t, label="Design" if t == "settings" else t.capitalize())
        with ui.tab_panels(tabs, value=tab).classes("w-full"):
            with ui.tab_panel("probes").style("padding: 10px 0"):
                _probes_tab(slug, probes)
            with ui.tab_panel("genes").style("padding: 10px 0"):
                _genes_tab(slug, meta, live)
            with ui.tab_panel("barcodes").style("padding: 10px 0"):
                _barcodes_tab(slug, meta)
            with ui.tab_panel("files").style("padding: 10px 0"):
                _files_tab(slug)
            with ui.tab_panel("history").style("padding: 10px 0"):
                _history_tab(slug)
            with ui.tab_panel("settings").style("padding: 10px 0"):
                _settings_tab(slug, meta, presets)

        order_banner(slug)


def _n(k: int, word: str) -> str:
    return f"{k} {word}" if k == 1 else f"{k} {word}s"


def _steps(slug: str) -> list[dict]:
    """The five steps from the project's current files; nothing is stored, so it cannot go stale."""
    meta, probes = store.load_meta(slug), store.load_probes(slug)
    live = [p for p in probes if p["state"] != "removed"]
    n_genes = len(meta["genes"]) + len(meta.get("genotyping_genes", []))
    n_mut, n_retry, n = len(meta["variants"]), len(meta["genes_failed"]), len(live)
    passing = sum(p["probe"].passes_qc for p in live)
    barcoded = sum("N" not in p["probe"].lbar_seq.upper() for p in live)
    inputs = " · ".join(
        x
        for x in (_n(n_genes, "gene") if n_genes else "", _n(n_mut, "mutation") if n_mut else "")
        if x
    )
    findings = run_qc(slug) if n else []
    blockers = sum(f[0] == "BLOCKER" for f in findings)
    check = (
        ("todo", "No probes")
        if not n
        else ("blocked", _n(blockers, "blocker"))
        if blockers
        else ("done", "Ready · " + _n(sum(f[0] == "WARNING" for f in findings), "warning"))
    )
    rev, ordered = meta["revision"], meta["ordered_revision"]
    # a re-run or lock bumps the revision without touching what was ordered, so ask the diff
    diff = store.order_diff(slug) if ordered is not None and ordered != rev else {}
    current = bool(diff) and not (diff["added"] or diff["removed"] or diff["changed"])
    order = (
        ("done", f"Ordered · rev {rev}")
        if ordered == rev
        else ("done", f"Ordered · rev {ordered}")
        if current
        else ("todo", "Waiting for check")  # only the step that owns the blocker is red
        if check[0] == "blocked"
        else ("todo", "Changed since order" if ordered is not None else "Not exported")
    )
    return [
        {"label": "1 Inputs", "tab": "settings"}
        | (
            {"state": "blocked", "text": f"{n_retry} need retry"}
            if n_retry
            else {"state": "done", "text": inputs}
            if inputs
            else {"state": "todo", "text": "No inputs yet"}
        ),
        {"label": "2 Design", "tab": "probes"}
        | (
            {"state": "blocked", "text": f"{_n(n, 'probe')} · 0 pass QC"}
            if n and not passing
            else {"state": "done" if n else "todo", "text": f"{_n(n, 'probe')} · {passing} pass QC"}
        ),
        {"label": "3 Barcodes", "tab": "barcodes"}
        | {
            "state": "done" if n and barcoded == n else "todo",
            "text": f"{barcoded} / {n} barcoded",
        },
        {"label": "4 Check", "tab": "files", "state": check[0], "text": check[1]},
        {"label": "5 Order", "tab": "files", "state": order[0], "text": order[1]},
    ]


def _run_bar(slug: str) -> None:
    """Shown on every tab while this project's design runs. No percentage: BLAST reports no progress."""
    with ui.column().classes("w-full").style("gap: 4px; margin: 2px 0 8px") as box:
        ui.linear_progress(show_value=False, size="3px").props(
            'indeterminate aria-label="Design running"'
        )
        status = ui.label("").classes("pl-meta")

    def tick():
        on = runner.running and runner.slug == slug
        box.set_visibility(on)
        if on:
            status.set_text(runner.status())

    tick()
    ui.timer(1.0, tick)


@ui.refreshable
def next_steps(slug: str, open_tab) -> None:
    """Five buttons from inputs to order; the first one not done is the current step."""
    steps = _steps(slug)
    current = next((i for i, s in enumerate(steps) if s["state"] != "done"), None)
    icons = {"done": "check_circle", "blocked": "block", "todo": "radio_button_unchecked"}
    with ui.element("div").classes("pl-steps"):
        for i, s in enumerate(steps):
            btn = ui.element("button").classes(f"pl-step {s['state']}")
            btn.props('type=button aria-current="step"' if i == current else "type=button")
            btn.on("click", lambda _e, t=s["tab"]: open_tab(t))
            with btn:
                with ui.element("div").classes("pl-step-l"):
                    ui.label(s["label"])
                    ui.icon(
                        "arrow_forward"
                        if i == current and s["state"] != "blocked"
                        else icons[s["state"]],
                        size="16px",
                    )
                ui.label(s["text"]).classes("pl-step-s")


@ui.refreshable
def order_banner(slug: str) -> None:
    """'Changed since the order' banner; refreshed after an export."""
    meta = store.load_meta(slug)
    diff = store.order_diff(slug) if meta["ordered_revision"] is not None else {}
    counts = ", ".join(
        f"{len(diff[k])} {k}" for k in ("changed", "added", "removed") if diff.get(k)
    )
    # no snapshot (ordered before diffs existed): fall back to the revision check
    if (
        meta["ordered_revision"] is not None
        and meta["revision"] > meta["ordered_revision"]
        and (counts or not diff)
    ):
        ordered = next(
            (
                h["time"]
                for h in reversed(store.history(slug))
                if h["action"] == "exported" and ("_idt" in h["detail"] or "_plate" in h["detail"])
            ),
            "",
        )
        ui.html(
            f'<div class="pl-banner">⚠ Changed since the IDT order'
            f"{' of ' + ordered[:10] if ordered else ''} (revision {meta['ordered_revision']} → "
            f"{meta['revision']}){': ' + counts if counts else ''}. Re-export before re-ordering.</div>"
        )
        if counts:
            with ui.expansion("Probes changed since the order").classes("w-full pl-sub"):
                for i, fields in diff["changed"].items():
                    ui.label(f"changed  {i}  ({', '.join(fields)})").classes("mono")
                for i in diff["added"]:
                    ui.label(f"added    {i}").classes("mono")
                for i in diff["removed"]:
                    ui.label(f"removed  {i}").classes("mono")


def _reload(slug: str, tab: str) -> None:
    ui.navigate.to(f"/project/{slug}?tab={tab}")


def _rerun(slug: str) -> None:
    if runner.start(slug):
        _reload(slug, "settings")
    else:
        ui.notify("Another design is running", type="warning")


def _rename_dialog(slug: str) -> None:
    with ui.dialog() as dlg, ui.card().style("min-width: 340px"):
        ui.label("Rename panel").style("font-weight: 500")
        name = (
            ui.input(value=store.load_meta(slug)["name"])
            .props("outlined dense autofocus")
            .classes("w-full")
        )

        def save():
            if (name.value or "").strip():
                store.rename(slug, name.value.strip())
                _reload(slug, "")

        with ui.row().classes("w-full justify-end"):
            secondary("Cancel", on_click=dlg.close)
            primary("Rename", on_click=save)
    dlg.open()


# ── Probes ───────────────────────────────────────────────────


def _qc(c) -> str:
    if c.qc_errors:
        return '<span class="t-red">Fail</span>'
    if c.qc_warnings:
        return '<span class="t-amber">Warn</span>'
    return '<span class="t-green">Pass</span>'


def _probes_tab(slug: str, probes: list[dict]) -> None:
    if not probes:
        ui.label(
            "No probes yet. Add genes or mutations on the Design tab and run the design."
        ).classes("pl-sub")
        return
    meta, presets = store.load_meta(slug), load_all_presets()
    info_only = set()  # panels whose active profile has no Tm rule: Tm values are display only
    for panel, proto in meta["panels"].items():
        try:
            r = build_active(presets[preset_id(proto)], meta["overrides"].get(panel, {})).profile
        except SafetyError:
            r = presets[preset_id(proto)]
        if r.tm_min <= 0 and r.tm_max >= 100 and r.tm_delta_max >= 100:
            info_only.add(panel)
    cols = [
        {"name": n, "label": l, "field": n, "align": a}
        for n, l, a in [
            ("name", "Probe", "left"),
            ("pos", "Pos", "right"),
            ("arms", "Arms (nt)", "left"),
            ("rn", "Junction", "left"),
            ("tm", "Tm", "right"),
            ("dtm", "ΔTm", "right"),
            ("qc", "QC", "left"),
            ("blast", "BLAST", "left"),
            ("lbar", "LbarID", "left"),
            ("state", "State", "left"),
        ]
    ]
    rows, counter, last = [], {}, None
    for p in probes:
        c = p["probe"]
        key = (p["panel"], c.target.gene_symbol, c.target.transcript_id)
        if key != last:
            n = sum(
                1
                for q in probes
                if (q["panel"], q["probe"].target.gene_symbol, q["probe"].target.transcript_id)
                == key
            )
            what = (
                f"{n // 2} site{'s' if n // 2 != 1 else ''} · genotyping panel"
                if p["panel"] == "genotyping"
                else f"{n} probe{'s' if n != 1 else ''}"
                + (" · mutation panel" if p["panel"] == "mutation" else "")
            )
            rows.append(
                {
                    "id": f"group:{len(rows)}",
                    "group": f"{c.target.gene_symbol} · {c.target.transcript_id} · {what}",
                }
            )
            last = key
        counter[c.target.gene_symbol] = counter.get(c.target.gene_symbol, 0) + 1
        lbar = "not set" if "N" in c.lbar_seq.upper() else (c.lbar_seq[:8] + "…")
        state_icon = {"locked": "Locked", "removed": "Removed", "designed": "Designed"}[p["state"]]
        rows.append(
            {
                "id": p["id"],
                "state_raw": p["state"],
                "name": c.lbar_id
                if p["panel"] == "mutation"
                else f"{c.target.gene_symbol}-{c.junction_pos} · {c.lbar_id}"
                if p["panel"] == "genotyping"
                else f"{c.target.gene_symbol}-{counter[c.target.gene_symbol]:02d}",
                "pos": c.junction_pos,
                # probe order: 5′ arm (code arm3) + 3′ arm (code arm5)
                "arms": f"{len(c.arm3)} + {len(c.arm5)}",
                # the ligated pair: probe 3' end (rN, or the last DNA base) | base after the 5'-P
                "rn": f"{three_prime_tail(c) or c.arm5[-1:]}|{c.arm3[:1]}",
                "tm": f"{(c.arm3_tm + c.arm5_tm) / 2:.1f}",
                "dtm": f"{abs(c.arm3_tm - c.arm5_tm):.1f}",
                "tm_muted": p["panel"] in info_only,
                "qc": _qc(c),
                "lbar": lbar,
                "blast": {None: "not run", True: "pass"}.get(
                    c.qc_report.blast_pass,
                    f"{c.qc_report.blast_hits} off-target",
                ),
                "state": state_icon,
                "issues": "; ".join(c.qc_errors + c.qc_warnings),
                "idt": c.idt_notation,
                "anatomy": anatomy_html(c),
                "errors": c.qc_errors,
                "warnings": c.qc_warnings,
            }
        )

    with ui.row().classes("items-center").style("gap: 6px; margin-bottom: 6px"):
        acts = {name: secondary(name) for name in ("Lock", "Unlock", "Remove", "Restore")}
        count = ui.label("").classes("pl-meta")
        ui.label("Locked probes survive re-runs. Removed ones stay listed.").classes("pl-meta")
    table = (
        ui.table(columns=cols, rows=rows, row_key="id", selection="multiple", pagination=0)
        .props("flat dense hide-bottom")
        .classes("w-full")
    )
    table.add_slot(
        "body",
        r"""
        <q-tr v-if="props.row.group" class="pl-group">
          <q-td colspan="100%">{{ props.row.group }}</q-td>
        </q-tr>
        <q-tr v-else :props="props" :class="props.row.state_raw === 'removed' ? 'pl-row-removed' : ''">
          <q-td auto-width><q-checkbox dense size="xs" v-model="props.selected"/></q-td>
          <q-td key="name" :props="props" class="mono c-name">
            <q-btn flat dense round size="xs" :icon="props.expand ? 'expand_less' : 'expand_more'"
                   :aria-label="(props.expand ? 'Hide' : 'Show') + ' details of ' + props.row.name"
                   :aria-expanded="props.expand ? 'true' : 'false'" @click="props.expand = !props.expand"/>
            {{ props.row.name }}</q-td>
          <q-td key="pos" :props="props" class="mono">{{ props.row.pos }}</q-td>
          <q-td key="arms" :props="props" class="mono t-2">{{ props.row.arms }}</q-td>
          <q-td key="rn" :props="props" class="mono">{{ props.row.rn }}</q-td>
          <q-td key="tm" :props="props" class="mono" :class="props.row.tm_muted ? 't-muted' : ''"
                :title="props.row.tm_muted ? 'Info only: no Tm rule for this protocol' : ''">{{ props.row.tm }}</q-td>
          <q-td key="dtm" :props="props" class="mono" :class="props.row.tm_muted ? 't-muted' : ''"
                :title="props.row.tm_muted ? 'Info only: no Tm rule for this protocol' : ''">{{ props.row.dtm }}</q-td>
          <q-td key="qc" :props="props" :title="props.row.issues"><span v-html="props.row.qc"></span></q-td>
          <q-td key="blast" :props="props" class="mono t-2">{{ props.row.blast }}</q-td>
          <q-td key="lbar" :props="props" class="mono">{{ props.row.lbar }}</q-td>
          <q-td key="state" :props="props" class="t-2">
            <template v-if="props.row.state_raw === 'locked'"><q-icon name="lock" size="14px" aria-hidden="true"/> </template>{{ props.row.state }}</q-td>
        </q-tr>
        <q-tr v-if="!props.row.group && props.expand" :props="props">
          <q-td colspan="100%" style="white-space: normal">
            <div v-html="props.row.anatomy"></div>
            <q-btn flat dense no-caps size="sm" label="Copy IDT" @click="$parent.$emit('copy_idt', props.row.idt)"/>
            <div v-for="e in props.row.errors" :key="e">✗ {{ e }}</div>
            <div v-for="w in props.row.warnings" :key="w" class="t-2">⚠ {{ w }}</div>
            <div v-if="!props.row.errors.length && !props.row.warnings.length" class="t-2">No QC issues.</div>
          </q-td>
        </q-tr>""",
    )

    def selected_ids() -> list[str]:
        return [r["id"] for r in table.selected if not r["id"].startswith("group:")]

    def on_select(_e=None):
        n = len(selected_ids())
        count.set_text(f"{n} selected" if n else "")
        for b in acts.values():
            b.set_enabled(n > 0)

    table.on_select(on_select)
    # Vue templates can't reach `navigator`, so the button emits and the server copies
    table.on("copy_idt", lambda e: ui.clipboard.write(e.args))
    on_select()

    def act(new_state: str):
        ids = selected_ids()
        store.set_state(slug, ids, new_state)
        _reload(slug, "probes")

    for name, state in (
        ("Lock", "locked"),
        ("Unlock", "designed"),
        ("Remove", "removed"),
        ("Restore", "designed"),
    ):
        acts[name].on_click(lambda _e, s=state: act(s))


# ── Genes ────────────────────────────────────────────────────


def _genes_tab(slug: str, meta: dict, live: list[dict]) -> None:
    counts: dict[str, int] = {}
    tids: dict[str, set] = {}
    for p in live:
        g = p["probe"].target.gene_symbol
        counts[g] = counts.get(g, 0) + 1
        tids.setdefault(g, set()).add(p["probe"].target.transcript_id)
    genes = list(
        dict.fromkeys(
            meta["genes"]
            + [v.split()[0] for v in meta["variants"]]
            + meta.get("genotyping_genes", [])
        )
    )
    notes = meta.get("gene_notes", {})
    if not genes:
        ui.label("No genes yet. Add them on the Design tab.").classes("pl-sub")
        return
    expr = meta.get("expression") or {}
    levels = expr.get("genes", {})
    with ui.row().classes("items-center").style("gap: 8px; margin-bottom: 8px"):
        secondary(
            "Show expression",
            icon="bar_chart",
            on_click=lambda: _expression_dialog(slug, genes, expr),
        )
        ui.label(
            f"{expr['source']} · tissue: {expr['tissue']} · human values, matched by gene symbol"
            if expr
            else "Expression levels from the Human Protein Atlas (human data)."
        ).classes("pl-meta")
    rows = []
    for g in genes:
        lv = levels.get(g, {})
        flag = lv.get("flag", "")
        level = ("no data" if lv.get("ntpm") is None else f"{lv['ntpm']:,.0f}") if lv else ""
        level_html = level + (
            f' <span class="pl-badge {"amber" if flag == "very high" else ""}">{flag}</span>'
            if flag
            else ""
        )
        cells = ", ".join(f"{c} {v:,.0f}" for c, v in lv.get("top_cells", []))
        if g in meta["genes_failed"]:
            st, note = badge("Needs retry"), meta["genes_failed"][g]
        elif g in meta["genes_not_found"]:
            st, note = (
                '<span class="pl-badge red">Not found</span>',
                notes.get(g, "No transcript in the source"),
            )
        elif counts.get(g):
            st, note = '<span class="pl-badge green">Designed</span>', notes.get(g, "")
        else:
            st, note = (
                '<span class="pl-badge">No probes</span>',
                notes.get(g, "Not run yet, or no site passed the rules"),
            )
        rows.append(
            {
                "gene": g,
                "tx": ", ".join(sorted(tids.get(g, []))),
                "probes": counts.get(g, 0),
                "status": st,
                "note": note,
                "level": level_html,
                "cells": cells,
            }
        )
    cols = [("gene", "Gene"), ("tx", "Transcript"), ("probes", "Probes"), ("status", "Status")]
    if expr:
        cols += [("level", f"nTPM in {expr['tissue']}"), ("cells", "Top cell types (nCPM)")]
    table = (
        ui.table(
            columns=[
                {"name": n, "label": l, "field": n, "align": "left"}
                for n, l in cols + [("note", "Note")]
            ],
            rows=rows,
            row_key="gene",
            pagination=0,
        )
        .props("flat dense hide-bottom")
        .classes("w-full")
    )
    table.add_slot(
        "body-cell-status", '<q-td :props="props"><span v-html="props.value"></span></q-td>'
    )
    table.add_slot(
        "body-cell-level",
        '<q-td :props="props" class="mono"><span v-html="props.value"></span></q-td>',
    )
    table.add_slot("body-cell-cells", '<q-td :props="props" class="t-2">{{ props.value }}</q-td>')
    if meta["genes_failed"]:
        primary("Retry failed genes", icon="refresh", on_click=lambda: _rerun(slug)).style(
            "margin-top: 10px"
        )


def _expression_dialog(slug: str, genes: list[str], expr: dict) -> None:
    """Pick a tissue; store an HPA expression snapshot (with its source) on the project."""
    with ui.dialog() as dlg, ui.card().style("min-width: 380px"):
        ui.label("Expression levels").style("font-weight: 500")
        with ui.row().classes("items-center no-wrap").style("gap: 6px"):
            spin = ui.spinner(size="sm")
            hint = ui.label(
                "Loading Human Protein Atlas tables (first time: download ~20 MB)…"
            ).classes("pl-meta")
        tissue = (
            ui.select([], label="Tissue", with_input=True).props("outlined dense").classes("w-full")
        )
        tissue.set_visibility(False)
        with ui.row().classes("w-full justify-end"):
            secondary("Cancel", on_click=dlg.close)
            go = primary("Show")
            go.set_enabled(False)

    async def load():
        try:
            options = await run.io_bound(expression.tissues)
        except Exception as e:  # noqa: BLE001 — e.g. offline on first use
            spin.set_visibility(False)
            hint.set_text(f"Couldn't load HPA tables: {e}")
            return
        spin.set_visibility(False)
        tissue.set_options(
            options,
            value=expr.get("tissue")
            or next((t for t in ("cerebral cortex", "brain") if t in options), options[0]),
        )
        tissue.set_visibility(True)
        hint.set_text(
            "nTPM per tissue (bulk RNA) and the top cell types (nCPM, single-cell). "
            f"Flags: low < {expression.LOW_NTPM:g}, very high ≥ {expression.HIGH_NTPM:g} nTPM "
            "(crowding risk; consider fewer probes)."
        )
        go.set_enabled(True)

    async def show():
        go.props("loading")
        try:
            levels = await run.io_bound(expression.gene_levels, genes, tissue.value)
        except Exception as e:  # noqa: BLE001 — shown to the user, button restored
            go.props(remove="loading")
            ui.notify(str(e), type="negative")
            return
        m = store.load_meta(slug)
        m["expression"] = {"tissue": tissue.value, "source": expression.source(), "genes": levels}
        store.save_meta(slug, m)
        store.log(slug, "expression", f"HPA levels in {tissue.value} for {_n(len(genes), 'gene')}")
        _reload(slug, "genes")

    go.on_click(show)
    dlg.open()
    ui.timer(0.1, load, once=True)


# ── Barcodes ─────────────────────────────────────────────────


def _barcodes_tab(slug: str, meta: dict) -> None:
    variants, _ = parse_hgvs_batch("\n".join(meta["variants"]))
    expected = {
        "expression": meta["genes"],
        "mutation": [
            n
            for v in variants
            for n in [v.probe_name_mut] + ([v.probe_name_wt] if meta["generate_wt"] else [])
        ],
        "genotyping": [species_label(meta["species"]), species_label(meta.get("species_b", ""))],
    }
    state = {p: {k: meta["barcodes"].get(k, "") for k in expected[p]} for p in meta["panels"]}
    tables = {}
    # Validate on blur/Enter only (one event per finished edit), so the re-render never
    # lands under the user's cursor while they type or paste into a cell.
    seq_cell = """<q-td :props="props"><q-input dense outlined class="mono full-width"
        v-model="props.row.seq" placeholder="ACGT…"
        @keydown.enter="$event.target.blur()"
        @blur="() => $parent.$emit('commit', {name: props.row.name, seq: props.row.seq})" />
        </q-td>"""
    status_cell = """<q-td :props="props"><span class="pl-badge"
        :class="props.row.msg === 'Empty' ? 'amber' : props.row.msg ? 'red' : 'green'"
        >{{ props.row.msg || 'OK' }}</span></q-td>"""
    columns = [
        {"name": "i", "label": "#", "field": "i", "align": "left"},
        {"name": "name", "label": "Name", "field": "name", "align": "left", "classes": "mono"},
        {"name": "seq", "label": "Barcode", "field": "seq", "align": "left"},
        {"name": "msg", "label": "Status", "field": "msg", "align": "left"},
    ]

    def refresh():
        flat = [(n, s) for st in state.values() for n, s in st.items()]
        probs = barcode_problems(flat)
        for p, t in tables.items():
            t.update_rows(
                [
                    {"i": i, "name": n, "seq": s, "msg": probs[n]}
                    for i, (n, s) in enumerate(state[p].items(), 1)
                ]
            )
        errors = sum(1 for v in probs.values() if v not in ("", "Empty"))
        filled = {n: s for n, s in flat if s}
        summary.set_text(f"{len(filled)} / {len(flat)} assigned · {_n(errors, 'error')}")
        pair = closest_pair({n: s for n, s in filled.items() if not set(s) - set("ACGT")})
        close.set_visibility(pair is not None)
        if pair:
            d, a, b = pair
            close.set_text(f"closest pair: {a} / {b}, {d} mismatch{'' if d == 1 else 'es'}")
            warn.set_visibility(d <= 2)
        else:
            warn.set_visibility(False)
        save_btn.set_enabled(errors == 0)
        err_hint.set_text(f"Fix {_n(errors, 'error')} before saving" if errors else "")

    def on_commit(panel, e):
        name = e.args["name"]
        if name in state[panel]:
            state[panel][name] = str(e.args["seq"]).strip().upper()
            refresh()

    def paste_dialog(panel):
        rows = state[panel]
        with ui.dialog() as dlg, ui.card().style("min-width: 440px"):
            box = ui.textarea(placeholder="One sequence per row").props("outlined dense autogrow")
            box.classes("w-full mono")
            ui.label(
                "One sequence per row, in the order shown. Lines like name,seq or "
                "name<TAB>seq are matched by name."
            ).classes("pl-meta")

            def apply():
                by_name = {n.lower(): n for n in rows}
                lines = [ln.strip() for ln in (box.value or "").splitlines() if ln.strip()]
                plain, hit, ignored = [], set(), 0
                for ln in lines:
                    sep = "\t" if "\t" in ln else "," if "," in ln else ""
                    if not sep:
                        plain.append(ln.upper())
                        continue
                    name, _, seq = ln.partition(sep)
                    key = by_name.get(name.strip().lower())
                    if key is None:
                        ignored += 1
                    else:
                        rows[key] = seq.strip().upper()
                        hit.add(key)
                # Column paste: from row 1, overwriting, as the dialog hint promises.
                order = list(rows)
                for n, seq in zip(order, plain, strict=False):
                    rows[n] = seq
                    hit.add(n)
                ignored += max(0, len(plain) - len(order))
                dlg.close()
                box.set_value("")
                ui.notify(f"{len(lines)} pasted · {_n(len(hit), 'row')} filled · {ignored} ignored")
                refresh()

            with ui.row().classes("w-full justify-end").style("gap: 8px"):
                secondary("Cancel", on_click=dlg.close)
                primary("Apply", on_click=apply)
        return dlg

    with ui.row().classes("w-full items-start no-wrap").style("gap: 24px"):
        for panel in meta["panels"]:
            with ui.column().style("flex: 1; min-width: 0; gap: 0"):
                label(f"{PANEL_NAME[panel]}")
                t = ui.table(columns=columns, rows=[], row_key="name", pagination=0)
                t.props("flat dense hide-pagination").classes("w-full")
                t.add_slot("body-cell-seq", seq_cell)
                t.add_slot("body-cell-msg", status_cell)
                t.on("commit", lambda e, p=panel: on_commit(p, e))
                tables[panel] = t
                dlg = paste_dialog(panel)
                secondary("Paste column", on_click=dlg.open).style("margin-top: 8px")

    with ui.row().classes("items-center").style("gap: 8px; margin-top: 12px"):
        summary = ui.label().classes("pl-meta")
        close = ui.label().classes("pl-meta")
        warn = ui.label("may cross-hybridise").classes("pl-badge amber")

    def save():
        new = {n: s for st in state.values() for n, s in st.items() if s}
        m = store.load_meta(slug)
        m["barcodes"] = new
        store.save_meta(slug, m)
        n = store.apply_barcodes(slug)
        ui.notify(f"Barcodes saved · {_n(n, 'probe')} updated")
        _reload(slug, "barcodes")

    with ui.row().classes("items-center").style("gap: 12px; margin-top: 12px"):
        save_btn = primary("Save barcodes", on_click=save)
        err_hint = ui.label().classes("t-red").style("font-size: 12px")
    ui.label(
        "The SciLifeLab L-probe barcode tool isn't connected yet; paste assigned barcodes here."
    ).classes("pl-meta").style("margin-top: 6px")
    refresh()


# ── Files ────────────────────────────────────────────────────


def _files_tab(slug: str) -> None:
    blockers = {"n": 0}

    def sync_export(_e=None):
        # blockers are hard errors for an order; the plain-text formats stay available
        locked = blockers["n"] > 0 and fmt.value == "plate"
        export_btn.set_enabled(not locked)
        msg = f"Fix {_n(blockers['n'], 'blocker')} before an IDT order" if locked else ""
        hint.set_text(msg)
        export_btn.props(f'title="{msg}"' if locked else None, remove="title")

    @ui.refreshable
    def check() -> None:
        findings = run_qc(slug)  # live on every render, never stored
        blockers["n"] = sum(f[0] == "BLOCKER" for f in findings)
        ui.html(
            f'<div class="pl-sub">{_n(len(findings), "finding")} · {_n(blockers["n"], "blocker")}</div>'
        )
        if findings:
            qc_table(findings)

    def rerun():
        check.refresh()
        sync_export()
        next_steps.refresh()

    label("Check before export")
    check()
    secondary("Re-run check", icon="refresh", on_click=rerun).style("margin-top: 6px")
    with ui.row().classes("items-center").style("gap: 12px; margin-top: 10px"):
        fmt = ui.radio(
            {k: v[0] for k, v in store.EXPORT_FORMATS.items()}, value="plate", on_change=sync_export
        ).props("dense inline")
        passing = ui.checkbox("QC passing only", value=True).props("dense")
        export_btn = primary("Export", icon="download")
        hint = ui.label().classes("t-red").style("font-size: 12px")
    sync_export()
    _order_settings(slug).bind_visibility_from(fmt, "value", value="plate")
    status = ui.column().style("gap: 6px; margin-top: 6px")

    def run_export():
        lines, errors = store.export_with_errors(slug, fmt.value, passing.value)
        status.clear()
        with status:
            ok = [x for x in lines if x not in errors]
            if ok:
                ui.label("\n".join(ok)).classes("pl-sub").style("white-space: pre-line")
            if errors:
                with ui.element("div").classes("pl-banner red"):
                    ui.label("\n".join(errors)).style("white-space: pre-line")
                    if any("barcode" in x.lower() for x in errors):
                        ui.link("Go to Barcodes", f"/project/{slug}?tab=barcodes")
        files.refresh()
        order_banner.refresh()
        next_steps.refresh()

    export_btn.on_click(run_export)

    label("Files")

    @ui.refreshable
    def files():
        paths = store.exports(slug)
        if not paths:
            ui.label("Nothing exported yet.").classes("pl-meta")
        for p in paths:
            with ui.row().classes("items-center no-wrap").style("gap: 10px"):
                ui.label(p.name).classes("mono")
                ui.label(
                    ago(
                        datetime.datetime.fromtimestamp(p.stat().st_mtime).isoformat(
                            timespec="seconds"
                        )
                    )
                ).classes("pl-meta")
                ui.button("Download", on_click=lambda _e, p=p: ui.download(p)).props(
                    "flat dense no-caps size=sm"
                ).style("color: var(--pl-link)")

    files()


def _order_settings(slug: str):
    """Plate size, pooling and your own IDT prices, saved on the project as you type."""
    cfg = store.order_settings(store.load_meta(slug))
    # the old UI could save a purification its scale does not offer
    allowed0 = plates.SCALES[cfg["scale"]][1]
    purification0 = cfg["purification"] if cfg["purification"] in allowed0 else allowed0[0]

    def save(key, value):
        m = store.load_meta(slug)
        m["order_settings"] = {**store.order_settings(m), key: value}
        store.save_meta(slug, m)

    with ui.row().classes("items-end").style("gap: 10px; margin-top: 8px") as box:
        ui.select(
            {96: "96-well", 384: "384-well"},
            value=cfg["plate_size"],
            label="Plate",
            on_change=lambda e: save("plate_size", e.value),
        ).props("outlined dense").style("width: 110px")

        def on_scale(e):
            allowed = plates.SCALES[e.value][1]
            purification.set_options(allowed)
            if purification.value not in allowed:
                purification.set_value(allowed[0])  # its on_change saves it
            save("scale", e.value)

        ui.select(
            list(plates.SCALES),
            value=cfg["scale"],
            label="IDT scale",
            on_change=on_scale,
        ).props("outlined dense").style("width: 320px")
        purification = (
            ui.select(
                allowed0,
                value=purification0,
                label="Purification",
                on_change=lambda e: save("purification", e.value),
            )
            .props("outlined dense")
            .style("width: 230px")
        )
        for key, title in [
            ("stock_um", "Stock µM"),
            ("per_probe_um", "Per probe in pool µM"),
            ("pool_ul", "Pool µL"),
            ("per_dna_base", "Price / DNA base"),
            ("per_rna_base", "Price / RNA base"),
            ("per_phos", "5′-Phos fee"),
        ]:
            ui.number(
                title,
                value=cfg[key],
                min=0,
                format="%g",
                on_change=lambda e, k=key: save(k, float(e.value or 0)),
            ).props("outlined dense").style("width: 130px")
        ui.input(
            "Currency", value=cfg["currency"], on_change=lambda e: save("currency", e.value)
        ).props("outlined dense").style("width: 80px")
    return box


# ── History ──────────────────────────────────────────────────


def _history_tab(slug: str) -> None:
    rows = list(reversed(store.history(slug)))
    ui.table(
        columns=[
            {"name": n, "label": l, "field": n, "align": "left"}
            for n, l in [("time", "Time"), ("action", "Action"), ("detail", "Detail")]
        ],
        rows=[{**r, "time": r["time"].replace("T", " "), "key": i} for i, r in enumerate(rows)],
        row_key="key",
        pagination=0,
    ).props("flat dense hide-bottom").classes("w-full")


def _markers_dialog(slug: str, box) -> None:
    """Pick cell types; tick HPA 'cell type enriched' genes to append to the gene list."""
    with ui.dialog() as dlg, ui.card().style("min-width: 560px; max-width: 720px"):
        ui.label("Add markers from cell types").style("font-weight: 500")
        with ui.row().classes("items-center no-wrap").style("gap: 6px"):
            spin = ui.spinner(size="sm")
            hint = ui.label("Loading Human Protein Atlas cell types…").classes("pl-meta")
        search = (
            ui.input(placeholder="Search all cell types")
            .props("outlined dense clearable")
            .classes("w-full")
        )
        search.set_visibility(False)
        tiles = (
            ui.element("div")
            .classes("w-full")
            .style(
                "display: grid; grid-template-columns: repeat(auto-fill, minmax(118px, 1fr)); gap: 6px"
            )
        )
        types_box = ui.row().classes("w-full").style("gap: 4px")
        picked_box = ui.row().classes("w-full").style("gap: 4px")
        listing = ui.column().classes("w-full").style("gap: 0; max-height: 300px; overflow: auto")
        with ui.row().classes("w-full justify-end"):
            secondary("Cancel", on_click=dlg.close)
            add = primary("Add selected")
    ticks: dict[str, tuple] = {}
    chosen: list[str] = []
    state: dict = {"groups": [], "open": None}

    async def load():
        try:
            types = await run.io_bound(expression.cell_types)
        except Exception as e:  # noqa: BLE001 — e.g. offline on first use
            spin.set_visibility(False)
            hint.set_text(f"Couldn't load HPA tables: {e}")
            return
        spin.set_visibility(False)
        state["groups"] = expression.cell_groups(types)
        search.set_visibility(True)
        hint.set_text(
            "Pick a tissue, then cell types. Genes at least 4× higher in the cell type than in any other "
            "(HPA 'cell type enriched'), highest first. Human data, matched by gene symbol."
        )
        draw()

    def draw():
        tiles.clear()
        with tiles:
            for name, icon, members in state["groups"]:
                n = sum(t in chosen for t in members)
                active = name == state["open"] and not search.value
                tile = (
                    ui.column()
                    .classes("items-center cursor-pointer")
                    .style(
                        "gap: 2px; padding: 8px 4px; border-radius: 8px; text-align: center; "
                        f"border: 1px solid {'var(--pl-link)' if active else 'var(--pl-line-strong)'}; "
                        f"background: {'var(--pl-blue-bg)' if active else 'transparent'}"
                    )
                )
                tile.on("click", lambda name=name: open_group(name))
                with tile:
                    ui.icon(icon, size="28px").style("color: var(--pl-text-2)")
                    ui.label(name).style("font-size: 12px; font-weight: 500; line-height: 1.2")
                    ui.label(f"{n} picked" if n else _n(len(members), "type")).classes(
                        "pl-meta"
                    ).style(f"font-size: 11px; {'color: var(--pl-link)' if n else ''}")
        types_box.clear()
        q = (search.value or "").strip().lower()
        shown = (
            sorted({t for _, _, m in state["groups"] for t in m if q in t})
            if q
            else next((m for name, _, m in state["groups"] if name == state["open"]), [])
        )
        with types_box:
            if q and not shown:
                ui.label("No cell type matches.").classes("pl-meta")
            for t in shown:
                ui.chip(
                    t,
                    selectable=True,
                    selected=t in chosen,
                    color="primary",
                    on_selection_change=lambda e, t=t: toggle(t, e.value),
                ).props("dense outline")
        picked_box.clear()
        with picked_box:
            if chosen:
                ui.label("Picked:").classes("pl-meta")
            for t in chosen:
                ui.chip(
                    t,
                    removable=True,
                    color="primary",
                    text_color="white",
                    on_value_change=lambda _e, t=t: toggle(t, False),
                ).props("dense")

    def open_group(name: str):
        state["open"] = None if state["open"] == name else name
        search.value = ""  # draws via on_value_change
        draw()

    async def toggle(t: str, on: bool):
        if on and t not in chosen:
            chosen.append(t)
        elif not on and t in chosen:
            chosen.remove(t)
        draw()
        await show()

    async def show():
        kept = {
            g for g, (cb, _) in ticks.items() if cb.value
        }  # picking another cell type keeps earlier ticks
        # every lookup before any drawing: two quick picks then can't interleave and duplicate a section
        found_by = {ct: await run.io_bound(expression.markers, ct, 15) for ct in list(chosen)}
        if list(found_by) != chosen:  # picks changed while looking up; the newer call draws
            return
        listing.clear()
        ticks.clear()
        have = {g.strip().upper() for g in (box.value or "").splitlines()}
        for ct, found in found_by.items():
            with listing:
                ui.html(f'<div class="pl-label">{escape(ct)} · {len(found)} enriched</div>')
                for h in found:
                    already = h["gene"] in have
                    fold = f" · {h['fold']:g}×" if h["fold"] else ""
                    cb = ui.checkbox(
                        f"{h['gene']}  {h['ncpm']:,.0f} nCPM{fold}"
                        + (" · in list" if already else ""),
                        value=h["gene"] in kept and not already,
                    ).props("dense")
                    cb.set_enabled(not already)
                    ticks[h["gene"]] = (cb, ct)

    def add_selected():
        rodent = store.load_meta(slug)["species"] in ("Mus musculus", "Rattus norvegicus")
        # HPA symbols are human (MOG); mouse and rat genes are written Mog
        chosen = [
            (g.capitalize() if rodent else g, ct) for g, (cb, ct) in ticks.items() if cb.value
        ]
        if not chosen:
            ui.notify("Tick at least one gene", type="warning")
            return
        box.value = "\n".join(
            [x for x in (box.value or "").splitlines() if x.strip()] + [g for g, _ in chosen]
        )
        m = store.load_meta(slug)
        m.setdefault("marker_sources", {}).update(
            {g: f"HPA cell type enriched: {ct}" for g, ct in chosen}
        )
        store.save_meta(slug, m)
        ui.notify(f"Added {len(chosen)} gene(s). Save or run to keep them.")
        dlg.close()

    search.on_value_change(lambda _e: draw())
    add.on_click(add_selected)
    dlg.open()
    ui.timer(0.1, load, once=True)


# ── Settings: inputs, parameters, run ────────────────────────


def _blast_section(meta: dict) -> dict:
    """Local off-target check of both arms against a transcriptome DB built with makeblastdb."""
    cfg = meta.get("blast") or {}
    found = blast.blast_available()
    warn = blast.source_mismatch(cfg.get("db", ""), meta["source"]) if cfg.get("db") else ""
    if warn:
        ui.html(f'<div class="pl-banner">⚠ {escape(warn)}</div>')
    ui.label(
        "BLAST+ found on PATH."
        if found
        else "BLAST+ not found: install NCBI BLAST+ (win64 installer) and restart the app."
    ).classes("pl-meta")
    db = (
        ui.input(
            "BLAST database", value=cfg.get("db", ""), placeholder="e.g. .cache/blastdb/GRCh38_rna"
        )
        .props("outlined dense")
        .classes("w-full mono")
    )
    with ui.row().classes("w-full items-end no-wrap").style("gap: 6px"):
        fasta = (
            ui.input("…or build one from a transcript FASTA", placeholder="C:/data/GRCh38_rna.fna")
            .props("outlined dense")
            .classes("mono")
            .style("flex: 1")
        )
        build_btn = secondary("Build", icon="build")
    enabled = ui.checkbox(
        "Run BLAST on design (expression and mutation panels)", value=bool(cfg.get("enabled"))
    ).props("dense")
    ui.label(
        "Use the same source as the design (NCBI RefSeq or Ensembl): hits count as on-target only "
        "when their IDs match the gene's transcripts. Off-targets are flagged, not removed."
    ).classes("pl-meta")
    for el in (db, fasta, enabled, build_btn):
        el.set_enabled(found)

    async def build():
        build_btn.set_enabled(False)
        build_btn.props("loading")
        try:
            db.value = await run.io_bound(blast.build_db, fasta.value.strip())
            ui.notify("Database built. Save to keep it.", type="positive")
        except Exception as e:  # noqa: BLE001 — makeblastdb errors are shown, not swallowed
            ui.notify(str(e), type="negative")
        finally:
            build_btn.props(remove="loading")
            build_btn.set_enabled(True)

    build_btn.on_click(build)
    return {"db": db, "enabled": enabled}


def _settings_tab(slug: str, meta: dict, presets: dict) -> None:
    fields: dict = {}
    with ui.row().classes("w-full no-wrap items-start").style("gap: 24px"):
        with ui.column().style("width: 440px; gap: 0; flex-shrink: 0"):
            with ui.row().style("margin-bottom: 8px; gap: 6px"):
                run_btn = primary("Run design", icon="play_arrow")
                secondary("Save", on_click=lambda: save() and ui.notify("Saved"))
                cancel_btn = secondary("Cancel", on_click=runner.cancel)
            for panel, proto in meta["panels"].items():
                label(f"{PANEL_NAME[panel]} · {proto}")
                if panel == "expression":
                    fields["genes"] = (
                        ui.textarea(placeholder="ACTB\nGAPDH\nKRT5", value="\n".join(meta["genes"]))
                        .props("outlined dense")
                        .classes("w-full mono")
                    )
                    secondary(
                        "Add markers from cell types",
                        icon="add",
                        on_click=lambda box=fields["genes"]: _markers_dialog(slug, box),
                    ).style("margin-top: 4px")
                elif panel == "genotyping":
                    ui.label(
                        f"{meta['species']} vs {meta['species_b']} · orthologs matched by gene symbol"
                    ).classes("pl-meta")
                    fields["geno"] = (
                        ui.textarea(
                            placeholder="Actb\nGapdh\nMbp",
                            value="\n".join(meta.get("genotyping_genes", [])),
                        )
                        .props("outlined dense")
                        .classes("w-full mono")
                    )
                    fields["sites"] = (
                        ui.number(
                            "Sites per gene", value=meta.get("sites_per_gene", 3), min=1, max=20
                        )
                        .props("outlined dense")
                        .style("width: 160px")
                    )
                else:
                    fields["variants"] = (
                        ui.textarea(
                            placeholder="KRAS c.35G>A\nTP53 c.742C>T",
                            value="\n".join(meta["variants"]),
                        )
                        .props("outlined dense")
                        .classes("w-full mono")
                    )
                    hint = ui.label("").classes("pl-meta")
                    fields["wt"] = ui.checkbox(
                        "Also design the wild-type probe", value=meta["generate_wt"]
                    ).props("dense")

                    def show_parse(_e=None, box=fields["variants"], hint=hint):
                        v, errors = parse_hgvs_batch(box.value or "")
                        hint.set_text(
                            f"{len(v)} mutation(s) read"
                            + (f" · can't read: {', '.join(errors[:3])}" if errors else "")
                        )

                    fields["variants"].on_value_change(show_parse)
                    show_parse()
                preset = presets[preset_id(proto)]
                values = {
                    **{f: getattr(preset, f) for f, _, _ in PARAMS},
                    **meta["overrides"].get(panel, {}),
                }
                with ui.expansion("Parameters", icon="tune").classes("w-full").props("dense"):
                    if panel in ("mutation", "genotyping"):
                        ui.label(
                            "The junction is fixed on each variant, so these rules only flag probes."
                        ).classes("pl-meta")
                    with ui.grid(columns=3).style("gap: 6px"):
                        fields[panel] = {
                            f: ui.number(text, value=values[f]).props("outlined dense")
                            for f, text, _ in PARAMS
                        }
                    if panel == "expression" and Protocol(proto) == Protocol.KOD:
                        fields[panel]["kod_3prime"] = (
                            ui.select(
                                KOD_3PRIME,
                                label="3′ end",
                                value=meta["overrides"].get(panel, {}).get("kod_3prime", "rna"),
                            )
                            .props("outlined dense")
                            .style("width: 260px; margin-top: 6px")
                        )
                        ui.label(
                            "All DNA writes the 3′ base as DNA: same arms and Tm, no RNA to order. "
                            "The lab's KODFISH notes ligate it for 24 h instead of 2 h at 45 °C. "
                            "Takes effect on the next design run."
                        ).classes("pl-meta")

            with (
                ui.expansion(
                    "Specificity · BLAST+",
                    icon="biotech",
                    value=bool((meta.get("blast") or {}).get("enabled")),
                )
                .classes("w-full")
                .props("dense")
                .style("margin-top: 10px")
            ):
                fields["blast"] = _blast_section(meta)

            def save() -> bool:
                m = store.load_meta(slug)
                m["blast"] = {
                    "enabled": fields["blast"]["enabled"].value,
                    "db": fields["blast"]["db"].value.strip(),
                }
                if "genes" in fields:
                    m["genes"] = list(
                        dict.fromkeys(
                            g.strip() for g in fields["genes"].value.splitlines() if g.strip()
                        )
                    )
                if "geno" in fields:
                    m["genotyping_genes"] = list(
                        dict.fromkeys(
                            g.strip() for g in fields["geno"].value.splitlines() if g.strip()
                        )
                    )
                    m["sites_per_gene"] = max(1, int(fields["sites"].value or 3))
                if "variants" in fields:
                    v, errors = parse_hgvs_batch(fields["variants"].value or "")
                    if errors:
                        ui.notify(
                            f"Can't read: {', '.join(errors[:3])}. Use GENE c.POSREF>ALT",
                            type="warning",
                        )
                        return False
                    m["variants"], m["generate_wt"] = [x.hgvs for x in v], fields["wt"].value
                for panel, proto in m["panels"].items():
                    preset = presets[preset_id(proto)]
                    sel = fields[panel].get("kod_3prime")
                    m["overrides"][panel] = panel_overrides(
                        preset,
                        {f: fields[panel][f].value for f, _, _ in PARAMS},
                        sel.value if sel is not None else None,
                    )
                    try:  # rejects unsafe overrides before saving
                        build_active(preset, m["overrides"][panel])
                    except SafetyError as e:
                        ui.notify(f"{PANEL_NAME[panel]}: {e}", type="warning")
                        return False
                store.save_meta(slug, m)
                store.log(
                    slug,
                    "inputs saved",
                    f"{_n(len(m['genes']), 'gene')}, {_n(len(m['variants']), 'mutation')}",
                )
                return True

        with ui.column().style("flex: 1; min-width: 0; gap: 0"):
            label("Run log")
            last = (
                escape("\n".join(runner.lines[-300:]))
                if runner.slug == slug and runner.lines
                else "Not run in this session."
            )
            log_box = ui.html(f'<div class="pl-log">{last}</div>').classes("w-full")

    def poll():
        if runner.slug != slug:
            return
        log_box.set_content(
            f'<div class="pl-log">{escape(chr(10).join(runner.lines[-300:]))}</div>'
        )
        busy = runner.running
        run_btn.set_enabled(not busy)
        cancel_btn.set_visibility(busy)
        if not busy and timer.active and runner.lines:
            timer.deactivate()
            if runner.error:
                ui.notify(f"Design failed: {runner.error}", type="negative")
            else:
                _reload(slug, "probes")

    def run():
        try:
            if not save():
                return
        except Exception as e:  # noqa: BLE001 — e.g. a safety rule rejecting an override
            ui.notify(str(e), type="warning")
            return
        m = store.load_meta(slug)
        if not m["genes"] and not m["variants"] and not m.get("genotyping_genes"):
            ui.notify("Add genes or mutations first", type="warning")
            return
        if not runner.start(slug):
            ui.notify("Another design is running", type="warning")
            return
        timer.activate()

    run_btn.on_click(run)
    cancel_btn.set_visibility(runner.running and runner.slug == slug)
    timer = ui.timer(0.5, poll, active=runner.running and runner.slug == slug)
