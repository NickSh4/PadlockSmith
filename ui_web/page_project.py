"""An opened project: breadcrumb, header with actions, summary cards, and tabs
Probes · Genes · Barcodes · Files · History · Settings."""
from __future__ import annotations
import datetime
from html import escape

from nicegui import ui

from core.restraints import build_active, load_all_presets
from core.genotyping import species_label
from core.variants import parse_hgvs_batch
from data import project_store as store
from data.models import SPECIES_REGISTRY
from export.idt_export import parse_barcodes

from .layout import page_shell, label, primary, secondary, badge, ago
from .worker import runner, preset_id

PANEL_NAME = {"expression": "Expression panel", "mutation": "Mutation panel",
              "genotyping": "Genotyping panel"}
TABS = ["probes", "genes", "barcodes", "files", "history", "settings"]
PARAMS = [  # (field, label, kind)
    ("arm_length_min", "Arm min (nt)", int), ("arm_length_max", "Arm max (nt)", int),
    ("tm_min", "Tm min (°C)", float), ("tm_max", "Tm max (°C)", float), ("tm_delta_max", "ΔTm max", float),
    ("gc_min", "GC min", float), ("gc_max", "GC max", float),
    ("homopolymer_max", "Homopolymer max", int), ("top_n_per_gene", "Probes per gene", int),
]


def _buffer(p) -> str:
    parts = [f"{p.na_conc * 1000:g} mM Na⁺" if p.na_conc else "",
             f"{p.mg_conc * 1000:g} mM Mg²⁺" if p.mg_conc else "",
             f"{p.formamide_pct:g}% FA" if p.formamide_pct else "",
             f"{p.dmso_pct:g}% DMSO" if p.dmso_pct else ""]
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
                    ui.button(icon="edit", on_click=lambda: _rename_dialog(slug), color=None) \
                        .props("flat dense round size=xs").style("color: var(--pl-text-3)")
                    ui.html(badge(store.status(meta, probes)))
                build = getattr(SPECIES_REGISTRY.get(meta["species"]), "genome_build", "")
                species = (f'{meta["species"]} vs {meta["species_b"]}' if meta.get("species_b")
                           else meta["species"])
                bits = [" + ".join(dict.fromkeys(meta["panels"].values())), species, build]
                for panel, proto in meta["panels"].items():
                    pre = presets[preset_id(proto)]
                    bits.append(f'{pre.id} <span class="mono t-muted">#{pre.compute_hash()[:6]}</span> · '
                                f'{_buffer(pre)}')
                ui.html('<div class="pl-sub">' + " · ".join(b for b in bits if b) + "</div>")
            ui.element("div").style("flex: 1")
            with ui.row().classes("no-wrap").style("gap: 6px; flex-shrink: 0"):
                secondary("Re-run", icon="refresh", on_click=lambda: _rerun(slug))
                primary("Export", icon="download", on_click=lambda: ui.navigate.to(f"/project/{slug}?tab=files"))
                with ui.button(icon="more_horiz", color=None).props("flat dense size=sm").classes("pl-icon"):
                    with ui.menu().props("auto-close"):
                        ui.menu_item("Rename", on_click=lambda: _rename_dialog(slug))
                        ui.menu_item("Duplicate", on_click=lambda: ui.navigate.to(f"/project/{store.duplicate(slug)}"))
                        ui.menu_item("Unarchive" if meta.get("archived") else "Archive",
                                     on_click=lambda: (store.set_archived(slug, not meta.get("archived")),
                                                       ui.navigate.to("/")))

        n_retry = len(meta["genes_failed"])
        blast = {True: "Pass", False: "Off-targets", None: "Not run"}
        blast_states = {p["probe"].qc_report.blast_pass for p in live}
        blast_text = "Not run" if blast_states <= {None} else (
            "Off-targets" if False in blast_states else blast[True])
        barcoded = sum("N" not in p["probe"].lbar_seq.upper() for p in live)
        n_genes = len(meta["genes"]) + len(meta["variants"]) + len(meta.get("genotyping_genes", []))
        ui.html('<div class="pl-cards">'
                f'<div><span>Genes</span><b>{n_genes - n_retry}'
                + (f' <small>+{n_retry} retry</small>' if n_retry else "") + '</b></div>'
                f'<div><span>Probes</span><b>{len(live)}</b></div>'
                f'<div><span>QC pass</span><b>{sum(p["probe"].passes_qc for p in live)}</b></div>'
                f'<div><span>BLAST</span><b>{blast_text}</b></div>'
                f'<div><span>Barcoded</span><b>{barcoded} / {len(live)}</b></div></div>').classes("w-full")

        tab = tab if tab in TABS else ("probes" if probes else "settings")
        with ui.tabs(value=tab).props("dense align=left no-caps inline-label").classes("w-full") as tabs:
            for t in TABS:
                ui.tab(t, label=t.capitalize())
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

        if meta["ordered_revision"] is not None and meta["revision"] > meta["ordered_revision"]:
            ordered = next((h["time"] for h in reversed(store.history(slug))
                            if h["action"] == "exported" and "_idt" in h["detail"]), "")
            ui.html(f'<div class="pl-banner">⚠ Changed since the IDT order'
                    f'{" of " + ordered[:10] if ordered else ""} (revision {meta["ordered_revision"]} → '
                    f'{meta["revision"]}). Re-export before re-ordering.</div>')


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
        name = ui.input(value=store.load_meta(slug)["name"]).props("outlined dense autofocus").classes("w-full")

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
        ui.label("No probes yet. Add genes or mutations under Settings and run the design.").classes("pl-sub")
        return
    cols = [{"name": n, "label": l, "field": n, "align": a} for n, l, a in [
        ("name", "Probe", "left"), ("pos", "Pos", "right"), ("arms", "Arm 3′ · arm 5′", "left"),
        ("rn", "rN", "left"), ("tm", "Tm", "right"), ("dtm", "ΔTm", "right"), ("qc", "QC", "left"),
        ("lbar", "LbarID", "left"), ("state", "State", "left")]]
    rows, counter, last = [], {}, None
    for p in probes:
        c = p["probe"]
        key = (p["panel"], c.target.gene_symbol, c.target.transcript_id)
        if key != last:
            n = sum(1 for q in probes if (q["panel"], q["probe"].target.gene_symbol,
                                          q["probe"].target.transcript_id) == key)
            what = (f"{n // 2} site{'s' if n // 2 != 1 else ''} · genotyping panel"
                    if p["panel"] == "genotyping" else f"{n} probe{'s' if n != 1 else ''}"
                    + (" · mutation panel" if p["panel"] == "mutation" else ""))
            rows.append({"id": f"group:{len(rows)}",
                         "group": f"{c.target.gene_symbol} · {c.target.transcript_id} · {what}"})
            last = key
        counter[c.target.gene_symbol] = counter.get(c.target.gene_symbol, 0) + 1
        lbar = "—" if "N" in c.lbar_seq.upper() else (c.lbar_seq[:8] + "…")
        state_icon = {"locked": "🔒 Locked", "removed": "Removed", "designed": "Designed"}[p["state"]]
        rows.append({"id": p["id"], "state_raw": p["state"],
                     "name": c.lbar_id if p["panel"] == "mutation"
                     else f"{c.target.gene_symbol}-{c.junction_pos} · {c.lbar_id}" if p["panel"] == "genotyping"
                     else f"{c.target.gene_symbol}-{counter[c.target.gene_symbol]:02d}",
                     "pos": c.junction_pos, "arms": f"{c.arm3[:10]}… · {c.arm5[:10]}…",
                     "rn": c.rn_bases or "—", "tm": f"{(c.arm3_tm + c.arm5_tm) / 2:.1f}",
                     "dtm": f"{abs(c.arm3_tm - c.arm5_tm):.1f}", "qc": _qc(c), "lbar": lbar,
                     "state": state_icon, "issues": "; ".join(c.qc_errors + c.qc_warnings)})

    with ui.row().classes("items-center").style("gap: 6px; margin-bottom: 6px"):
        acts = {name: secondary(name) for name in ("Lock", "Unlock", "Remove", "Restore")}
        ui.label("Locked probes survive re-runs. Removed ones stay listed.").classes("pl-meta")
    table = ui.table(columns=cols, rows=rows, row_key="id", selection="multiple", pagination=0) \
        .props("flat dense hide-bottom").classes("w-full")
    table.add_slot("body", r'''
        <q-tr v-if="props.row.group" class="pl-group">
          <q-td colspan="100%">{{ props.row.group }}</q-td>
        </q-tr>
        <q-tr v-else :props="props" :class="props.row.state_raw === 'removed' ? 'pl-row-removed' : ''">
          <q-td auto-width><q-checkbox dense size="xs" v-model="props.selected"/></q-td>
          <q-td key="name" :props="props" class="mono c-name">{{ props.row.name }}</q-td>
          <q-td key="pos" :props="props" class="mono">{{ props.row.pos }}</q-td>
          <q-td key="arms" :props="props" class="mono t-2">{{ props.row.arms }}</q-td>
          <q-td key="rn" :props="props" class="mono">{{ props.row.rn }}</q-td>
          <q-td key="tm" :props="props" class="mono">{{ props.row.tm }}</q-td>
          <q-td key="dtm" :props="props" class="mono">{{ props.row.dtm }}</q-td>
          <q-td key="qc" :props="props" :title="props.row.issues"><span v-html="props.row.qc"></span></q-td>
          <q-td key="lbar" :props="props" class="mono">{{ props.row.lbar }}</q-td>
          <q-td key="state" :props="props" class="t-2">{{ props.row.state }}</q-td>
        </q-tr>''')

    def act(new_state: str):
        ids = [r["id"] for r in table.selected if not r["id"].startswith("group:")]
        if not ids:
            ui.notify("Select probes first", type="warning")
            return
        store.set_state(slug, ids, new_state)
        _reload(slug, "probes")
    for name, state in (("Lock", "locked"), ("Unlock", "designed"), ("Remove", "removed"), ("Restore", "designed")):
        acts[name].on_click(lambda _e, s=state: act(s))


# ── Genes ────────────────────────────────────────────────────

def _genes_tab(slug: str, meta: dict, live: list[dict]) -> None:
    counts: dict[str, int] = {}
    tids: dict[str, set] = {}
    for p in live:
        g = p["probe"].target.gene_symbol
        counts[g] = counts.get(g, 0) + 1
        tids.setdefault(g, set()).add(p["probe"].target.transcript_id)
    genes = list(dict.fromkeys(meta["genes"] + [v.split()[0] for v in meta["variants"]]
                               + meta.get("genotyping_genes", [])))
    notes = meta.get("gene_notes", {})
    if not genes:
        ui.label("No genes yet. Add them under Settings.").classes("pl-sub")
        return
    rows = []
    for g in genes:
        if g in meta["genes_failed"]:
            st, note = badge("Needs retry"), meta["genes_failed"][g]
        elif g in meta["genes_not_found"]:
            st, note = '<span class="pl-badge red">Not found</span>', notes.get(g, "No transcript in the source")
        elif counts.get(g):
            st, note = '<span class="pl-badge green">Designed</span>', notes.get(g, "")
        else:
            st, note = ('<span class="pl-badge">No probes</span>',
                        notes.get(g, "Not run yet, or no site passed the rules"))
        rows.append({"gene": g, "tx": ", ".join(sorted(tids.get(g, []))), "probes": counts.get(g, 0),
                     "status": st, "note": note})
    table = ui.table(columns=[{"name": n, "label": l, "field": n, "align": "left"} for n, l in
                              [("gene", "Gene"), ("tx", "Transcript"), ("probes", "Probes"),
                               ("status", "Status"), ("note", "Note")]],
                     rows=rows, row_key="gene", pagination=0).props("flat dense hide-bottom").classes("w-full")
    table.add_slot("body-cell-status", '<q-td :props="props"><span v-html="props.value"></span></q-td>')
    if meta["genes_failed"]:
        primary("Retry failed genes", icon="refresh", on_click=lambda: _rerun(slug)).style("margin-top: 10px")


# ── Barcodes ─────────────────────────────────────────────────

def _barcodes_tab(slug: str, meta: dict) -> None:
    variants, _ = parse_hgvs_batch("\n".join(meta["variants"]))
    expected = {
        "expression": meta["genes"],
        "mutation": [n for v in variants for n in [v.probe_name_mut] + ([v.probe_name_wt] if meta["generate_wt"] else [])],
        "genotyping": [species_label(meta["species"]), species_label(meta.get("species_b", ""))],
    }
    boxes = {}
    with ui.row().classes("w-full items-start no-wrap").style("gap: 24px"):
        for panel in meta["panels"]:
            with ui.column().style("flex: 1; min-width: 0; gap: 0"):
                keys = expected[panel]
                missing = [k for k in keys if k not in meta["barcodes"]]
                label(f"{PANEL_NAME[panel]} · name,barcode")
                boxes[panel] = ui.textarea(
                    value="\n".join(f"{k},{meta['barcodes'][k]}" for k in keys if k in meta["barcodes"]),
                    placeholder="\n".join(f"{k},ACGT…" for k in keys[:3]) or "name,ACGTACGTACGTACGTACGT") \
                    .props("outlined dense").classes("w-full mono")
                ui.label(f"{len(keys) - len(missing)} / {len(keys)} assigned"
                         + (f" · missing: {', '.join(missing[:6])}" + (" …" if len(missing) > 6 else "")
                            if missing else "")).classes("pl-meta")

    def save():
        try:
            new = {}
            for box in boxes.values():
                new.update(parse_barcodes((box.value or "").splitlines()))
        except ValueError as e:
            ui.notify(str(e), type="warning")
            return
        seqs = list(new.values())
        dup = sorted({s for s in seqs if seqs.count(s) > 1})
        if dup:
            ui.notify(f"Barcode used twice: {', '.join(dup)[:80]}", type="warning")
            return
        m = store.load_meta(slug)
        m["barcodes"] = new
        store.save_meta(slug, m)
        n = store.apply_barcodes(slug)
        ui.notify(f"Barcodes saved · {n} probes updated")
        _reload(slug, "barcodes")
    primary("Save barcodes", on_click=save).style("margin-top: 12px")
    ui.label("The SciLifeLab L-probe barcode tool isn't connected yet; paste assigned barcodes here.") \
        .classes("pl-meta").style("margin-top: 6px")


# ── Files ────────────────────────────────────────────────────

def _files_tab(slug: str) -> None:
    with ui.row().classes("items-center").style("gap: 12px"):
        fmt = ui.radio({k: v[0] for k, v in store.EXPORT_FORMATS.items()}, value="idt").props("dense inline")
        passing = ui.checkbox("QC passing only", value=True).props("dense")
        export_btn = primary("Export", icon="download")
    status = ui.label("").classes("pl-sub").style("white-space: pre-line; margin-top: 6px")

    def run_export():
        status.set_text("\n".join(store.export_project(slug, fmt.value, passing.value)))
        files.refresh()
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
                ui.label(ago(datetime.datetime.fromtimestamp(p.stat().st_mtime)
                             .isoformat(timespec="seconds"))).classes("pl-meta")
                ui.button("Download", on_click=lambda _e, p=p: ui.download(p)) \
                    .props("flat dense no-caps size=sm").style("color: var(--pl-link)")
    files()


# ── History ──────────────────────────────────────────────────

def _history_tab(slug: str) -> None:
    rows = list(reversed(store.history(slug)))
    ui.table(columns=[{"name": n, "label": l, "field": n, "align": "left"} for n, l in
                      [("time", "Time"), ("action", "Action"), ("detail", "Detail")]],
             rows=[{**r, "time": r["time"].replace("T", " "), "key": i} for i, r in enumerate(rows)],
             row_key="key", pagination=0).props("flat dense hide-bottom").classes("w-full")


# ── Settings: inputs, parameters, run ────────────────────────

def _settings_tab(slug: str, meta: dict, presets: dict) -> None:
    fields: dict = {}
    with ui.row().classes("w-full no-wrap items-start").style("gap: 24px"):
        with ui.column().style("width: 440px; gap: 0; flex-shrink: 0"):
            for panel, proto in meta["panels"].items():
                label(f"{PANEL_NAME[panel]} · {proto}")
                if panel == "expression":
                    fields["genes"] = ui.textarea(placeholder="ACTB\nGAPDH\nKRT5",
                                                  value="\n".join(meta["genes"])) \
                        .props("outlined dense").classes("w-full mono")
                elif panel == "genotyping":
                    ui.label(f'{meta["species"]} vs {meta["species_b"]} · orthologs matched by gene symbol') \
                        .classes("pl-meta")
                    fields["geno"] = ui.textarea(placeholder="Actb\nGapdh\nMbp",
                                                 value="\n".join(meta.get("genotyping_genes", []))) \
                        .props("outlined dense").classes("w-full mono")
                    fields["sites"] = ui.number("Sites per gene", value=meta.get("sites_per_gene", 3),
                                                min=1, max=20).props("outlined dense").style("width: 160px")
                else:
                    fields["variants"] = ui.textarea(placeholder="KRAS c.35G>A\nTP53 c.742C>T",
                                                     value="\n".join(meta["variants"])) \
                        .props("outlined dense").classes("w-full mono")
                    hint = ui.label("").classes("pl-meta")
                    fields["wt"] = ui.checkbox("Also design the wild-type probe",
                                               value=meta["generate_wt"]).props("dense")

                    def show_parse(_e=None, box=fields["variants"], hint=hint):
                        v, errors = parse_hgvs_batch(box.value or "")
                        hint.set_text(f"{len(v)} mutation(s) read"
                                      + (f" · can't read: {', '.join(errors[:3])}" if errors else ""))
                    fields["variants"].on_value_change(show_parse)
                    show_parse()
                preset = presets[preset_id(proto)]
                values = {**{f: getattr(preset, f) for f, _, _ in PARAMS}, **meta["overrides"].get(panel, {})}
                with ui.expansion("Parameters", icon="tune").classes("w-full").props("dense"):
                    if panel in ("mutation", "genotyping"):
                        ui.label("The junction is fixed on each variant, so these rules only flag probes.") \
                            .classes("pl-meta")
                    with ui.grid(columns=3).style("gap: 6px"):
                        fields[panel] = {f: ui.number(text, value=values[f]).props("outlined dense")
                                         for f, text, _ in PARAMS}

            def save() -> bool:
                m = store.load_meta(slug)
                if "genes" in fields:
                    m["genes"] = list(dict.fromkeys(g.strip() for g in fields["genes"].value.splitlines() if g.strip()))
                if "geno" in fields:
                    m["genotyping_genes"] = list(dict.fromkeys(
                        g.strip() for g in fields["geno"].value.splitlines() if g.strip()))
                    m["sites_per_gene"] = max(1, int(fields["sites"].value or 3))
                if "variants" in fields:
                    v, errors = parse_hgvs_batch(fields["variants"].value or "")
                    if errors:
                        ui.notify(f"Can't read: {', '.join(errors[:3])}. Use GENE c.POSREF>ALT", type="warning")
                        return False
                    m["variants"], m["generate_wt"] = [x.hgvs for x in v], fields["wt"].value
                for panel, proto in m["panels"].items():
                    preset = presets[preset_id(proto)]
                    m["overrides"][panel] = {f: kind(fields[panel][f].value) for f, _, kind in PARAMS
                                             if fields[panel][f].value is not None
                                             and kind(fields[panel][f].value) != getattr(preset, f)}
                    build_active(preset, m["overrides"][panel])  # rejects unsafe overrides before saving
                store.save_meta(slug, m)
                store.log(slug, "inputs saved", f"{len(m['genes'])} genes, {len(m['variants'])} mutations")
                return True

            with ui.row().style("margin-top: 14px; gap: 6px"):
                secondary("Save", on_click=lambda: save() and ui.notify("Saved"))
                run_btn = primary("Run design", icon="play_arrow")
                cancel_btn = secondary("Cancel", on_click=runner.cancel)

        with ui.column().style("flex: 1; min-width: 0; gap: 0"):
            label("Run log")
            last = escape("\n".join(runner.lines[-300:])) if runner.slug == slug and runner.lines \
                else "Not run in this session."
            log_box = ui.html(f'<div class="pl-log">{last}</div>').classes("w-full")

    def poll():
        if runner.slug != slug:
            return
        log_box.set_content(f'<div class="pl-log">{escape(chr(10).join(runner.lines[-300:]))}</div>')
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
