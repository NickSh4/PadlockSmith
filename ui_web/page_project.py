"""An opened project: header, summary strip, and tabs Design · Probes · Genes · Barcodes · Exports · History."""
from __future__ import annotations
from html import escape

from nicegui import ui

from core.restraints import load_all_presets
from core.variants import parse_hgvs_batch
from data import project_store as store
from export.csv_export import export_csv, export_tsv
from export.idt_export import export_idt_order, parse_barcodes

from .layout import page_shell, title, label, primary, secondary, badge
from .worker import runner, preset_id

PANEL_NAME = {"expression": "Expression panel", "mutation": "Mutation panel"}
TABS = ["design", "probes", "genes", "barcodes", "exports", "history"]
PARAMS = [  # (field, label, kind)
    ("arm_length_min", "Arm min (nt)", int), ("arm_length_max", "Arm max (nt)", int),
    ("tm_min", "Tm min (°C)", float), ("tm_max", "Tm max (°C)", float), ("tm_delta_max", "ΔTm max", float),
    ("gc_min", "GC min", float), ("gc_max", "GC max", float),
    ("homopolymer_max", "Homopolymer max", int), ("top_n_per_gene", "Probes per gene", int),
]


def render(slug: str, tab: str = "design"):
    meta, probes = store.load_meta(slug), store.load_probes(slug)
    live = [p for p in probes if p["state"] != "removed"]
    with page_shell(""):
        panels = " · ".join(f"{PANEL_NAME[k]}: {v}" for k, v in meta["panels"].items())
        with ui.row().classes("w-full items-center"):
            title(meta["name"], f"{escape(panels)} · {escape(meta['species'])} · {escape(meta['source'])} "
                                f"· revision {meta['revision']}")
            ui.element("div").style("flex: 1")
            ui.html(badge(store.status(meta, probes)))

        barcoded = sum("N" not in p["probe"].lbar_seq.upper() for p in live)
        ui.html('<div class="pl-strip">' + "".join(f"<div><b>{v}</b>{k}</div>" for k, v in [
            ("genes", len(meta["genes"])), ("mutations", len(meta["variants"])),
            ("probes", len(live)), ("QC pass", sum(p["probe"].passes_qc for p in live)),
            ("barcoded", f"{barcoded}/{len(live)}"),
            ("genes failed", len(meta["genes_failed"])),
        ]) + "</div>")
        if meta["ordered_revision"] is not None and meta["revision"] > meta["ordered_revision"]:
            ui.html(f'<div class="pl-banner">Changed since the IDT order '
                    f'(ordered revision {meta["ordered_revision"]}, now {meta["revision"]}). '
                    f'The panel no longer matches what was sent.</div>')

        with ui.tabs().props("dense align=left no-caps") as tabs:
            for t in TABS:
                ui.tab(t, label=t.capitalize())
        with ui.tab_panels(tabs, value=tab if tab in TABS else "design").classes("w-full") \
                .style("background: transparent"):
            with ui.tab_panel("design").style("padding: 12px 0"):
                _design_tab(slug, meta, live)
            with ui.tab_panel("probes").style("padding: 12px 0"):
                _probes_tab(slug, probes)
            with ui.tab_panel("genes").style("padding: 12px 0"):
                _genes_tab(slug, meta, live)
            with ui.tab_panel("barcodes").style("padding: 12px 0"):
                _barcodes_tab(slug, meta)
            with ui.tab_panel("exports").style("padding: 12px 0"):
                _exports_tab(slug, live)
            with ui.tab_panel("history").style("padding: 12px 0"):
                _history_tab(slug)


def _reload(slug: str, tab: str) -> None:
    ui.navigate.to(f"/project/{slug}?tab={tab}")


# ── Design ───────────────────────────────────────────────────

def _design_tab(slug: str, meta: dict, live: list[dict]) -> None:
    presets = load_all_presets()
    fields: dict = {}
    with ui.row().classes("w-full no-wrap items-start").style("gap: 24px"):
        with ui.column().style("width: 440px; gap: 0"):
            for panel, proto in meta["panels"].items():
                label(f"{PANEL_NAME[panel]} · {proto}")
                if panel == "expression":
                    fields["genes"] = ui.textarea(placeholder="ACTB\nGAPDH\nKRT5",
                                                  value="\n".join(meta["genes"])) \
                        .props("outlined dense").classes("w-full mono")
                else:
                    fields["variants"] = ui.textarea(placeholder="KRAS c.35G>A\nTP53 c.742C>T",
                                                     value="\n".join(meta["variants"])) \
                        .props("outlined dense").classes("w-full mono")
                    hint = ui.label("").classes("pl-meta")
                    fields["wt"] = ui.checkbox("Also design the wild-type probe", value=meta["generate_wt"])

                    def show_parse(_e=None, box=fields["variants"], hint=hint):
                        v, errors = parse_hgvs_batch(box.value or "")
                        hint.set_text(f"{len(v)} mutation(s) read"
                                      + (f" · can't read: {', '.join(errors[:3])}" if errors else ""))
                    fields["variants"].on_value_change(show_parse)
                    show_parse()
                preset = presets[preset_id(proto)]
                values = {**{f: getattr(preset, f) for f, _, _ in PARAMS}, **meta["overrides"].get(panel, {})}
                with ui.expansion("Parameters", icon="tune").classes("w-full").props("dense"):
                    if panel == "mutation":
                        ui.label("The junction is fixed on each variant, so these rules only flag probes.") \
                            .classes("pl-meta")
                    with ui.grid(columns=3).style("gap: 6px"):
                        fields[panel] = {f: ui.number(text, value=values[f]).props("outlined dense")
                                         for f, text, _ in PARAMS}

            def save() -> bool:
                m = store.load_meta(slug)
                if "genes" in fields:
                    m["genes"] = list(dict.fromkeys(g.strip() for g in fields["genes"].value.splitlines() if g.strip()))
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
                store.save_meta(slug, m)
                store.log(slug, "inputs saved",
                          f"{len(m['genes'])} genes, {len(m['variants'])} mutations")
                return True

            with ui.row().style("margin-top: 14px; gap: 8px"):
                secondary("Save", on_click=lambda: save() and ui.notify("Saved"))
                run_btn = primary("Run design")
                cancel_btn = secondary("Cancel", on_click=runner.cancel)

        with ui.column().style("flex: 1; min-width: 0; gap: 0"):
            label("Run log")
            last = escape(chr(10).join(runner.lines[-300:])) if runner.slug == slug and runner.lines                 else "Not run in this session."
            log_box = ui.html(f'<div class="pl-log">{last}</div>').classes("w-full")
            label(f"Probes ({len(live)})")
            _compact_table([p for p in live])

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
                _reload(slug, "design")

    def run():
        if not save():
            return
        m = store.load_meta(slug)
        if not m["genes"] and not m["variants"]:
            ui.notify("Add genes or mutations first", type="warning")
            return
        if not runner.start(slug):
            ui.notify("Another design is running", type="warning")
            return
        timer.activate()

    run_btn.on_click(run)
    cancel_btn.set_visibility(False)
    timer = ui.timer(0.5, poll, active=runner.running and runner.slug == slug)


def _compact_table(live: list[dict]) -> None:
    cols = [{"name": n, "label": l, "field": n, "align": "left"} for n, l in
            [("gene", "Gene"), ("probe", "Probe"), ("junction", "Junction"), ("qc", "QC"), ("score", "Score")]]
    rows = [{"id": p["id"], "gene": p["probe"].target.gene_symbol, "probe": p["probe"].lbar_id,
             "junction": p["probe"].junction_pos, "score": f'{p["probe"].score.total:.2f}',
             "qc": "pass" if p["probe"].passes_qc else "fail"} for p in live]
    ui.table(columns=cols, rows=rows, row_key="id", pagination=15).props("flat dense").classes("w-full")


# ── Probes ───────────────────────────────────────────────────

def _probes_tab(slug: str, probes: list[dict]) -> None:
    cols = [{"name": n, "label": l, "field": n, "align": a, "sortable": True} for n, l, a in [
        ("panel", "Panel", "left"), ("gene", "Gene", "left"), ("probe", "Probe", "left"),
        ("junction", "Junction", "right"), ("arm3", "Arm 3′ (5′-P)", "left"), ("rn", "rN", "left"),
        ("arm5", "Arm 5′", "left"), ("tm", "Tm 3′/5′", "right"), ("score", "Score", "right"),
        ("qc", "QC", "left"), ("state", "State", "left")]]
    rows = [{"id": p["id"], "panel": p["panel"][:3].capitalize(), "gene": p["probe"].target.gene_symbol,
             "probe": p["probe"].lbar_id, "junction": p["probe"].junction_pos,
             "arm3": p["probe"].arm3, "rn": p["probe"].rn_bases, "arm5": p["probe"].arm5,
             "tm": f'{p["probe"].arm3_tm:.0f}/{p["probe"].arm5_tm:.0f}',
             "score": f'{p["probe"].score.total:.2f}',
             "qc": badge("pass") if p["probe"].passes_qc else badge("fail"),
             "issues": "; ".join(p["probe"].qc_errors + p["probe"].qc_warnings),
             "state": badge(p["state"])} for p in probes]
    if not rows:
        ui.label("No probes yet. Run a design.").classes("pl-meta")
        return
    with ui.row().classes("items-center").style("gap: 8px; margin-bottom: 8px"):
        acts = {name: secondary(name) for name in ("Lock", "Unlock", "Remove", "Restore")}
        ui.label("Select rows, then act. Locked probes survive re-runs; removed ones stay listed.") \
            .classes("pl-meta")
    table = ui.table(columns=cols, rows=rows, row_key="id", selection="multiple", pagination=50) \
        .props("flat dense").classes("w-full")
    for col in ("qc", "state"):
        table.add_slot(f"body-cell-{col}",
                       '<q-td :props="props" :title="props.row.issues"><span v-html="props.value"></span></q-td>')
    for col in ("arm3", "arm5", "rn"):
        table.add_slot(f"body-cell-{col}", '<q-td :props="props" class="mono">{{ props.value }}</q-td>')

    def act(new_state: str):
        ids = [r["id"] for r in table.selected]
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
    for p in live:
        counts[p["probe"].target.gene_symbol] = counts.get(p["probe"].target.gene_symbol, 0) + 1
    genes = list(dict.fromkeys(meta["genes"] + [v.split()[0] for v in meta["variants"]]))
    rows = []
    for g in genes:
        if g in meta["genes_failed"]:
            st, note = badge("Needs retry"), meta["genes_failed"][g]
        elif g in meta["genes_not_found"]:
            st, note = '<span class="pl-badge bad">not found</span>', "No transcript in the source"
        elif counts.get(g):
            st, note = '<span class="pl-badge ok">designed</span>', ""
        else:
            st, note = '<span class="pl-badge">no probes</span>', "Not run yet, or no site passed the rules"
        rows.append({"gene": g, "probes": counts.get(g, 0), "status": st, "note": note})
    if not rows:
        ui.label("No genes yet. Add them on the Design tab.").classes("pl-meta")
        return
    table = ui.table(columns=[{"name": n, "label": l, "field": n, "align": "left"} for n, l in
                              [("gene", "Gene"), ("probes", "Probes"), ("status", "Status"), ("note", "Note")]],
                     rows=rows, row_key="gene").props("flat dense").classes("w-full")
    table.add_slot("body-cell-status", '<q-td :props="props"><span v-html="props.value"></span></q-td>')
    if meta["genes_failed"]:
        def retry():
            if runner.start(slug):
                ui.notify("Re-running design; see the Design tab")
                _reload(slug, "design")
        primary("Retry failed genes", on_click=retry).style("margin-top: 10px")


# ── Barcodes ─────────────────────────────────────────────────

def _barcodes_tab(slug: str, meta: dict) -> None:
    variants, _ = parse_hgvs_batch("\n".join(meta["variants"]))
    expected = {
        "expression": meta["genes"],
        "mutation": [n for v in variants for n in [v.probe_name_mut] + ([v.probe_name_wt] if meta["generate_wt"] else [])],
    }
    boxes = {}
    with ui.row().classes("w-full items-start").style("gap: 24px"):
        for panel in meta["panels"]:
            with ui.column().style("flex: 1; min-width: 320px; gap: 0"):
                keys = expected[panel]
                missing = [k for k in keys if k not in meta["barcodes"]]
                label(f"{PANEL_NAME[panel]} · name,barcode")
                boxes[panel] = ui.textarea(
                    value="\n".join(f"{k},{meta['barcodes'][k]}" for k in keys if k in meta["barcodes"]),
                    placeholder="\n".join(f"{k},ACGT…" for k in keys[:3]) or "name,ACGTACGTACGTACGTACGT") \
                    .props("outlined dense").classes("w-full mono")
                ui.label(f"{len(keys) - len(missing)}/{len(keys)} assigned"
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
    ui.label("The SciLifeLab L-probe barcode tool is not connected yet; paste assigned barcodes here.") \
        .classes("pl-meta").style("margin-top: 6px")


# ── Exports ──────────────────────────────────────────────────

FORMATS = {"csv": ("CSV", ".csv"), "tsv": ("TSV", ".tsv"), "idt": ("IDT order", ".csv"), "fasta": ("FASTA", ".fa")}


def _exports_tab(slug: str, live: list[dict]) -> None:
    with ui.row().classes("items-center").style("gap: 12px"):
        fmt = ui.radio({k: v[0] for k, v in FORMATS.items()}, value="idt").props("dense inline")
        passing = ui.checkbox("QC passing only", value=True)
        export_btn = primary("Export")
    status = ui.label("").classes("pl-meta").style("white-space: pre-line")

    def run_export():
        lines, ordered = [], False
        for panel in sorted({p["panel"] for p in live}):
            group = [p["probe"] for p in live if p["panel"] == panel
                     and (p["probe"].passes_qc or not passing.value)]
            if not group:
                continue
            path = store.export_path(slug, panel, fmt.value, FORMATS[fmt.value][1])
            try:
                if fmt.value == "csv":
                    export_csv(group, path)
                elif fmt.value == "tsv":
                    export_tsv(group, path)
                elif fmt.value == "idt":
                    export_idt_order(group, path)
                    ordered = True
                else:
                    with open(path, "w", encoding="utf-8") as f:
                        for c in group:
                            rn = f" {c.rn_bases}" if c.rn_bases else ""
                            f.write(f">{c.target.gene_symbol}|{c.lbar_id}\n{c.full_sequence}{rn}\n")
                lines.append(f"{PANEL_NAME[panel]}: {len(group)} probes → {path.name}")
                store.log(slug, "exported", path.name)
            except ValueError as e:
                lines.append(f"{PANEL_NAME[panel]}: {e}")
        if ordered:  # freeze the revision that went to IDT
            m = store.load_meta(slug)
            m["ordered_revision"] = m["revision"]
            store.save_meta(slug, m)
        status.set_text("\n".join(lines) or "No probes to export.")
        files.refresh()
    export_btn.on_click(run_export)

    label("Files")

    @ui.refreshable
    def files():
        paths = store.exports(slug)
        if not paths:
            ui.label("Nothing exported yet.").classes("pl-meta")
        for p in paths:
            with ui.row().classes("items-center").style("gap: 8px"):
                ui.label(p.name).classes("mono")
                ui.button("Download", on_click=lambda _e, p=p: ui.download(p)).props("flat dense no-caps size=sm")
    files()


# ── History ──────────────────────────────────────────────────

def _history_tab(slug: str) -> None:
    rows = list(reversed(store.history(slug)))
    ui.table(columns=[{"name": n, "label": l, "field": n, "align": "left"} for n, l in
                      [("time", "Time"), ("action", "Action"), ("detail", "Detail")]],
             rows=[{**r, "time": r["time"].replace("T", " "), "key": i} for i, r in enumerate(rows)],
             row_key="key", pagination=50).props("flat dense").classes("w-full")
