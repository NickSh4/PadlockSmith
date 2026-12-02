"""Projects — the home page: every panel on disk, filterable, with its status and row menu."""

from __future__ import annotations

from nicegui import ui

from data import project_store as store

from .layout import ago, badge, page_shell, primary, secondary, title
from .worker import runner

STATUSES = ["Draft", "Designed", "Barcoded", "Needs retry", "Archived"]

COLUMNS = [
    {
        "name": "name",
        "label": "Panel",
        "field": "name",
        "sortable": True,
        "align": "left",
        "style": "min-width: 220px; white-space: normal",
    },
    {
        "name": "protocol",
        "label": "Protocol",
        "field": "protocol",
        "sortable": True,
        "align": "left",
    },
    {
        "name": "n_probes",
        "label": "Probes",
        "field": "n_probes",
        "sortable": True,
        "align": "right",
    },
    {"name": "status", "label": "Status", "field": "status", "sortable": True, "align": "left"},
    {"name": "updated", "label": "Updated", "field": "updated", "sortable": True, "align": "left"},
    {"name": "actions", "label": "", "field": "slug", "align": "right"},
]


def _item(action: str, text: str) -> str:
    return (
        f"<q-item clickable v-close-popup @click=\"$parent.$emit('act', "
        f"{{a: '{action}', slug: props.row.slug}})\"><q-item-section>{text}</q-item-section></q-item>"
    )


MENU = (
    _item("open", "Open")
    + _item("rename", "Rename")
    + _item("duplicate", "Duplicate")
    + _item("rerun", "Re-run design")
    + _item("barcodes", "Assign barcodes")
    + "<q-item clickable><q-item-section>Export</q-item-section>"
    '<q-item-section side><q-icon name="chevron_right" size="16px"/></q-item-section>'
    '<q-menu anchor="top end" self="top start"><q-list dense style="min-width:120px">'
    + _item("export:csv", "CSV")
    + _item("export:idt", "IDT order")
    + _item("export:fasta", "FASTA")
    + "</q-list></q-menu></q-item>"
    + "<q-separator/>"
    + _item("archive", "{{ props.row.archived ? 'Unarchive' : 'Archive' }}")
    + _item("delete", '<span style="color:var(--pl-red)">Delete</span>')
)


def _summary(p: dict) -> str:
    """'48 genes · Mus musculus', '9 variants · Homo sapiens', '31 genes · 2 failed retrieval'."""
    parts = []
    if p["genes"]:
        parts.append(f"{len(p['genes'])} gene{'s' if len(p['genes']) != 1 else ''}")
    if p["variants"]:
        parts.append(f"{len(p['variants'])} variant{'s' if len(p['variants']) != 1 else ''}")
    if p.get("genotyping_genes"):
        parts.append(
            f"{len(p['genotyping_genes'])} genotyping gene{'s' if len(p['genotyping_genes']) != 1 else ''}"
        )
    if not parts:
        parts.append("No inputs yet")
    species = f"{p['species']} vs {p['species_b']}" if p.get("species_b") else p["species"]
    parts.append(f"{len(p['genes_failed'])} failed retrieval" if p["genes_failed"] else species)
    return " · ".join(parts)


def render():
    with page_shell("/"):
        projects = store.list_projects()
        with ui.row().classes("w-full items-center no-wrap"):
            with ui.column().style("gap: 0"):
                title("Projects")
                counts = ui.label("").classes("pl-sub")
            ui.element("div").style("flex: 1")
            primary("New panel", icon="add", on_click=lambda: ui.navigate.to("/new"))

        with ui.row().classes("w-full items-center").style("gap: 6px; margin: 12px 0 6px"):
            proto = (
                ui.select(["All protocols", "KOD", "T4RNL2", "SCRINSHOT"], value="All protocols")
                .props("outlined dense options-dense")
                .classes("pl-filter")
                .style("width: 140px")
            )
            species = (
                ui.select(
                    ["All species"] + sorted({p["species"] for p in projects}), value="All species"
                )
                .props("outlined dense options-dense")
                .classes("pl-filter")
                .style("width: 150px")
            )
            status = (
                ui.select(["Any status"] + STATUSES, value="Any status")
                .props("outlined dense options-dense")
                .classes("pl-filter")
                .style("width: 130px")
            )
            search = (
                ui.input(placeholder="Search panels or genes")
                .props("outlined dense clearable")
                .classes("pl-filter")
                .style("flex: 1; min-width: 200px")
            )

        def rows() -> list[dict]:
            q = (search.value or "").strip().lower()
            out = []
            for p in store.list_projects():
                if proto.value != "All protocols" and proto.value not in p["panels"].values():
                    continue
                if species.value != "All species" and p["species"] != species.value:
                    continue
                if status.value == "Any status" and p.get("archived"):
                    continue  # archived panels show only when asked for
                if status.value not in ("Any status", p["status"]):
                    continue
                if (
                    q
                    and q not in p["name"].lower()
                    and not any(
                        q in g.lower()
                        for g in p["genes"] + p["variants"] + p.get("genotyping_genes", [])
                    )
                ):
                    continue
                out.append(
                    {
                        "slug": p["slug"],
                        "name": p["name"],
                        "summary": _summary(p),
                        "protocol": " + ".join(dict.fromkeys(p["panels"].values())),
                        "n_probes": p["n_probes"],
                        "status": badge(p["status"]),
                        "updated": ago(p["updated"]),
                        "archived": bool(p.get("archived")),
                    }
                )
            return out

        table = (
            ui.table(columns=COLUMNS, rows=rows(), row_key="slug", pagination=0)
            .props("flat dense hide-bottom")
            .classes("w-full")
        )
        table.add_slot(
            "body-cell-name",
            """
            <q-td :props="props">
              <a class="pl-panel-name" :href="'/project/' + props.row.slug">{{ props.row.name }}</a>
              <div class="pl-meta">{{ props.row.summary }}</div>
            </q-td>""",
        )
        table.add_slot(
            "body-cell-n_probes", '<q-td :props="props" class="mono">{{ props.value }}</q-td>'
        )
        table.add_slot(
            "body-cell-status", '<q-td :props="props"><span v-html="props.value"></span></q-td>'
        )
        table.add_slot(
            "body-cell-updated", '<q-td :props="props" class="t-2">{{ props.value }}</q-td>'
        )
        table.add_slot(
            "body-cell-actions",
            f"""
            <q-td :props="props"><q-btn flat dense icon="more_horiz" size="sm" class="pl-icon" aria-label="Row actions">
              <q-menu auto-close><q-list dense style="min-width:170px">{MENU}</q-list></q-menu>
            </q-btn></q-td>""",
        )
        empty = ui.html("")

        def refresh(_e=None):
            everything = store.list_projects()
            live = [p for p in everything if not p.get("archived")]
            counts.set_text(
                f"{len(live)} panel{'s' if len(live) != 1 else ''} · "
                f"{sum(p['n_probes'] for p in live)} probes"
            )
            r = rows()
            table.update_rows(r)
            empty.set_content(
                '<div class="pl-box" style="margin-top:12px">'
                + (
                    "No panels yet. Start one with <b>New panel</b>."
                    if not everything
                    else "No panels match the filters."
                )
                + "</div>"
            )
            empty.set_visibility(not r)

        refresh()
        for control in (proto, species, status, search):
            control.on_value_change(refresh)

        def on_action(e):
            a, slug = e.args["a"], e.args["slug"]
            if a == "open":
                ui.navigate.to(f"/project/{slug}")
            elif a == "barcodes":
                ui.navigate.to(f"/project/{slug}?tab=barcodes")
            elif a == "rerun":
                if runner.start(slug):
                    ui.navigate.to(f"/project/{slug}?tab=settings")
                else:
                    ui.notify("Another design is running", type="warning")
            elif a.startswith("export:"):
                ui.notify(
                    "\n".join(store.export_project(slug, a.split(":")[1])),
                    multi_line=True,
                    close_button=True,
                )
                refresh()
            elif a == "duplicate":
                store.duplicate(slug)
                refresh()
            elif a == "archive":
                store.set_archived(slug, not store.load_meta(slug).get("archived"))
                refresh()
            elif a == "rename":
                _rename_dialog(slug, refresh)
            elif a == "delete":
                _delete_dialog(slug, refresh)

        table.on("act", on_action)


def _rename_dialog(slug: str, done) -> None:
    with ui.dialog() as dlg, ui.card().style("min-width: 340px"):
        ui.label("Rename panel").style("font-weight: 500")
        name = (
            ui.input(value=store.load_meta(slug)["name"])
            .props("outlined dense autofocus")
            .classes("w-full")
        )

        def save():
            if not (name.value or "").strip():
                ui.notify("Enter a name", type="warning")
                return
            store.rename(slug, name.value.strip())
            dlg.close()
            done()

        with ui.row().classes("w-full justify-end"):
            secondary("Cancel", on_click=dlg.close)
            primary("Rename", on_click=save)
    dlg.open()


def _delete_dialog(slug: str, done) -> None:
    meta = store.load_meta(slug)
    with ui.dialog() as dlg, ui.card().style("min-width: 360px"):
        ui.label(f"Delete “{meta['name']}”?").style("font-weight: 500")
        ui.label(
            "This removes the project folder with its probes, exports and history. "
            "It can't be undone. Archive keeps it instead."
        ).classes("pl-sub")

        def go():
            store.delete(slug)
            dlg.close()
            done()

        with ui.row().classes("w-full justify-end"):
            secondary("Cancel", on_click=dlg.close)
            ui.button("Delete", on_click=go).props("flat no-caps dense").classes("q-px-md").style(
                "background: var(--pl-red); color: #fff; border-radius: 6px"
            )
    dlg.open()
