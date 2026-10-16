"""Projects — the home page: every panel on disk, with its status and actions."""
from __future__ import annotations

from nicegui import ui

from data import project_store as store

from .layout import page_shell, title, primary, secondary, badge

PANEL_SHORT = {"expression": "Expr", "mutation": "Mut"}

COLUMNS = [
    {"name": "name", "label": "Panel", "field": "name", "sortable": True, "align": "left"},
    {"name": "protocol", "label": "Protocol", "field": "protocol", "align": "left"},
    {"name": "n_probes", "label": "Probes", "field": "n_probes", "sortable": True, "align": "right"},
    {"name": "status", "label": "Status", "field": "status", "sortable": True, "align": "left"},
    {"name": "updated", "label": "Last updated", "field": "updated", "sortable": True, "align": "left"},
    {"name": "actions", "label": "", "field": "slug", "align": "right"},
]

ACTIONS = [("open", "Open"), ("rename", "Rename"), ("duplicate", "Duplicate"),
           ("export", "Export"), ("delete", "Delete")]


def _rows() -> list[dict]:
    return [{
        "slug": p["slug"], "name": p["name"],
        "protocol": " · ".join(f"{PANEL_SHORT[k]} {v}" for k, v in p["panels"].items()),
        "n_probes": p["n_probes"], "status": badge(p["status"]),
        "updated": p["updated"].replace("T", " ")[:16],
    } for p in store.list_projects()]


def render():
    with page_shell("/"):
        with ui.row().classes("w-full items-center"):
            title("Projects", f"Stored in {store.root()}")
            ui.element("div").style("flex: 1")
            primary("New design", on_click=lambda: ui.navigate.to("/new"))

        rows = _rows()
        if not rows:
            ui.html('<div class="pl-box" style="margin-top:16px">No panels yet. '
                    'Start one with <b>New design</b>.</div>')
            return

        table = ui.table(columns=COLUMNS, rows=rows, row_key="slug") \
            .props("flat dense").classes("w-full").style("margin-top: 16px")
        table.add_slot("body-cell-status",
                       '<q-td :props="props"><span v-html="props.value"></span></q-td>')
        table.add_slot("body-cell-name", '''
            <q-td :props="props"><a :href="'/project/' + props.row.slug"
               style="color:var(--pl-text);font-weight:500;text-decoration:none">{{ props.value }}</a></q-td>''')
        items = "".join(
            f'<q-item clickable v-close-popup @click="$parent.$emit(\'act\', {{a: \'{a}\', slug: props.row.slug}})">'
            f'<q-item-section>{label}</q-item-section></q-item>' for a, label in ACTIONS)
        table.add_slot("body-cell-actions", f'''
            <q-td :props="props"><q-btn flat dense round icon="more_horiz" size="sm" aria-label="Actions">
              <q-menu><q-list dense style="min-width:140px">{items}</q-list></q-menu>
            </q-btn></q-td>''')

        def refresh():
            table.update_rows(_rows())

        def on_action(e):
            a, slug = e.args["a"], e.args["slug"]
            if a == "open":
                ui.navigate.to(f"/project/{slug}")
            elif a == "export":
                ui.navigate.to(f"/project/{slug}?tab=exports")
            elif a == "duplicate":
                store.duplicate(slug)
                refresh()
            elif a == "rename":
                _rename_dialog(slug, refresh)
            elif a == "delete":
                _delete_dialog(slug, refresh)

        table.on("act", on_action)


def _rename_dialog(slug: str, done) -> None:
    with ui.dialog() as dlg, ui.card().style("min-width: 340px"):
        ui.label("Rename panel")
        name = ui.input(value=store.load_meta(slug)["name"]).props("outlined dense autofocus").classes("w-full")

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
    with ui.dialog() as dlg, ui.card().style("min-width: 340px"):
        ui.label(f"Delete “{meta['name']}”?")
        ui.label("This removes the project folder, its probes, exports and history. It can't be undone.") \
            .style("color: var(--pl-text-2)")

        def go():
            store.delete(slug)
            dlg.close()
            done()
        with ui.row().classes("w-full justify-end"):
            secondary("Cancel", on_click=dlg.close)
            ui.button("Delete", on_click=go).props("flat no-caps dense").classes("q-px-md") \
                .style("background: var(--pl-bad); color: #fff; border-radius: 4px")
    dlg.open()
