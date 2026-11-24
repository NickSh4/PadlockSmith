"""Barcodes — every assigned barcode across projects, with collisions flagged."""

from __future__ import annotations

from nicegui import ui

from data import project_store as store

from .layout import page_shell, title


def render():
    with page_shell("/barcodes"):
        rows, used = [], {}
        for p in store.list_projects():
            for name, seq in store.load_meta(p["slug"])["barcodes"].items():
                rows.append(
                    {
                        "key": f"{p['slug']}:{name}",
                        "seq": seq,
                        "name": name,
                        "project": p["name"],
                        "slug": p["slug"],
                    }
                )
                used.setdefault(seq, set()).add(p["name"])
        for r in rows:
            others = used[r["seq"]] - {r["project"]}
            r["note"] = (
                '<span class="pl-badge amber">Also in ' + ", ".join(sorted(others)) + "</span>"
                if others
                else ""
            )
        title(
            "Barcodes",
            f"{len(used)} distinct barcode(s) in {len({r['project'] for r in rows})} project(s). "
            "A barcode shared between panels is only a problem if they are imaged together.",
        )
        if not rows:
            ui.html(
                '<div class="pl-box" style="margin-top:12px">No barcodes assigned yet. '
                "Add them on a project's Barcodes tab.</div>"
            )
            return
        t = (
            ui.table(
                columns=[
                    {"name": c, "label": l, "field": c, "align": "left", "sortable": True}
                    for c, l in [
                        ("seq", "Barcode"),
                        ("name", "Gene / probe"),
                        ("project", "Project"),
                        ("note", ""),
                    ]
                ],
                rows=sorted(rows, key=lambda r: (r["seq"], r["project"])),
                row_key="key",
                pagination=0,
            )
            .props("flat dense hide-bottom")
            .classes("w-full")
            .style("margin-top: 12px")
        )
        t.add_slot("body-cell-seq", '<q-td :props="props" class="mono">{{ props.value }}</q-td>')
        t.add_slot(
            "body-cell-project",
            """<q-td :props="props">
            <a :href="'/project/' + props.row.slug + '?tab=barcodes'" style="text-decoration:none">{{ props.value }}</a></q-td>""",
        )
        t.add_slot(
            "body-cell-note", '<q-td :props="props"><span v-html="props.value"></span></q-td>'
        )
