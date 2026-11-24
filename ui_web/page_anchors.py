"""Anchors — the anchor (backbone) sequences probes can carry (read-only)."""

from __future__ import annotations

from nicegui import ui

from data.models import ANCHORS

from .layout import page_shell, title


def render():
    with page_shell("/anchors"):
        title(
            "Anchors",
            "Backbone sequences between the barcode and the 3′ arm. New panels use Anchor1.",
        )
        t = (
            ui.table(
                columns=[
                    {"name": c, "label": l, "field": c, "align": "left"}
                    for c, l in [
                        ("key", "Key"),
                        ("name", "Name"),
                        ("seq", "Sequence"),
                        ("len", "Length"),
                    ]
                ],
                rows=[
                    {"key": k, "name": a.name, "seq": a.sequence, "len": len(a.sequence)}
                    for k, a in ANCHORS.items()
                ],
                row_key="key",
                pagination=0,
            )
            .props("flat dense hide-bottom")
            .classes("w-full")
            .style("margin-top: 12px")
        )
        t.add_slot("body-cell-seq", '<q-td :props="props" class="mono">{{ props.value }}</q-td>')
