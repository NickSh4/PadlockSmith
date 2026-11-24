"""Shared layout: sidebar (Workspace / Library) + page column, and small UI helpers."""

from __future__ import annotations

import datetime
from contextlib import contextmanager
from html import escape

from nicegui import ui

from data.models import APP_VERSION

LAB = "Nilsson lab"
NAV = [
    (
        "Workspace",
        [
            ("/", "folder_copy", "Projects"),
            ("/new", "biotech", "New design"),
            ("/barcodes", "qr_code_2", "Barcodes"),
            ("/qc", "verified", "Probe QC"),
        ],
    ),
    ("Library", [("/presets", "tune", "Presets"), ("/anchors", "anchor", "Anchors")]),
]


@contextmanager
def page_shell(active: str):
    """Sidebar navigation; yields inside the main column."""
    with ui.row().classes("w-full no-wrap").style("gap: 0; min-height: 100vh"):
        with ui.column().classes("pl-side"):
            ui.html(
                f'<div class="pl-brand"><div class="pl-logo">P</div><div>'
                f'<div class="pl-brand-name">Padlock</div><div class="pl-brand-lab">{LAB}</div></div></div>'
            )
            with ui.element("div").classes("pl-nav w-full"):
                for section, items in NAV:
                    ui.html(f'<div class="pl-nav-section">{section}</div>')
                    for href, icon, text in items:
                        cls = "active" if href == active else ""
                        ui.html(
                            f'<a href="{href}" class="{cls}">'
                            f'<i class="material-icons" aria-hidden="true">{icon}</i>{text}</a>'
                        )
            ui.element("div").style("flex: 1")
            ui.html(f'<div class="pl-version">v{APP_VERSION}</div>')
        with ui.column().classes("pl-main"):
            yield


def title(text: str, sub: str = "") -> None:
    ui.html(f'<h1 class="pl-h1">{escape(text)}</h1>')
    if sub:
        ui.html(f'<div class="pl-sub">{sub}</div>')


def label(text: str) -> None:
    ui.html(f'<div class="pl-label">{escape(text)}</div>')


def primary(text: str, on_click=None, icon: str | None = None):
    return (
        ui.button(text, on_click=on_click, icon=icon, color=None)
        .props("flat no-caps dense")
        .classes("pl-primary q-px-md")
    )


def secondary(text: str, on_click=None, icon: str | None = None):
    return (
        ui.button(text, on_click=on_click, icon=icon, color=None)
        .props("flat no-caps dense")
        .classes("pl-secondary q-px-md")
    )


BADGE = {
    "Draft": "",
    "Designed": "blue",
    "Barcoded": "purple",
    "Robot-ready": "green",
    "Needs retry": "amber",
    "Archived": "",
    "designed": "",
    "locked": "blue",
    "removed": "red",
}


def badge(text: str) -> str:
    return f'<span class="pl-badge {BADGE.get(text, "")}">{escape(text)}</span>'


def ago(iso: str) -> str:
    """'2 h ago', 'Yesterday', '3 days ago' — as in the Projects table."""
    secs = (datetime.datetime.now() - datetime.datetime.fromisoformat(iso)).total_seconds()
    if secs < 60:
        return "Just now"
    if secs < 3600:
        return f"{int(secs // 60)} min ago"
    if secs < 86400:
        return f"{int(secs // 3600)} h ago"
    days = int(secs // 86400)
    if days == 1:
        return "Yesterday"
    if days < 7:
        return f"{days} days ago"
    weeks = days // 7
    return f"{weeks} week{'s' if weeks > 1 else ''} ago" if days < 35 else iso[:10]
