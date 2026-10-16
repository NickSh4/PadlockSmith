"""Shared layout: navigation sidebar + page column."""
from __future__ import annotations
from contextlib import contextmanager
from html import escape

from nicegui import ui

NAV = [("/", "Projects"), ("/new", "New design"), ("/library", "Library")]


@contextmanager
def page_shell(active: str):
    """Sidebar navigation; yields inside the main column."""
    with ui.row().classes("w-full no-wrap").style("gap: 0; min-height: 100vh"):
        with ui.column().classes("pl-side"):
            ui.html('<div class="pl-brand">Padlock<span>Smith</span></div>')
            with ui.element("div").classes("pl-nav w-full"):
                for href, text in NAV:
                    cls = "active" if href == active else ""
                    ui.html(f'<a href="{href}" class="{cls}">{text}</a>')
        with ui.column().classes("pl-main"):
            yield


def title(text: str, meta: str = "") -> None:
    ui.html(f'<h1 class="pl-h1">{escape(text)}</h1>')
    if meta:
        ui.html(f'<div class="pl-meta">{meta}</div>')


def label(text: str) -> None:
    ui.html(f'<div class="pl-label">{escape(text)}</div>')


def primary(text: str, on_click=None):
    return ui.button(text, on_click=on_click).props("flat no-caps dense").classes("pl-primary q-px-md")


def secondary(text: str, on_click=None):
    return ui.button(text, on_click=on_click).props("flat no-caps dense").classes("pl-secondary q-px-md")


STATUS_ROLE = {"Draft": "", "Designed": "accent", "Barcoded": "ok", "Needs retry": "warn",
               "designed": "", "locked": "accent", "removed": "bad", "pass": "ok", "fail": "bad"}


def badge(text: str) -> str:
    return f'<span class="pl-badge {STATUS_ROLE.get(text, "")}">{escape(text)}</span>'
