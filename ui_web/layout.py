"""Shared layout: sidebar + page wrapper.

Each page calls `with page_shell('panel'):` at the top — this renders the
sidebar with the right step highlighted and gives the page a consistent
container.
"""
from __future__ import annotations
from contextlib import contextmanager
from nicegui import ui


STEPS: list[tuple[str, str]] = [
    ("setup",    "Setup"),
    ("panel",    "Panel"),
    ("variants", "Variants"),
    ("params",   "Parameters"),
    ("design",   "Design"),
    ("results",  "Results"),
    ("export",   "Export"),
]


@contextmanager
def page_shell(active: str):
    """Render the sidebar + main content area; yields inside the content div."""
    with ui.row().classes("w-full no-wrap").style("gap: 0; min-height: 100vh"):
        # ── Sidebar ──
        with ui.column().classes("padlock-sidebar"):
            ui.html('<div class="padlock-brand">Padlock</div>')
            ui.html('<div class="padlock-tagline">Probe Designer</div>')
            with ui.column().classes("padlock-nav"):
                for i, (key, label) in enumerate(STEPS):
                    cls = "active" if key == active else ""
                    ui.html(
                        f'<a href="/{key}" class="{cls}">'
                        f'  {i + 1}.  {label}'
                        f'</a>'
                    )
            ui.element("div").style("flex: 1")
            ui.html(
                '<div style="font-size:11px;color:var(--padlock-text-tertiary);'
                'padding:8px 12px">v3 · Web</div>'
            )

        # ── Main ──
        with ui.column().classes("padlock-page").style("flex: 1; min-width: 0"):
            yield


def page_title(title: str, subtitle: str | None = None) -> None:
    ui.html(f'<h1 class="padlock-title">{title}</h1>')
    if subtitle:
        ui.html(f'<p class="padlock-subtitle">{subtitle}</p>')


def section_label(text: str) -> None:
    ui.html(f'<div class="padlock-section-label">{text}</div>')


def primary_button(text: str, on_click=None):
    """Accent button — Quasar's `q-btn` with Padlock CSS class."""
    btn = ui.button(text, on_click=on_click).props("flat no-caps")
    btn.classes("padlock-btn-primary")
    return btn


def secondary_button(text: str, on_click=None):
    btn = ui.button(text, on_click=on_click).props("flat no-caps")
    btn.classes("padlock-btn")
    return btn


def badge(text: str, role: str = "muted") -> str:
    """Return badge HTML (useful inside table renderers / ui.html)."""
    return f'<span class="padlock-badge {role}">{text}</span>'
