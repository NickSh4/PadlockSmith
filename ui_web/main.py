"""NiceGUI app — wires all six wizard pages and starts the server.

Launch via app.py:
    python app.py              browser tab at http://127.0.0.1:8080
    python app.py --native     PyWebView desktop window
    python app.py --light      light Padlock theme
"""
from __future__ import annotations
from nicegui import ui

from .palette import build_global_css
from . import (
    page_setup, page_panel, page_variants, page_params,
    page_design, page_results, page_export,
)


def _inject_theme(mode: str = "dark") -> None:
    """Set [data-theme] on <html> + inject Padlock CSS."""
    ui.add_head_html(build_global_css())
    ui.add_head_html(f'''
<script>
  document.documentElement.setAttribute('data-theme', '{mode}');
</script>
''')


def register_routes(theme_mode: str = "dark") -> None:
    """Register all six wizard pages with NiceGUI."""

    @ui.page("/")
    def index():
        _inject_theme(theme_mode)
        ui.navigate.to("/setup")

    @ui.page("/setup")
    def setup():
        _inject_theme(theme_mode)
        page_setup.render()

    @ui.page("/panel")
    def panel():
        _inject_theme(theme_mode)
        page_panel.render()

    @ui.page("/variants")
    def variants():
        _inject_theme(theme_mode)
        page_variants.render()

    @ui.page("/params")
    def params():
        _inject_theme(theme_mode)
        page_params.render()

    @ui.page("/design")
    def design():
        _inject_theme(theme_mode)
        page_design.render()

    @ui.page("/results")
    def results():
        _inject_theme(theme_mode)
        page_results.render()

    @ui.page("/export")
    def export():
        _inject_theme(theme_mode)
        page_export.render()


def run(*, native: bool = False, light: bool = False, port: int = 8080) -> None:
    """Start the NiceGUI server (or PyWebView desktop window)."""
    register_routes(theme_mode="light" if light else "dark")
    ui.run(
        title="Padlock Probe Designer",
        host="127.0.0.1",
        port=port,
        native=native,
        window_size=(1280, 820) if native else None,
        reload=False,
        show=not native,        # auto-open browser unless we're showing native
        dark=not light,         # NiceGUI's own dark toggle (Quasar-side)
        favicon="🧬",
    )
