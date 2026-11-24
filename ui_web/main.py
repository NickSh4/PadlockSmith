"""NiceGUI app — routes and server start.

Launch via app.py:
    python app.py              browser tab at http://127.0.0.1:8080
    python app.py --native     PyWebView desktop window
    python app.py --light      light theme (dark is the default)
"""

from __future__ import annotations

from nicegui import ui

from data import project_store as store

from . import (
    page_anchors,
    page_barcodes,
    page_new,
    page_presets,
    page_project,
    page_projects,
    page_qc,
)
from .palette import build_global_css


def register_routes(theme_mode: str = "dark") -> None:
    def head():
        ui.add_head_html(build_global_css())
        ui.add_head_html(
            f"<script>document.documentElement.setAttribute('data-theme', '{theme_mode}');</script>"
        )

    @ui.page("/")
    def projects():
        head()
        page_projects.render()

    @ui.page("/new")
    def new():
        head()
        page_new.render()

    @ui.page("/project/{slug}")
    def project(slug: str, tab: str = ""):
        head()
        if not (store.root() / slug / "project.json").is_file():  # slug comes from the URL
            ui.label("No such project.")
            return
        page_project.render(slug, tab)

    def simple(module):
        # a closure, not a default argument: NiceGUI reads page-function parameters as query params
        def page():
            head()
            module.render()

        return page

    for path, module in [
        ("/presets", page_presets),
        ("/anchors", page_anchors),
        ("/barcodes", page_barcodes),
        ("/qc", page_qc),
    ]:
        ui.page(path)(simple(module))


def run(*, native: bool = False, light: bool = False, port: int = 8080) -> None:
    """Start the NiceGUI server (or PyWebView desktop window)."""
    register_routes(theme_mode="light" if light else "dark")
    ui.run(
        title="PadlockSmith",
        host="127.0.0.1",
        port=port,
        native=native,
        window_size=(1360, 860) if native else None,
        reload=False,
        show=not native,
        dark=not light,
        favicon="🧬",
    )
