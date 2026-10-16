"""NiceGUI app — routes and server start.

Launch via app.py:
    python app.py              browser tab at http://127.0.0.1:8080
    python app.py --native     PyWebView desktop window
    python app.py --dark       dark theme (light is the default)
"""
from __future__ import annotations
from nicegui import ui

from data import project_store as store

from .palette import build_global_css
from . import page_projects, page_new, page_project, page_library


def register_routes(theme_mode: str = "light") -> None:
    def head():
        ui.add_head_html(build_global_css())
        ui.add_head_html(f"<script>document.documentElement.setAttribute('data-theme', '{theme_mode}');</script>")

    @ui.page("/")
    def projects():
        head()
        page_projects.render()

    @ui.page("/new")
    def new():
        head()
        page_new.render()

    @ui.page("/project/{slug}")
    def project(slug: str, tab: str = "design"):
        head()
        if not (store.root() / slug / "project.json").is_file():  # slug comes from the URL
            ui.label("No such project.")
            return
        page_project.render(slug, tab)

    @ui.page("/library")
    def library():
        head()
        page_library.render()


def run(*, native: bool = False, dark: bool = False, port: int = 8080) -> None:
    """Start the NiceGUI server (or PyWebView desktop window)."""
    register_routes(theme_mode="dark" if dark else "light")
    ui.run(
        title="PadlockSmith",
        host="127.0.0.1",
        port=port,
        native=native,
        window_size=(1360, 860) if native else None,
        reload=False,
        show=not native,
        dark=dark,
        favicon="🧬",
    )
