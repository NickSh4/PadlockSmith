"""Main file for the render smoke test (run by nicegui.testing, never by pytest itself)."""

from nicegui import ui

from ui_web.main import register_routes

register_routes()
ui.run(storage_secret="test", reload=False)
