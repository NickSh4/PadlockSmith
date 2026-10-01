"""Pipeline runner for the web UI.

Uses a plain `threading.Thread` and a shared `WebAppState.log_lines` list
that the Design page polls via `ui.timer`. This avoids dragging async
into the design pipeline, which remains a synchronous Python function.
"""
from __future__ import annotations
import threading
from typing import Callable, Any

from core.pipeline import run_pipeline, run_variant_pipeline

from .state import state


class WebPipelineRunner:
    """Run `run_pipeline` (or variant variant) off the request thread."""

    def __init__(self):
        self._thread: threading.Thread | None = None
        self._cancel_event = threading.Event()

    @property
    def is_running(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def cancel(self) -> None:
        self._cancel_event.set()

    def run(self, kwargs: dict, variant_mode: bool = False,
            on_done: Callable[[Any], None] | None = None,
            on_failed: Callable[[str], None] | None = None) -> None:
        """Start the pipeline thread. Returns immediately."""
        if self.is_running:
            return

        self._cancel_event = threading.Event()
        kwargs = dict(kwargs)
        kwargs["on_progress"] = self._append_log
        kwargs["cancel_event"] = self._cancel_event

        def target():
            state.is_running = True
            try:
                fn = run_variant_pipeline if variant_mode else run_pipeline
                result = fn(**kwargs)
                state.pipeline_result = result
                state.is_running = False
                if on_done:
                    on_done(result)
            except Exception as e:  # noqa: BLE001
                state.is_running = False
                self._append_log(f"FATAL: {e}")
                if on_failed:
                    on_failed(str(e))

        self._thread = threading.Thread(target=target, daemon=True)
        self._thread.start()

    @staticmethod
    def _append_log(msg: str) -> None:
        state.log_lines.append(msg)


runner = WebPipelineRunner()
