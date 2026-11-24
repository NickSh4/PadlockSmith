#!/usr/bin/env python3
"""Padlock Probe Designer v3 — desktop application.

The UI is the NiceGUI/HTML web app under `ui_web/`. The backend modules
(core/, qc/, adapters/, data/, export/) are unchanged.

    python app.py                 Browser tab at http://127.0.0.1:8080
    python app.py --native        PyWebView desktop window (no browser)
    python app.py --light         Light theme (dark is the default)
    python app.py --headless      Verify all imports without opening a window
"""

from __future__ import annotations

import os
import sys

# Ensure the package root is on sys.path
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)


def main(native: bool = False, light: bool = False) -> None:
    """Launch the Padlock Probe Designer web UI."""
    from ui_web.main import run as run_web

    run_web(native=native, light=light)


def verify_imports() -> bool:
    """Import every backend + UI module to catch syntax/wiring errors."""
    errors: list[tuple[str, str]] = []
    modules = [
        # Backend
        "core.pipeline",
        "core.regions",
        "core.designer",
        "core.protocols",
        "core.scoring",
        "core.sequence",
        "core.tm",
        "core.restraints",
        "core.variants",
        "core.logger",
        "data.models",
        "data.project_io",
        "data.project_store",
        "export.csv_export",
        "export.idt_export",
        # UI
        "ui_web.palette",
        "ui_web.worker",
        "ui_web.layout",
        "ui_web.main",
        "ui_web.page_projects",
        "ui_web.page_new",
        "ui_web.page_project",
        "ui_web.page_presets",
        "ui_web.page_anchors",
        "ui_web.page_barcodes",
        "ui_web.page_qc",
    ]
    for mod in modules:
        try:
            __import__(mod)
            print(f"  OK  {mod}")
        except Exception as e:  # noqa: BLE001
            errors.append((mod, str(e)))
            print(f"  FAIL  {mod}: {e}")

    if errors:
        print(f"\n{len(errors)} import(s) failed!")
        return False
    print(f"\nAll {len(modules)} modules imported successfully.")
    return True


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if "--headless" in args:
        sys.exit(0 if verify_imports() else 1)
    main(native="--native" in args, light="--light" in args)
