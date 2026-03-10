#!/usr/bin/env python3
"""Padlock Probe Designer v3 — Apple Glass UI desktop application.

Usage:
    python app.py              Launch the GUI
    python app.py --headless   Verify imports without opening a window
"""
from __future__ import annotations
import sys
import os

# Ensure the package root is on sys.path
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)


def main():
    """Launch the Padlock Probe Designer GUI."""
    import customtkinter as ctk
    from ui_tk.theme import set_palette, apply_theme

    # Pre-configure appearance before creating window
    ctk.set_appearance_mode("dark")
    ctk.set_default_color_theme("blue")

    from ui_tk.app_window import AppWindow
    app = AppWindow()
    app.mainloop()


def verify_imports():
    """Verify all modules can be imported (headless check)."""
    errors = []
    modules = [
        "ui_tk.theme",
        "ui_tk.widgets",
        "ui_tk.app_window",
        "ui_tk.step_setup",
        "ui_tk.step_genes",
        "ui_tk.step_variants",
        "ui_tk.step_params",
        "ui_tk.step_design",
        "ui_tk.step_results",
        "ui_tk.step_export",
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
        "export.csv_export",
        "export.idt_export",
    ]
    for mod in modules:
        try:
            __import__(mod)
            print(f"  OK  {mod}")
        except Exception as e:
            errors.append((mod, str(e)))
            print(f"  FAIL  {mod}: {e}")

    if errors:
        print(f"\n{len(errors)} import(s) failed!")
        return False
    print(f"\nAll {len(modules)} modules imported successfully.")
    return True


if __name__ == "__main__":
    if "--headless" in sys.argv:
        ok = verify_imports()
        sys.exit(0 if ok else 1)
    else:
        main()
