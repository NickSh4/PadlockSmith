#!/usr/bin/env python3
"""Padlock Probe Designer v3 — convenience entry point.

Delegates to app.py which has the full launch logic including --headless mode.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from app import main  # noqa: E402

if __name__ == "__main__":
    main()
