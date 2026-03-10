"""Apple Glass UI theme for customtkinter — frosted glass aesthetic.

Uses customtkinter's built-in appearance modes with an Apple-inspired
colour system. Tkinter does NOT support alpha hex (#RRGGBBAA), so all
colours are pre-blended solid 6-digit hex to simulate translucency.
"""
from __future__ import annotations
import customtkinter as ctk

# ── Apple Glass colour tokens (all solid 6-digit hex) ───────

GLASS_DARK = {
    # Backgrounds — deep with subtle blue tint
    "bg":             "#0d0d12",
    "bg_secondary":   "#1a1a24",
    "glass":          "#1c1c28",         # frosted glass panel
    "glass_border":   "#2a2a3a",         # thin border on glass panels
    "glass_highlight":"#1a1a1f",         # subtle top-edge glow (pre-blended)

    # Surfaces
    "surface":        "#222232",
    "surface_hover":  "#2a2a3e",
    "elevated":       "#2c2c40",

    # Text
    "text":           "#f5f5f7",         # Apple primary text
    "text_secondary": "#a1a1a6",         # Apple secondary text
    "text_tertiary":  "#6e6e73",         # Apple tertiary text

    # Accents — Apple Blue
    "accent":         "#0a84ff",
    "accent_hover":   "#409cff",
    "accent_pressed": "#0071e3",

    # Semantic
    "green":          "#30d158",
    "red":            "#ff453a",
    "yellow":         "#ffd60a",
    "orange":         "#ff9f0a",
    "purple":         "#bf5af2",
    "teal":           "#64d2ff",

    # Input
    "input_bg":       "#1c1c28",
    "input_border":   "#3a3a4a",
    "input_focus":    "#0a84ff",

    # Sidebar
    "sidebar_bg":     "#111118",
    "sidebar_active": "#131a2a",         # pre-blended: accent over sidebar_bg at ~13%
    "sidebar_text":   "#e5e5ea",
    "sidebar_muted":  "#8e8e93",

    # Table
    "row_alt":        "#161620",         # pre-blended dark alt row
    "row_hover":      "#121a28",         # pre-blended hover tint
    "row_selected":   "#152040",         # pre-blended selection

    # Scrollbar
    "scrollbar":      "#3a3a4a",
    "scrollbar_hover":"#5a5a6a",

    # Badge tints (pre-blended: color over glass bg)
    "badge_green":    "#1e3028",
    "badge_red":      "#2e1c20",
    "badge_yellow":   "#2e2a18",
    "badge_muted":    "#222228",
}

GLASS_LIGHT = {
    "bg":             "#f5f5f7",
    "bg_secondary":   "#ececf0",
    "glass":          "#e8e8ec",         # pre-blended: white at ~80% over light bg
    "glass_border":   "#d2d2d7",
    "glass_highlight":"#f0f0f4",

    "surface":        "#ffffff",
    "surface_hover":  "#f0f0f5",
    "elevated":       "#ffffff",

    "text":           "#1d1d1f",
    "text_secondary": "#6e6e73",
    "text_tertiary":  "#aeaeb2",

    "accent":         "#007aff",
    "accent_hover":   "#0071e3",
    "accent_pressed": "#006edb",

    "green":          "#34c759",
    "red":            "#ff3b30",
    "yellow":         "#ffcc00",
    "orange":         "#ff9500",
    "purple":         "#af52de",
    "teal":           "#5ac8fa",

    "input_bg":       "#ffffff",
    "input_border":   "#d2d2d7",
    "input_focus":    "#007aff",

    "sidebar_bg":     "#ececf0",
    "sidebar_active": "#dde4f2",         # pre-blended accent over sidebar at ~10%
    "sidebar_text":   "#1d1d1f",
    "sidebar_muted":  "#8e8e93",

    "row_alt":        "#f0f0f4",
    "row_hover":      "#e4eaf6",
    "row_selected":   "#d6e2f8",

    "scrollbar":      "#c7c7cc",
    "scrollbar_hover":"#aeaeb2",

    "badge_green":    "#e0f5e6",
    "badge_red":      "#fde0de",
    "badge_yellow":   "#fdf5d6",
    "badge_muted":    "#e8e8ec",
}

_current = GLASS_DARK
_mode = "dark"

# ── Apple typography ────────────────────────────────────────

# Prefer SF Pro on macOS, fallback to Segoe UI (Windows) / Inter (Linux)
FONT_FAMILY = "SF Pro Display"
FONT_FAMILY_MONO = "SF Mono"
def _font(size: int = 13, weight: str = "normal") -> tuple:
    return (FONT_FAMILY, size, weight)

FONTS = {
    "title":      _font(22, "bold"),
    "heading":    _font(17, "bold"),
    "subheading": _font(14, "bold"),
    "body":       _font(13),
    "caption":    _font(11),
    "mono":       (FONT_FAMILY_MONO, 12),
    "mono_small": (FONT_FAMILY_MONO, 10),
}


# ── Public API ──────────────────────────────────────────────

def get_palette() -> dict:
    return _current

def get_mode() -> str:
    return _mode

def set_palette(name: str):
    global _current, _mode
    _mode = name
    _current = GLASS_DARK if name == "dark" else GLASS_LIGHT
    ctk.set_appearance_mode("dark" if name == "dark" else "light")

def apply_theme(root=None):
    """Apply global customtkinter settings."""
    ctk.set_appearance_mode("dark" if _mode == "dark" else "light")
    ctk.set_default_color_theme("blue")
    if root:
        p = _current
        root.configure(fg_color=p["bg"])


