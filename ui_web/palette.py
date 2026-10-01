"""Padlock palette — CSS custom properties + Python dict.

The UI consumes the palette as CSS variables on
`:root[data-theme='dark']` / `[data-theme='light']`, which Quasar/Vue
components read for theming.
"""
from __future__ import annotations

PADLOCK_DARK = {
    "bg":             "#0F1419",
    "bg_secondary":   "#13191F",
    "surface":        "#161B22",
    "elevated":       "#1F2632",
    "input":          "#0B0F14",
    "border":         "#2A3340",
    "border_strong":  "#3A4555",
    "border_focus":   "#4C8BF5",
    "text":           "#E6EDF3",
    "text_secondary": "#9BA8B8",
    "text_tertiary":  "#5E6B7A",
    "accent":         "#4C8BF5",
    "accent_hover":   "#6BA0FF",
    "accent_pressed": "#3A78E0",
    "accent_muted":   "#1F3454",
    "pass":           "#3DD68C",
    "warn":           "#F5B847",
    "fail":           "#FF6B6B",
    "variant":        "#B58AFF",
    "control":        "#34D4D4",
    "sidebar":        "#0B0F14",
    "sidebar_active": "#1F3454",
    "row_alt":        "#13191F",
    "row_hover":      "#1F2632",
    "row_selected":   "#1F3454",
    "badge_pass":     "#16352A",
    "badge_warn":     "#3A2E18",
    "badge_fail":     "#3A1F22",
    "badge_variant":  "#2E2240",
    "badge_control":  "#163838",
    "badge_muted":    "#1F2632",
}

PADLOCK_LIGHT = {
    "bg":             "#F7F9FC",
    "bg_secondary":   "#EFF3F8",
    "surface":        "#FFFFFF",
    "elevated":       "#EFF3F8",
    "input":          "#FFFFFF",
    "border":         "#D8DEE6",
    "border_strong":  "#B8C2CE",
    "border_focus":   "#1E5BC6",
    "text":           "#0F1419",
    "text_secondary": "#445566",
    "text_tertiary":  "#7A8694",
    "accent":         "#1E5BC6",
    "accent_hover":   "#0E47B0",
    "accent_pressed": "#0A3E9C",
    "accent_muted":   "#D6E2F8",
    "pass":           "#1F9E5A",
    "warn":           "#B47A14",
    "fail":           "#C03B3B",
    "variant":        "#7345C8",
    "control":        "#067A7A",
    "sidebar":        "#EFF3F8",
    "sidebar_active": "#D6E2F8",
    "row_alt":        "#F7F9FC",
    "row_hover":      "#EFF3F8",
    "row_selected":   "#D6E2F8",
    "badge_pass":     "#DDF2E6",
    "badge_warn":     "#F5E5C2",
    "badge_fail":     "#F7DDDD",
    "badge_variant":  "#E7DCF6",
    "badge_control":  "#D6EEEE",
    "badge_muted":    "#EFF3F8",
}


def css_vars(p: dict) -> str:
    """Render a dict of palette tokens as CSS custom properties."""
    lines = [f"  --padlock-{k}: {v};" for k, v in p.items()]
    return "\n".join(lines)


def build_global_css() -> str:
    """Full <style> block: tokens + base typography + Padlock components.

    Injected via `ui.add_head_html()` at app startup.
    """
    dark_vars = css_vars(PADLOCK_DARK)
    light_vars = css_vars(PADLOCK_LIGHT)
    return f"""
<style>
:root, :root[data-theme='dark'] {{
{dark_vars}
}}
:root[data-theme='light'] {{
{light_vars}
}}

html, body, #q-app {{
  background-color: var(--padlock-bg) !important;
  color: var(--padlock-text);
  font-family: Inter, "SF Pro Display", "Segoe UI", system-ui, sans-serif;
  font-size: 13px;
}}

.padlock-page {{
  background-color: var(--padlock-bg);
  color: var(--padlock-text);
  padding: 24px 28px;
  max-width: 1080px;
  margin: 0 auto;
}}
.padlock-title {{
  font-size: 22px;
  font-weight: 500;
  color: var(--padlock-text);
  margin: 0 0 4px;
}}
.padlock-subtitle {{
  font-size: 13px;
  color: var(--padlock-text-secondary);
  margin: 0 0 20px;
}}
.padlock-section-label {{
  font-size: 11px;
  letter-spacing: 0.08em;
  color: var(--padlock-text-tertiary);
  text-transform: uppercase;
  margin: 16px 0 8px;
}}
.padlock-card {{
  background: var(--padlock-surface);
  border: 1px solid var(--padlock-border);
  border-radius: 12px;
  padding: 16px 20px;
}}
.padlock-card.protocol {{
  cursor: pointer;
  transition: border-color 120ms;
}}
.padlock-card.protocol[data-selected='true'] {{
  border-color: var(--padlock-accent);
}}
.padlock-card.protocol:hover {{
  border-color: var(--padlock-border-strong);
}}

/* Sidebar */
.padlock-sidebar {{
  background-color: var(--padlock-sidebar);
  border-right: 1px solid var(--padlock-border);
  width: 220px;
  min-height: 100vh;
  padding: 24px 12px;
  display: flex;
  flex-direction: column;
}}
.padlock-brand {{
  font-size: 18px;
  font-weight: 500;
  color: var(--padlock-text);
  padding: 0 12px 4px;
}}
.padlock-tagline {{
  font-size: 11px;
  color: var(--padlock-text-tertiary);
  padding: 0 12px 16px;
}}
.padlock-nav {{
  display: flex;
  flex-direction: column;
  gap: 2px;
}}
.padlock-nav a {{
  display: block;
  padding: 10px 12px;
  border-radius: 8px;
  color: var(--padlock-text-secondary);
  text-decoration: none;
  font-size: 13px;
}}
.padlock-nav a:hover {{
  background: var(--padlock-row-hover);
  color: var(--padlock-text);
}}
.padlock-nav a.active {{
  background: var(--padlock-sidebar-active);
  color: var(--padlock-text);
}}

/* Buttons */
.padlock-btn-primary {{
  background: var(--padlock-accent);
  color: #FFFFFF;
  border: 1px solid var(--padlock-accent);
  border-radius: 8px;
  padding: 8px 16px;
  font-size: 13px;
  font-weight: 500;
  cursor: pointer;
}}
.padlock-btn-primary:hover {{
  background: var(--padlock-accent-hover);
  border-color: var(--padlock-accent-hover);
}}
.padlock-btn {{
  background: var(--padlock-surface);
  color: var(--padlock-text);
  border: 1px solid var(--padlock-border);
  border-radius: 8px;
  padding: 8px 16px;
  font-size: 13px;
  cursor: pointer;
}}
.padlock-btn:hover {{
  background: var(--padlock-row-hover);
  border-color: var(--padlock-border-strong);
}}

/* Badges */
.padlock-badge {{
  display: inline-block;
  padding: 2px 8px;
  border-radius: 10px;
  font-size: 11px;
  font-weight: 500;
}}
.padlock-badge.pass    {{ background: var(--padlock-badge-pass);    color: var(--padlock-pass); }}
.padlock-badge.warn    {{ background: var(--padlock-badge-warn);    color: var(--padlock-warn); }}
.padlock-badge.fail    {{ background: var(--padlock-badge-fail);    color: var(--padlock-fail); }}
.padlock-badge.variant {{ background: var(--padlock-badge-variant); color: var(--padlock-variant); }}
.padlock-badge.control {{ background: var(--padlock-badge-control); color: var(--padlock-control); }}
.padlock-badge.muted   {{ background: var(--padlock-badge-muted);   color: var(--padlock-text-secondary); }}

/* Log panel (mono) */
.padlock-log {{
  font-family: "JetBrains Mono", "SF Mono", Menlo, Consolas, monospace;
  font-size: 12px;
  background: var(--padlock-bg-secondary);
  color: var(--padlock-text-secondary);
  border: 1px solid var(--padlock-border);
  border-radius: 8px;
  padding: 12px;
  white-space: pre-wrap;
  min-height: 200px;
  max-height: 400px;
  overflow-y: auto;
}}

/* Quasar input/button overrides — match palette */
.q-field--outlined .q-field__control {{
  background: var(--padlock-input) !important;
  border-radius: 8px !important;
}}
.q-field--outlined .q-field__control:before {{
  border-color: var(--padlock-border) !important;
}}
.q-field--focused .q-field__control:before {{
  border-color: var(--padlock-border-focus) !important;
}}
.q-field__native, .q-field__input, .q-field__label {{
  color: var(--padlock-text) !important;
}}
.q-table {{
  background: var(--padlock-surface) !important;
  color: var(--padlock-text) !important;
  border-radius: 8px;
  border: 1px solid var(--padlock-border);
}}
.q-table thead th {{
  background: var(--padlock-bg-secondary) !important;
  color: var(--padlock-text-secondary) !important;
  font-size: 11px !important;
  font-weight: 500 !important;
}}
.q-table tbody tr:hover {{
  background: var(--padlock-row-hover) !important;
}}
.q-table tbody tr.selected {{
  background: var(--padlock-row-selected) !important;
}}
</style>
"""
