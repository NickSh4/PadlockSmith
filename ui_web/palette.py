"""Visual language: light by default, one teal accent, IBM Plex, hairline rows, no glass or glow.

Colours are CSS custom properties; [data-theme='dark'] swaps them. Status colours are used on
badges only.
"""
from __future__ import annotations

FONTS = ('<link rel="stylesheet" href="https://fonts.googleapis.com/css2?'
         'family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans:wght@400;500;600&display=swap">')

CSS = """
<style>
:root {
  --pl-bg: #F7F7F4; --pl-side: #FFFFFF; --pl-surface: #FFFFFF;
  --pl-text: #1A1A18; --pl-text-2: #5C5C57; --pl-text-3: #8E8E87;
  --pl-line: #E4E3DD; --pl-line-strong: #CFCEC6;
  --pl-accent: #0F766E; --pl-accent-hover: #115E59; --pl-accent-wash: #E6F2F0;
  --pl-ok-bg: #E7F3EA; --pl-ok: #23683A; --pl-warn-bg: #FBF0DA; --pl-warn: #8A5A0B;
  --pl-bad-bg: #FBE7E5; --pl-bad: #9B2C24; --pl-mute-bg: #EFEEE9; --pl-mute: #5C5C57;
}
:root[data-theme='dark'] {
  --pl-bg: #17181A; --pl-side: #1D1F21; --pl-surface: #1D1F21;
  --pl-text: #ECECE8; --pl-text-2: #A9A9A3; --pl-text-3: #7C7C76;
  --pl-line: #2E3033; --pl-line-strong: #3C3F43;
  --pl-accent: #2DB3A6; --pl-accent-hover: #4CC7BB; --pl-accent-wash: #173634;
  --pl-ok-bg: #1C3324; --pl-ok: #7CCB93; --pl-warn-bg: #3A2E14; --pl-warn: #E7B25C;
  --pl-bad-bg: #3A1D1A; --pl-bad: #F0928A; --pl-mute-bg: #2A2C2F; --pl-mute: #A9A9A3;
}
html, body { background: var(--pl-bg) !important; color: var(--pl-text);
  font-family: 'IBM Plex Sans', system-ui, sans-serif; font-size: 13px; }
.nicegui-content { padding: 0 !important; }
.mono { font-family: 'IBM Plex Mono', ui-monospace, monospace; font-size: 12px; }

.pl-side { width: 208px; min-height: 100vh; background: var(--pl-side);
  border-right: 1px solid var(--pl-line); padding: 16px 10px; gap: 2px; }
.pl-brand { font-weight: 600; font-size: 14px; padding: 2px 10px 14px; letter-spacing: .01em; }
.pl-brand span { color: var(--pl-accent); }
.pl-nav a { display: block; padding: 6px 10px; border-radius: 4px; color: var(--pl-text-2);
  text-decoration: none; }
.pl-nav a:hover { background: var(--pl-mute-bg); color: var(--pl-text); }
.pl-nav a.active { background: var(--pl-accent-wash); color: var(--pl-accent); font-weight: 500; }
.pl-main { flex: 1; min-width: 0; padding: 20px 28px 40px; gap: 0; }

.pl-h1 { font-size: 18px; font-weight: 600; margin: 0; }
.pl-meta { color: var(--pl-text-2); font-size: 12px; }
.pl-label { font-size: 11px; color: var(--pl-text-3); text-transform: uppercase;
  letter-spacing: .06em; margin: 14px 0 4px; }
.pl-box { background: var(--pl-surface); border: 1px solid var(--pl-line); border-radius: 4px;
  padding: 12px 14px; }
.pl-strip { display: flex; gap: 24px; padding: 10px 0; border-bottom: 1px solid var(--pl-line);
  margin-bottom: 4px; }
.pl-strip div b { display: block; font-size: 15px; font-weight: 500; color: var(--pl-text); }
.pl-strip div { font-size: 11px; color: var(--pl-text-3); }
.pl-banner { border: 1px solid var(--pl-warn); background: var(--pl-warn-bg); color: var(--pl-warn);
  border-radius: 4px; padding: 8px 12px; margin: 8px 0; }
.pl-log { font-family: 'IBM Plex Mono', monospace; font-size: 11px; white-space: pre-wrap;
  background: var(--pl-surface); border: 1px solid var(--pl-line); border-radius: 4px;
  padding: 8px 10px; max-height: 260px; overflow: auto; color: var(--pl-text-2); }

.pl-badge { display: inline-block; padding: 1px 8px; border-radius: 3px; font-size: 11px;
  font-weight: 500; background: var(--pl-mute-bg); color: var(--pl-mute); }
.pl-badge.ok { background: var(--pl-ok-bg); color: var(--pl-ok); }
.pl-badge.warn { background: var(--pl-warn-bg); color: var(--pl-warn); }
.pl-badge.bad { background: var(--pl-bad-bg); color: var(--pl-bad); }
.pl-badge.accent { background: var(--pl-accent-wash); color: var(--pl-accent); }

.q-table__container { background: var(--pl-surface) !important; border: 1px solid var(--pl-line);
  border-radius: 4px; box-shadow: none !important; color: var(--pl-text); }
.q-table th { font-size: 11px !important; color: var(--pl-text-3) !important; font-weight: 500 !important;
  text-transform: uppercase; letter-spacing: .04em; }
.q-table td, .q-table th { border-color: var(--pl-line) !important; padding: 6px 10px !important;
  font-size: 13px; }
.q-table tbody tr:hover { background: var(--pl-bg); }

.q-btn.pl-primary { background: var(--pl-accent) !important; color: #fff !important; border-radius: 4px; }
.q-btn.pl-primary:hover { background: var(--pl-accent-hover) !important; }
.q-btn.pl-secondary { border: 1px solid var(--pl-line-strong); color: var(--pl-text) !important;
  border-radius: 4px; }
.q-tab { text-transform: none !important; font-size: 13px; min-height: 36px; }
.q-tabs { border-bottom: 1px solid var(--pl-line); }
.q-tab--active { color: var(--pl-accent) !important; }
.q-field--outlined .q-field__control { border-radius: 4px; background: var(--pl-surface); }
.pl-choice { border: 1px solid var(--pl-line); border-radius: 4px; padding: 10px 12px;
  background: var(--pl-surface); cursor: pointer; }
.pl-choice[data-selected='true'] { border-color: var(--pl-accent); background: var(--pl-accent-wash); }
</style>
"""


def build_global_css() -> str:
    return FONTS + CSS
