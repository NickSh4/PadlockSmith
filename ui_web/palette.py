"""Visual language from the PadlockSmith mockups: dark by default, dense tables, one link colour,
status colour on badges only, IBM Plex. [data-theme='light'] swaps the tokens.
"""

from __future__ import annotations

FONTS = (
    '<link rel="stylesheet" href="https://fonts.googleapis.com/css2?'
    'family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans:wght@400;500;600&display=swap">'
)

CSS = """
<style>
:root {
  --pl-bg: #1F1F1E; --pl-side: #161615; --pl-card: #262624; --pl-hover: #2A2A28;
  --pl-text: #ECEBE7; --pl-text-2: #A6A49E; --pl-text-3: #95938D;
  --pl-line: #2E2D2B; --pl-line-strong: #3A3936; --pl-nav-sel: #2F2E2C;
  --pl-link: #6AAEF5; --pl-fill: #F2F1EC; --pl-on-fill: #1A1A19;
  --pl-blue-bg: #13284A; --pl-blue: #6AAEF5; --pl-purple-bg: #2A2450; --pl-purple: #A99BFF;
  --pl-green-bg: #163021; --pl-green: #4CC36E; --pl-amber-bg: #3B2A0E; --pl-amber: #E5A63A;
  --pl-red-bg: #3A1B19; --pl-red: #F08A80; --pl-grey-bg: #2E2D2B; --pl-grey: #A6A49E;
}
:root[data-theme='light'] {
  --pl-bg: #FFFFFF; --pl-side: #F7F7F5; --pl-card: #F4F4F1; --pl-hover: #F7F7F5;
  --pl-text: #1A1A19; --pl-text-2: #5C5B57; --pl-text-3: #6B6964;
  --pl-line: #ECEBE6; --pl-line-strong: #DCDBD5; --pl-nav-sel: #ECEBE6;
  --pl-link: #2563C9; --pl-fill: #1A1A19; --pl-on-fill: #FFFFFF;
  --pl-blue-bg: #E3EEFC; --pl-blue: #1F5FBF; --pl-purple-bg: #ECE9FD; --pl-purple: #5B47C9;
  --pl-green-bg: #E5F4E9; --pl-green: #23683A; --pl-amber-bg: #FBF0DA; --pl-amber: #8A5A0B;
  --pl-red-bg: #FBE7E5; --pl-red: #9B2C24; --pl-grey-bg: #EFEEE9; --pl-grey: #5C5B57;
}
html, body { background: var(--pl-bg) !important; color: var(--pl-text);
  font-family: 'IBM Plex Sans', system-ui, sans-serif; font-size: 13px; }
.nicegui-content { padding: 0 !important; }
.mono { font-family: 'IBM Plex Mono', ui-monospace, monospace; font-size: 12px; }
a { color: var(--pl-link); }

/* sidebar */
.pl-side { width: 200px; min-height: 100vh; background: var(--pl-side);
  border-right: 1px solid var(--pl-line); padding: 14px 10px; gap: 2px; flex-shrink: 0; align-self: stretch; }
.pl-brand { display: flex; align-items: center; gap: 10px; padding: 2px 6px 16px; }
.pl-logo { width: 28px; height: 28px; border-radius: 6px; background: var(--pl-fill); color: var(--pl-on-fill);
  display: flex; align-items: center; justify-content: center; font-weight: 600; font-size: 13px; }
.pl-brand-name { font-weight: 500; line-height: 1.2; }
.pl-brand-lab { font-size: 11px; color: var(--pl-text-3); }
.pl-nav-section { font-size: 11px; color: var(--pl-text-3); padding: 10px 8px 4px; }
.pl-nav a { display: flex; align-items: center; gap: 9px; padding: 6px 8px; border-radius: 6px;
  color: var(--pl-text-2); text-decoration: none; }
.pl-nav a .material-icons { font-size: 17px; }
.pl-nav a:hover { background: var(--pl-hover); color: var(--pl-text); }
.pl-nav a.active { background: var(--pl-nav-sel); color: var(--pl-text); font-weight: 500; }
.pl-version { font-size: 11px; color: var(--pl-text-3); padding: 6px 8px; }
.pl-main { flex: 1; min-width: 0; padding: 18px 24px 40px; gap: 0; }

/* text */
.pl-h1 { font-size: 18px; font-weight: 500; margin: 0; line-height: 1.3; letter-spacing: 0; }
.pl-sub { color: var(--pl-text-2); font-size: 12px; }
.pl-meta { color: var(--pl-text-3); font-size: 11px; }
.pl-crumb { font-size: 11px; color: var(--pl-text-3); margin-bottom: 6px; }
.pl-crumb a { color: var(--pl-text-3); text-decoration: none; }
.pl-label { font-size: 11px; color: var(--pl-text-3); margin: 14px 0 4px; }

/* cards, banners, logs */
.pl-box { background: var(--pl-card); border-radius: 6px; padding: 12px 14px; }
.pl-banner { background: var(--pl-amber-bg); color: var(--pl-amber); border-radius: 6px; padding: 8px 10px;
  font-size: 12px; margin: 10px 0; }
.pl-banner.red { background: var(--pl-red-bg); color: var(--pl-red); }
.pl-log { font-family: 'IBM Plex Mono', monospace; font-size: 11px; white-space: pre-wrap;
  background: var(--pl-card); border-radius: 6px; padding: 8px 10px; max-height: 280px; overflow: auto;
  color: var(--pl-text-2); }

/* badges */
.pl-badge { display: inline-block; padding: 2px 8px; border-radius: 6px; font-size: 11px;
  background: var(--pl-grey-bg); color: var(--pl-grey); white-space: nowrap; }
.pl-badge.blue { background: var(--pl-blue-bg); color: var(--pl-blue); }
.pl-badge.purple { background: var(--pl-purple-bg); color: var(--pl-purple); }
.pl-badge.green { background: var(--pl-green-bg); color: var(--pl-green); }
.pl-badge.amber { background: var(--pl-amber-bg); color: var(--pl-amber); }
.pl-badge.red { background: var(--pl-red-bg); color: var(--pl-red); }
.t-green { color: var(--pl-green); } .t-amber { color: var(--pl-amber); } .t-red { color: var(--pl-red); }
.t-muted { color: var(--pl-text-3); } .t-2 { color: var(--pl-text-2); }

/* tables: no box, hairline rows, quiet header */
.q-table__container { background: transparent !important; box-shadow: none !important; color: var(--pl-text); }
.q-table thead tr th { font-size: 11px !important; color: var(--pl-text-3) !important; font-weight: 400 !important;
  border-bottom: 1px solid var(--pl-line-strong) !important; padding: 6px 6px !important; }
.q-table tbody td { border-bottom: 1px solid var(--pl-line) !important; padding: 7px 6px !important;
  font-size: 12px; height: auto !important; }
.q-table tbody tr:hover td { background: var(--pl-hover); }
.q-table__bottom { border-top: none !important; color: var(--pl-text-3); font-size: 11px; }
.q-table .q-checkbox__bg { border-color: var(--pl-line-strong); }
.pl-row-removed td { color: var(--pl-text-3) !important; }
.pl-row-removed td.c-name { text-decoration: line-through; }
.pl-group td { font-size: 11px !important; color: var(--pl-text-2) !important; font-weight: 500;
  padding: 9px 6px 3px !important; border-bottom: none !important; }
.pl-panel-name { font-weight: 500; color: var(--pl-link); text-decoration: none; display: block; }
.pl-panel-name:hover { text-decoration: underline; }

/* controls */
.q-btn.pl-primary { background: var(--pl-fill) !important; color: var(--pl-on-fill) !important;
  border-radius: 6px; font-size: 12px; min-height: 30px; }
.q-btn.pl-secondary { border: 1px solid var(--pl-line-strong); color: var(--pl-text) !important;
  border-radius: 6px; font-size: 12px; min-height: 30px; }
.q-btn.pl-icon { border: 1px solid var(--pl-line-strong); color: var(--pl-text-2) !important;
  border-radius: 6px; min-height: 24px; padding: 0 6px; }
.q-field--outlined .q-field__control { border-radius: 6px; }
.q-field--outlined .q-field__control:before { border-color: var(--pl-line-strong) !important; }
.q-field__native, .q-field__input, .q-select__dropdown-icon { color: var(--pl-text) !important; }
/* Quasar draws placeholders at 70% opacity in the typed-text colour, so they read as values. */
.q-field__native::placeholder, .q-field__input::placeholder {
  color: var(--pl-text-3) !important; opacity: 1 !important; font-style: italic; }
.q-field--dense .q-field__control, .q-field--dense .q-field__marginal { min-height: 30px !important; height: auto; }
.pl-filter .q-field__control { height: 30px !important; min-height: 30px !important; }
.pl-filter .q-field__native { font-size: 12px; min-height: 28px !important; padding: 0 !important; }
.q-menu { background: var(--pl-card) !important; color: var(--pl-text) !important;
  border: 1px solid var(--pl-line-strong); box-shadow: 0 6px 18px rgba(0,0,0,.25) !important; }
.q-item { min-height: 30px !important; font-size: 12px; }
.q-tabs { border-bottom: 1px solid var(--pl-line-strong); }
.q-tab { text-transform: none !important; font-size: 12px; min-height: 32px; padding: 0 2px !important;
  margin-right: 16px; color: var(--pl-text-2); }
.q-tab--active { color: var(--pl-text) !important; font-weight: 500; }
.q-tab__indicator { background: var(--pl-text) !important; height: 2px; }
.q-tab-panels { background: transparent !important; }
.q-expansion-item .q-item { padding: 4px 0 !important; }
.pl-choice { border: 1px solid var(--pl-line-strong); border-radius: 6px; padding: 10px 12px;
  background: var(--pl-card); cursor: pointer; }
.pl-choice:focus-visible { outline: 2px solid var(--pl-link); outline-offset: 2px; }
.pl-choice[data-selected='true'] { border-color: var(--pl-link); background: var(--pl-blue-bg); }
.q-dialog .q-card { background: var(--pl-card); color: var(--pl-text); border-radius: 8px; }
/* probe anatomy */
.pa { font-size: 12px; }
.pa-bar, .pa-bound { font-family: 'IBM Plex Mono', ui-monospace, monospace; font-size: 12px; white-space: pre;
  overflow-x: auto; line-height: 1.7; }
.pa-ruler { color: var(--pl-text-3); font-family: inherit; font-size: 12px; line-height: 1.2; }
.pa-g { display: inline-block; width: 3ch; }
.pa-p5 { color: var(--pl-text-3); text-decoration: underline dashed; }
.pa-arm { color: var(--pl-link); text-decoration: underline solid 2px; }
.pa-bc { color: var(--pl-purple); background: var(--pl-purple-bg); text-decoration: underline dotted; }
.pa-bc.pa-unset { color: var(--pl-text-3); background: none; outline: 1px dashed var(--pl-text-3); }
.pa-anchor { color: var(--pl-grey); background: var(--pl-grey-bg); }
.pa-rn, .pa-j { font-weight: 700; color: var(--pl-text); outline: 1px solid var(--pl-text-2); }
.pa-b { box-shadow: inset 1px 0 0 var(--pl-line-strong); }
.pa-nick { box-shadow: inset 2px 0 0 var(--pl-amber); }
.pa-label { font-size: 11px; color: var(--pl-text-3); margin: 10px 0 2px; }
.pa-note { color: var(--pl-text-2); margin: 4px 0 6px; }

/* next-step strip */
.pl-steps { display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 8px; margin: 14px 0 12px; width: 100%; }
.pl-step { background: var(--pl-card); border: 0; border-bottom: 2px solid transparent; border-radius: 6px; padding: 8px 10px;
  text-align: left; cursor: pointer; font: inherit; color: var(--pl-text); display: flex; flex-direction: column; gap: 2px; }
.pl-step-l { display: flex; justify-content: space-between; align-items: center; font-size: 11px; color: var(--pl-text-3); }
.pl-step-s { font-size: 13px; color: var(--pl-text); }
.pl-step[aria-current="step"] { border-bottom-color: var(--pl-link); }
.pl-step[aria-current="step"] .pl-step-l { font-weight: 600; }
.pl-step:focus-visible { outline: 2px solid var(--pl-link); outline-offset: 1px; }
.pl-step.done .q-icon { color: var(--pl-green); }
.pl-step.blocked .q-icon { color: var(--pl-red); }
.pl-step.todo .q-icon { color: var(--pl-text-3); }
</style>
"""


def build_global_css() -> str:
    return FONTS + CSS
