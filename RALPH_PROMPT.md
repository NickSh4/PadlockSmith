# Padlock Probe Designer v3 — Ralph Loop Prompt

## ROLE

You are building a **desktop GUI application** for designing padlock probes for spatial transcriptomics (HybISS, SCRINSHOT). The app uses **Python + Tkinter** (like KaroSpaceBuilder) and must be packageable with PyInstaller into a standalone executable.

## PROJECT LOCATION

```
padlock_designer/
```

## EXISTING CODEBASE (DO NOT REWRITE — extend and integrate)

The backend is already built and tested (71/71 tests passing). These modules are COMPLETE:

```
core/designer.py      — Probe design engine (Tm filter, k-mer, scoring, top-N)
core/protocols.py     — Strategy pattern for 3 protocols (KOD, T4RNL2, SCRINSHOT)
core/scoring.py       — Composite scoring engine (5 sub-scores, weighted)
core/sequence.py      — Reverse complement, GC, homopolymer
core/tm.py            — SantaLucia 1998 nearest-neighbor Tm calculation
core/restraints.py    — Preset loading, safety validation, diff/hash
core/cache.py         — DiskCache with TTL
core/controls.py      — PNK control probe generation
core/regions.py       — Genomic region generator (isoform consensus)
core/pipeline.py      — End-to-end pipeline orchestrator
qc/blast.py           — BLAST specificity check (+ stub when unavailable)
qc/kmer.py            — K-mer uniqueness prefilter
qc/structure.py       — Hairpin ΔG estimation
data/models.py        — All dataclasses (Protocol, ProbeTarget, ProbeCandidate, etc.)
data/project_io.py    — JSON save/load
adapters/ncbi.py      — NCBI RefSeq transcript fetcher
adapters/ensembl.py   — Ensembl REST transcript fetcher
adapters/local_fasta.py — Local FASTA file adapter
export/csv_export.py  — CSV/TSV export with 30+ columns
export/idt_export.py  — IDT order sheet format
presets/default_presets/*.json — SOP defaults for all 3 protocols
tests/                — 71 passing tests
```

**Partially built Tkinter UI** (started, needs completion):
```
ui_tk/theme.py        — Dark/light theme (Catppuccin-inspired, ttk clam)
ui_tk/widgets.py      — Reusable widgets (CollapsibleFrame, LogPanel, etc.)
ui_tk/app_window.py   — Main window with sidebar stepper (6 steps)
ui_tk/step_setup.py   — Step 1: protocol/species/source selection
```

**Old PySide6 UI** (leave untouched, keep for backward compat):
```
ui/                   — All PySide6 tab files (do NOT modify)
main.py               — PySide6 entry point (do NOT modify)
```

## WHAT TO BUILD

Complete the **Tkinter desktop app** with these 6 wizard steps:

### Step 1: Setup (partially done — `ui_tk/step_setup.py`)
- Protocol radio buttons (KOD / T4RNL2 / SCRINSHOT) with descriptions ✓
- Species dropdown (Human / Mouse / custom) ✓
- Transcript source (NCBI / Ensembl / Local FASTA) ✓
- BLAST enable checkbox with auto-detection ✓
- "Next" button ✓

### Step 2: Gene List (`ui_tk/step_genes.py` — NEW)
- Large text area to paste gene symbols (one per line)
- "Load from file" button (reads .txt or .csv)
- Optional barcode/backbone table (Gene | Linker1 | Barcode | Linker2)
- "Fetch Sequences" button that:
  - Uses the adapter from Step 1 to fetch transcripts
  - Runs `core/regions.build_designable_regions()` for each gene
  - Shows progress bar during fetch
  - Displays summary: "Found X/Y genes, Z not found"
  - Lists warnings for not-found genes
- Stores fetched sequences on `app.gene_sequences` (dict[str, dict[str, str]])
- "Next" button (disabled until sequences fetched)

### Step 3: Parameters (`ui_tk/step_params.py` — NEW)
- Load SOP defaults based on protocol selected in Step 1
- Show parameters in collapsible sections:
  - Arm Geometry (arm_length_min/max, delta_max)
  - Thermodynamics (tm_min/max, tm_delta_max)
  - Composition (gc_min/max, homopolymer_max)
  - Specificity (kmer_size, kmer_max_hits, blast thresholds)
  - Selection (top_n_per_gene, max_candidates, min_probe_spacing)
  - Scoring Weights (5 sliders that sum to 1.0)
- "Reset to SOP Defaults" button
- Show restraints hash at bottom
- "Next" button

### Step 4: Design (`ui_tk/step_design.py` — NEW)
- Single "▶ Design Probes" button (large, accent-colored)
- Runs `core/pipeline.run_pipeline()` in a background thread
- Pipeline uses gene_sequences from Step 2, restraints from Step 3
- Live log panel showing progress messages from pipeline callback
- Progress bar (indeterminate during design)
- On completion: auto-advance to Results, enable Results/Export steps
- On error: show error in log, mark step as error

### Step 5: Results (`ui_tk/step_results.py` — NEW)
- Treeview table with columns:
  Gene | Probe# | Score | Arm5'Tm | Arm3'Tm | ΔTm | GC5' | GC3' | K-mer | BLAST | Length | QC
- Gene filter dropdown (show all / specific gene)
- QC filter toggle (all / passing only)
- Summary bar: "X total probes, Y passing, Z genes covered"
- Click a row to show full probe details below the table:
  - Full sequence, IDT notation, arms, junction position, QC report
- Scrollable, sortable by clicking column headers

### Step 6: Export (`ui_tk/step_export.py` — NEW)
- Export format radio buttons: CSV | TSV | IDT Order Sheet | FASTA
- "QC passing only" checkbox
- "Choose output directory" button (folder picker)
- "Export" button that:
  - Uses `export/csv_export.py` for CSV/TSV
  - Uses `export/idt_export.py` for IDT
  - Writes FASTA file for FASTA option (new simple function)
  - Writes summary log file with run parameters
- Shows "Export complete: /path/to/file" on success

### Entry Point (`app.py` — NEW)
- Tkinter app launcher (replaces PySide6 main.py for new UI)
- `python app.py` starts the Tkinter GUI
- Sets the window icon, initializes theme, creates AppWindow

## CRITICAL DOMAIN RULES (probe design biology — DO NOT VIOLATE)

1. **Arms are COMPLEMENT of mRNA** — `arm = reverse_complement(mrna_region)`, NOT identical
2. **KOD/T4RNL2 have 1-nt gap** at junction (discriminatory rN base) — SCRINSHOT has no gap
3. **Probe structure**: `/5Phos/ + arm5 + Lbar(20nt) + Backbone/Anchor(20nt) + arm3 [+ rN]`
4. **Three protocols behave differently**: KOD=1 rN, T4RNL2=2-3 chimeric rN, SCRINSHOT=pure DNA
5. **Tm uses SantaLucia 1998** nearest-neighbor with 50mM NaCl, 200nM oligo
6. The `core/` modules handle all biology — the UI just wires inputs to `pipeline.run_pipeline()`

## TECH CONSTRAINTS

- **Tkinter + ttk only** — no PySide6, no PyQt, no web frameworks
- **Python 3.10+** — use `from __future__ import annotations`
- **Threading for long tasks** — use `threading.Thread` with Tk `after()` for UI updates
- **No external UI deps** — only standard library tkinter + existing pip deps (biopython)
- **Dark theme by default** — use `ui_tk/theme.py` palette system

## VERIFICATION (run after EVERY iteration)

```bash
cd padlock_designer

# 1. ALL existing tests must pass
python -m pytest tests/ -v

# 2. App must launch without errors
timeout 5 python -c "
import tkinter as tk
from ui_tk.app_window import AppWindow
root = AppWindow()
root.after(2000, root.destroy)
root.mainloop()
print('APP_LAUNCH_OK')
" 2>&1 | tail -5

# 3. All step modules must import cleanly
python -c "
from ui_tk.step_setup import SetupStep
from ui_tk.step_genes import GenesStep
from ui_tk.step_params import ParamsStep
from ui_tk.step_design import DesignStep
from ui_tk.step_results import ResultsStep
from ui_tk.step_export import ExportStep
print('ALL_IMPORTS_OK')
"

# 4. Pipeline must run headless (no GUI) with test data
python -c "
from data.models import Protocol, ActiveRestraints
from core.restraints import load_all_presets, build_active
from core.pipeline import run_pipeline
presets = load_all_presets()
active = build_active('kod_sop_default', presets)
result = run_pipeline(
    gene_symbols=['TEST_GENE'],
    active=active,
    protocol=Protocol.KOD,
    isoform_sequences={'TEST_GENE': {'NM_TEST': 'ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG' * 3}},
    transcript_source='NCBI',
)
assert result.success, f'Pipeline failed: {result.log_messages}'
assert len(result.candidates) > 0, 'No candidates produced'
print(f'PIPELINE_OK: {len(result.candidates)} candidates')
"
```

**All 4 checks must pass before outputting the completion promise.**

## ITERATION STRATEGY

Each iteration should focus on ONE step at a time:

1. **Iteration 1-2**: Complete `step_genes.py` + wire to app_window
2. **Iteration 3-4**: Complete `step_params.py` with collapsible sections
3. **Iteration 5-6**: Complete `step_design.py` with threaded pipeline execution
4. **Iteration 7-8**: Complete `step_results.py` with sortable treeview
5. **Iteration 9-10**: Complete `step_export.py` + FASTA export
6. **Iteration 11-12**: Create `app.py` entry point, integration testing
7. **Iteration 13-15**: Fix any failing tests, polish UI, handle edge cases

After each step file, run the verification commands. If tests fail, fix them before moving on.

## WHAT NOT TO DO

- Do NOT modify any file in `core/`, `qc/`, `data/`, `export/`, `adapters/`, `presets/` unless fixing an actual import error
- Do NOT modify files in `ui/` (old PySide6 UI) or `main.py`
- Do NOT add new pip dependencies
- Do NOT use asyncio — use threading.Thread for background work
- Do NOT hardcode biology constants — always read from RestraintsProfile via ActiveRestraints
- Do NOT create React/HTML/web-based UI — this is a Tkinter desktop app

## COMPLETION CRITERIA

The task is complete when:
- [ ] All 6 step files exist and are functional (`step_setup.py` through `step_export.py`)
- [ ] `app.py` entry point exists and launches the GUI
- [ ] All 71+ existing tests pass (`python -m pytest tests/ -v`)
- [ ] App launches without errors (Tkinter window opens and closes cleanly)
- [ ] All step module imports succeed
- [ ] Pipeline runs headless with test data and produces candidates
- [ ] User can navigate all 6 steps in the GUI
- [ ] Gene fetch → design → results → export workflow completes end-to-end

Output <promise>PADLOCK_DESIGNER_V3_COMPLETE</promise> when ALL criteria above are met.
