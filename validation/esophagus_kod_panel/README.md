# Esophagus KOD panel — internal

**Unpublished lab data. Do not share outside the lab.**

72 probes across TP53, CHEK2, EP300, CTNND1, PPM1D, NOTCH1, NOTCH2, FAT1 and
CUL3, redesigned and checked against the KOD SOP (April 2026).

| File | What it is |
|---|---|
| `panel_corrected.csv` | Corrected probe sequences (REF/MUT pairs), arms, positions (hg19) |
| `qc_report.md` | QC report against `presets/default_presets/kod_sop_default.json` |

Kept here as retrospective-validation material for the paper: a probe set
designed and ordered by hand that the tool's output can be compared against.

This folder must be removed (and the repository history cleaned, or a fresh
repository created) before any public release.
