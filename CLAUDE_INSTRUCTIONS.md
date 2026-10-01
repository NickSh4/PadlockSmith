# Claude Instructions — Padlock Probe Designer

**Written:** 2026-04-07
**Purpose:** Orientation guide for Claude when resuming work on this project.

---

## What This Project Is

**Padlock Probe Designer** is an open-source Python tool (v1.0.0, released 2026-03-16) that automates the design of padlock (molecular inversion) probes for spatial transcriptomics methods: HybISS, SCRINSHOT, and T4RNL2-based workflows. It replaces manual, protocol-specific probe design with a reproducible scored pipeline.

**Owner:** Nick Shakari (nick.shakari@dbb.su.se), Stockholm University
**Repo:** https://github.com/nickshakari/padlock-designer
**License:** MIT
**Target publication:** BMC Bioinformatics (Software Article)

---

## Current State: ~60% Publication-Ready

The core science and engineering are solid. What's still needed is benchmarking, some backend fixes, and manuscript writing.

---

## Architecture Summary

```
padlock_designer/
├── core/           # Pipeline engine (pipeline.py, designer.py, protocols.py, scoring.py, tm.py, variants.py, ...)
├── adapters/       # Transcript sources: NCBI RefSeq, Ensembl REST API, local FASTA
├── qc/             # Off-target QC: BLAST, Bowtie2, k-mer index, secondary structure ΔG
├── export/         # Output: CSV/TSV (30+ columns), IDT order sheet format
├── data/           # Dataclasses, enums, species registry, project save/load
├── ui_tk/          # Tkinter 6-step wizard GUI (dark/light theme)
├── presets/        # SOP restraint presets (one per protocol)
├── tests/          # 158 tests across 13 files (~2,000 LOC)
├── benchmarks/     # Benchmarking scripts and results (in progress)
├── cli.py          # CLI: `design`, `variant`, `batch` subcommands
├── main.py         # GUI entry point
└── app.py          # Application bootstrap
```

**Key design patterns:**
- Strategy pattern for protocols (KOD, T4RNL2, SCRINSHOT)
- ABC interfaces for transcript adapters
- Profile-based restraints system with presets + JSON overrides
- Composite scoring: 5–6 sub-scores all normalized to [0,1], configurable weights

---

## Supported Features

- **3 ligation protocols:** KOD, T4RNL2, SCRINSHOT
- **10 species:** Human, mouse, rat, zebrafish, fruit fly, chicken, pig, macaque, nematode, frog
- **3 transcript sources:** NCBI RefSeq, Ensembl REST API, local FASTA
- **Variant-aware:** HGVS notation parsing (SNVs only — e.g., `KRAS c.35G>A`)
- **Tm models:** SantaLucia 1998, Sugimoto 1995, Owczarzy 2008
- **QC:** K-mer uniqueness prefilter, BLAST arm specificity, hairpin ΔG
- **Batch mode:** Parallel processing for large gene panels
- **Export:** CSV, TSV, IDT order sheet, FASTA
- **GUI + CLI**

---

## Known Backend Issues (from BACKEND_REVIEW.md, scored 7.2/10)

Address these roughly in priority order:

### HIGH Priority
1. **`_last_diagnostics` anti-pattern** — `design_probes()` stores diagnostics as a function attribute; should return a tuple instead.
2. **DiskCache thread safety** — No `threading.Lock` on global cache singletons; can corrupt JSON under concurrent access.
3. **Bare `except Exception:` in adapters** — `ncbi.py`, `ensembl.py`, `blast.py` silently swallow all errors. Replace with specific exception types.
4. **No input DNA validation** — Invalid bases propagate silently through Tm/GC/k-mer. Add a `validate_sequence()` guard at adapter output.
5. **No timeout on NCBI Entrez calls** — Pipeline can hang indefinitely. Add `timeout=30`.
6. **Hardcoded `"GRCh38"` genome build** — In two places in `pipeline.py`. Move to `ProjectData`.

### MEDIUM Priority
7. **Hairpin ΔG is a rough heuristic** — Document clearly; long-term: integrate RNAfold via subprocess.
8. **Magic numbers in `scoring.py`** — Move constants (`kmer_max_tolerable=3`, normalization `10.0`, structure multiplier `2.0`) to `ScoringWeights` dataclass.
9. **DiskCache grows without bounds** — No size limit or LRU eviction. Add `max_entries` parameter.
10. **HGVS parser only handles SNVs** — Insertions, deletions, multi-base variants silently rejected. Document clearly; extend regex patterns long-term.

### LOW Priority
11. **No NCBI rate limiting** — NCBI allows 3 req/sec. Add `time.sleep(0.34)` between Entrez calls.
12. **Naive substring matching in LocalFasta** — "VIM" matches "VIMENTIN". Use word-boundary matching.
13. **Hardcoded logger box width** — `width=62` breaks for long messages. Make dynamic.
14. **No schema versioning in project files** — `load_project()` silently breaks on schema changes. Add `_schema_version` field.

---

## Test Coverage Gaps (from BACKEND_REVIEW.md)

The following modules have **no tests yet** — these are priority additions:

| Module | Tests Needed |
|--------|-------------|
| `core/pipeline.py` | Integration test with mock adapters |
| `core/variants.py` | HGVS parsing, CDS→mRNA mapping, edge cases |
| `core/protocols.py` | KOD/T4RNL2/SCRINSHOT probe assembly |
| `core/regions.py` | Consensus finding, edge cases |
| `adapters/*.py` | Mock-based adapter tests |
| `qc/blast.py` | Mock subprocess calls |
| `qc/structure.py` | Hairpin edge cases |
| `export/*.py` | CSV/IDT output format validation |

Run tests with: `pytest` or `pytest --cov=core --cov=adapters --cov=qc --cov=export`

---

## Publication Roadmap (from PUBLICATION_ROADMAP.md)

Target: **BMC Bioinformatics Software Article**

| Phase | Status | Tasks |
|-------|--------|-------|
| 1. Repo hygiene | ✅ Done | LICENSE, README, CITATION.cff, CONTRIBUTING.md — all present |
| 2. CI/CD | ✅ Done (per CHANGELOG) | GitHub Actions, pytest, ruff, mypy |
| 3. Documentation | Partial | `docs/` with mkdocs exists (`mkdocs.yml`), may need more content |
| 4. Benchmarking | 🔴 Not done | The critical gap — see below |
| 5. Manuscript | 🔴 Not done | Depends on benchmarking results |

**Internal dev files** that should be removed from the public repo before submission:
- `CHATGPT_WORKFORCE_PROMPTS.md`
- `RALPH_PROMPT.md`
- `BACKEND_REVIEW.md`
- `CLAUDE_INSTRUCTIONS.md` (this file)
- `presentation.html`

---

## Benchmarking Plan (from BENCHMARKING_PLAN.md)

This is the most important outstanding task. The Results section of the manuscript needs:

### Tier 1 — Tool Comparison (PRIMARY)
Compare against **multi_padlock_design** (Moldia/Nilsson lab) on a 10-gene panel:
`KRAS, TP53, EGFR, ACTB, GAPDH, MYC, SOX2, EPCAM, VIM, CD44`

Metrics: probe count, Tm range, Tm balance (|Tm5′−Tm3′|), GC content, off-target hits, run time.

Also compare **feature table** vs AutoPLP and ProbeMaker (no code needed — methodology comparison).

### Tier 2 — Performance Scaling
- Gene count scaling (1, 5, 10, 50, 100, 500 genes)
- Parallel worker speedup (1, 2, 4, 8 workers on 100-gene panel)
- Protocol comparison (KOD vs T4RNL2 vs SCRINSHOT on 10-gene panel)

Script template already in `BENCHMARKING_PLAN.md`.

### Tier 3 — Wet-Lab Validation (Optional but high-impact)
- Retrospective: run tool on genes from past HybISS/SCRINSHOT experiments, compare rank-1 probe to manually chosen probe.
- Prospective: synthesize 3–5 probes and test in tissue (not strictly required for Software Article).

---

## Figures Needed for Manuscript

| Figure | Content |
|--------|---------|
| Fig. 1 | Architecture diagram — `architecture.svg` already exists |
| Fig. 2 | Tm distribution boxplot: Padlock Designer vs multi_padlock_design |
| Fig. 3a | Scaling: run time vs gene count (log-log) |
| Fig. 3b | Parallel speedup curve |
| Fig. 4 | Protocol comparison: candidates per gene × protocol (grouped bar chart) |
| Fig. S1 | Score component distributions (supplementary) |
| Fig. S2 | GUI screenshot (supplementary) |

---

## How to Run the Tool

```bash
# CLI — design probes
python cli.py design --genes KRAS,TP53,EGFR --output probes.csv

# CLI — variant probes (HGVS)
python cli.py variant --variants "KRAS c.35G>A" --output variant_probes.csv

# CLI — batch mode
python cli.py batch --gene-list genes.txt --output-dir ./results --parallel 8

# GUI
python main.py

# Tests
pytest
pytest --cov=core --cov-report=term-missing
```

---

## What Nick Probably Needs Help With Next

In rough priority order:

1. **Run the benchmarks** — This is the publication bottleneck. Nick needs to run the 10-gene panel comparison with multi_padlock_design and the scaling/protocol experiments. I can write or improve the benchmark harness scripts.
2. **Fix HIGH-priority backend issues** — Especially thread safety, input validation, and the `_last_diagnostics` anti-pattern.
3. **Fill test coverage gaps** — Especially `test_variants.py`, `test_protocols.py`, `test_pipeline_integration.py`.
4. **Generate benchmark figures** — Once benchmark data exists, write matplotlib/seaborn scripts to produce the manuscript figures.
5. **Draft the manuscript** — BMC Bioinformatics Software Article format. Outline is in PUBLICATION_ROADMAP.md.
6. **Mint Zenodo DOI** — Connect GitHub repo to Zenodo for a citable DOI.

---

## Key File Locations

| File | Purpose |
|------|---------|
| `core/pipeline.py` | Main orchestrator: fetch → design → QC → export |
| `core/designer.py` | Probe candidate generation and scoring |
| `core/protocols.py` | KOD, T4RNL2, SCRINSHOT strategy implementations |
| `core/scoring.py` | Composite scoring (6 sub-scores) |
| `core/tm.py` | Nearest-neighbor Tm calculation |
| `core/variants.py` | HGVS parsing and CDS→mRNA coordinate mapping |
| `data/models.py` | All dataclasses, enums, species registry |
| `presets/` | Default SOP restraint profiles (JSON) |
| `tests/` | 158 tests, run with `pytest` |
| `PUBLICATION_ROADMAP.md` | Full gap analysis and timeline |
| `BACKEND_REVIEW.md` | Detailed code review with fix suggestions |
| `BENCHMARKING_PLAN.md` | Benchmark protocol and figure plan |
