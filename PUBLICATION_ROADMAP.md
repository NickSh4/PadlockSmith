# Publication Roadmap: Padlock Probe Designer

**Date:** 2026-03-16
**Target journals:** BMC Bioinformatics (Software Article), Bioinformatics (Application Note), or PLOS Computational Biology

---

## Current State: ~60% Publication-Ready

The core science and engineering are solid — 158 passing tests, clean architecture with strategy patterns and ABC interfaces, comprehensive Tm calculations (SantaLucia 1998 / Sugimoto 1995 / Owczarzy 2008), three supported protocols (KOD, T4RNL2, SCRINSHOT), variant-aware design, and a professional CLI. What's missing is almost entirely packaging, documentation, and manuscript-level validation.

---

## What's Already Strong

- **Test suite:** 158 tests across 13 files (~2,000 LOC), including golden-reference SOP validation
- **Type hints:** Excellent coverage with `from __future__ import annotations` throughout
- **Architecture:** Strategy pattern for protocols, ABC adapter interfaces, clean separation of concerns
- **CLI:** Three subcommands (`design`, `variant`, `batch`) with `--help`, examples, and JSON override support
- **Science rigor:** Nearest-neighbor Tm, composite scoring (5 sub-scores), k-mer uniqueness prefilter, BLAST off-target checking, secondary structure ΔG estimation
- **Species support:** 10 organisms with RefSeq + Ensembl adapters
- **Packaging:** Modern `pyproject.toml` with setuptools backend

---

## Gap Analysis & Action Items

### Phase 1 — Repository Hygiene (1–2 days)

These are blockers for any journal submission. Reviewers and editors check these immediately.

1. **Add LICENSE file**
   Recommendation: MIT or Apache 2.0. BMC Bioinformatics "strongly recommends" open-source licensing and requires the software be freely available for non-commercial use.

2. **Create README.md**
   Must include: one-paragraph description, installation (`pip install .`), quick-start CLI example, screenshot of GUI, link to documentation, citation block. This is what reviewers see first.

3. **Add CITATION.cff**
   GitHub auto-generates a "Cite this repository" button from this file. Also feeds into Zenodo DOI minting.

4. **Fix version inconsistency**
   `pyproject.toml` says 0.1.0, `data/models.py` says 2.0.0, docstrings say "v3". Pick one (recommend 1.0.0 for publication release) and unify.

5. **Remove internal dev files from repo**
   `CHATGPT_WORKFORCE_PROMPTS.md`, `RALPH_PROMPT.md`, `BACKEND_REVIEW.md`, `presentation.html` — these are internal development artifacts, not publication material. Move to a `dev/` directory or remove from the public repo.

### Phase 2 — CI/CD & Code Quality (1–2 days)

Journals increasingly expect reproducible builds and automated testing.

6. **Add GitHub Actions workflow**
   Minimum: `pytest` on push/PR across Python 3.11–3.13, plus `mypy --strict` type checking. Adds a green badge to README.

7. **Add test coverage tracking**
   `.coveragerc` + `pytest-cov`. Target 80%+. Integrate with Codecov or Coveralls for a coverage badge.

8. **Add linting**
   `ruff` or `black` + `isort`. One-line addition to CI.

9. **Pin exact dependency versions**
   Add a `requirements.txt` or `pdm.lock` so reviewers can reproduce the exact environment. Also add missing runtime dependencies — the codebase uses `requests` for API calls but it's not in `pyproject.toml`.

### Phase 3 — Documentation (3–5 days)

BMC Bioinformatics requires the manuscript to "explain the relevant context and describe the overall architecture of the software implementation."

10. **Write user documentation**
    A `docs/` folder with mkdocs or Sphinx. Sections: Installation, Quick Start, CLI Reference, GUI Walkthrough, Supported Protocols, Adding Custom Presets, API Reference (auto-generated from docstrings).

11. **Create example datasets**
    Minimum: one small FASTA file, one gene list, one expected output CSV. Ideally a `examples/` directory with a shell script that runs a complete demo pipeline. Reviewers must be able to test the software while preserving anonymity (BMC requirement).

12. **Add CONTRIBUTING.md**
    Development setup, how to run tests, coding conventions. Standard for open-source bioinformatics tools.

### Phase 4 — Benchmarking & Validation (1–2 weeks)

This is what makes the difference between "a software tool exists" and "a publishable software tool." Every comparable paper (AutoPLP, ProbeMaker, multi_padlock_design) includes validation against real experimental data.

13. **Benchmark against existing tools**
    Compare output probes against ProbeMaker, AutoPLP, and/or manual SOP design for 5–10 target genes. Show: number of candidates generated, Tm accuracy, off-target rate, run time. This is the core of the Results section.

14. **Wet-lab validation (if available)**
    Even 3–5 probes that have been experimentally validated (e.g., in a HybISS or SCRINSHOT experiment) dramatically strengthens the paper. A sentence like "Probes designed by our tool were successfully used in [experiment] across N genes" is often sufficient.

15. **Performance benchmarking**
    Run time vs. gene count, memory usage, scaling behavior. A simple table or figure showing the tool can handle realistic workloads (50–500 genes).

### Phase 5 — Manuscript (1–2 weeks)

16. **Write the manuscript** following BMC Bioinformatics Software Article format:
    - **Title:** e.g., "Padlock Probe Designer: an open-source tool for automated padlock probe design across multiple ligation protocols"
    - **Abstract:** ≤350 words, 3–10 keywords, no references
    - **Background:** The problem (manual probe design is tedious, error-prone, protocol-specific), existing tools and their limitations, what this tool adds
    - **Implementation:** Architecture overview (pipeline → designer → protocol strategies → QC → export), key algorithms (Tm calculation, composite scoring, k-mer filtering), supported protocols and how they differ
    - **Results:** Benchmark comparisons, validation data, performance metrics
    - **Conclusions:** Summary, future directions (additional protocols, web interface, integration with spatial transcriptomics workflows)
    - **Availability and requirements:** Project name, project home page, operating system, programming language, license, restrictions

17. **Prepare figures**
    Minimum set: (1) Architecture diagram (you already have `architecture.svg`), (2) GUI screenshot, (3) Benchmark comparison table/figure, (4) Example probe output visualization.

18. **Mint a Zenodo DOI**
    Connect the GitHub repo to Zenodo so a DOI is automatically generated on each release. Include this DOI in the manuscript.

---

## Recommended Target: BMC Bioinformatics (Software Article)

**Why this journal:**
- Dedicated "Software Article" category (not competing with methods papers)
- Open access (fits with open-source tool)
- Impact factor ~3.0 — respectable for a software paper
- Explicitly welcomes tools that "represent a significant advance" and are "likely to be of broad utility"
- Comparable tools (ProbeMaker) were published here

**Alternative journals:**
- *Bioinformatics* (Oxford) — Application Notes section, 2-page limit, higher bar
- *PLOS Computational Biology* — Software collection, requires more extensive validation
- *Nucleic Acids Research* — Web Server Issue (if you build a web interface)
- *F1000Research* — Open peer review, fast turnaround, lower impact

---

## Comparable Published Tools

| Tool | Journal | Year | Key differentiator |
|------|---------|------|--------------------|
| ProbeMaker | BMC Bioinformatics | 2005 | General oligo probe framework |
| AutoPLP | ACS Infectious Diseases | 2023 | Pathogen-focused, mutation-tolerant |
| multi_padlock_design | GitHub (Moldia lab) | 2020 | Multiplexed cDNA profiling |
| gear-genomics/padlock | GitHub | ongoing | In-situ sequencing focus |

**Your differentiators:** Multi-protocol support (KOD/T4RNL2/SCRINSHOT) in a single tool, variant-aware design with HGVS parsing, composite scoring with 5 sub-scores, GUI + CLI + batch mode, species registry with 10 organisms.

---

## Timeline Estimate

| Phase | Effort | Calendar time |
|-------|--------|---------------|
| 1. Repo hygiene | 1–2 days | Week 1 |
| 2. CI/CD | 1–2 days | Week 1 |
| 3. Documentation | 3–5 days | Week 2 |
| 4. Benchmarking | 1–2 weeks | Weeks 3–4 |
| 5. Manuscript | 1–2 weeks | Weeks 5–6 |
| **Total** | | **~6 weeks** |

Note: Phases 1–3 are things I can help build right now. Phase 4 requires running the tool against real data and possibly comparing with other tools. Phase 5 is the manuscript itself.

---

## What I Can Do Right Now

If you want, I can start executing on any of these immediately:
- Generate LICENSE, README.md, CITATION.cff, CONTRIBUTING.md
- Set up GitHub Actions CI workflow
- Create example datasets and demo scripts
- Fix the version inconsistency
- Build a docs/ site with mkdocs
- Draft the manuscript outline with placeholder sections
