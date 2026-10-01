# Changelog

All notable changes to Padlock Probe Designer are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-03-16

### Added

- **Multi-protocol support** — KOD, T4RNL2, and SCRINSHOT protocols with strategy pattern architecture
- **Variant-aware design** — HGVS notation parsing (`GENE c.POS REF>ALT`) with automatic CDS-to-mRNA coordinate mapping
- **Composite scoring engine** — Six sub-scores (Tm balance, GC content, junction quality, specificity, structure, accessibility) with configurable weights
- **Nearest-neighbor Tm calculation** — SantaLucia 1998, Sugimoto 1995, and Owczarzy 2008 models
- **K-mer uniqueness prefilter** — Fast off-target screening before BLAST
- **BLAST arm specificity QC** — Optional off-target checking against RefSeq/genome databases
- **Secondary structure QC** — Hairpin ΔG estimation
- **10-species support** — Human, mouse, rat, zebrafish, fruit fly, chicken, pig, macaque, nematode, frog
- **Three transcript adapters** — NCBI RefSeq, Ensembl REST API, local FASTA
- **Batch processing** — Parallel design for large gene panels
- **CLI with three subcommands** — `design`, `variant`, `batch`
- **Tkinter GUI** — Six-step wizard with dark/light theming
- **Export formats** — CSV, TSV, IDT order sheets, FASTA
- **Default SOP presets** — One per protocol with all restraint parameters
- **JSON restraints overrides** — Customize any parameter without editing presets
- **158 automated tests** — Including golden SOP validation
- **CI/CD pipeline** — GitHub Actions with pytest, ruff, mypy across Python 3.11–3.13
- **PyPI release workflow** — Automated publishing via trusted publishing
