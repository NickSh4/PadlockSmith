# Changelog

All notable changes to Padlock Probe Designer are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Expression levels on the Genes tab from the Human Protein Atlas (CC BY 4.0): nTPM in a chosen
  tissue, the top cell types (nCPM), and low / very-high flags (crowding risk). Stored on the
  project with its source; tables are downloaded once to .cache/hpa.
- "Add markers from cell types": pick HPA cell types and tick their enriched genes (>= 4x any
  other cell type) to append to an expression panel, with the source recorded per gene.
- Genotyping panels (KOD): pick two species; the designer finds sites where the orthologous
  transcripts differ by exactly one base at the ligation junction with both arms identical and
  no nearby indel, and designs a probe pair per site that differs only in the 3' rN, one barcode
  per species. Every gene is kept: sites that break a KOD preset rule, or whose mismatch forms a
  G·U wobble, are flagged and ranked last. cDNA-ISS (RT step) support will follow.

### Fixed

- rN base now pairs with the mRNA base at the junction (was read at target_start + len(arm3))
- K-mer prefilter actually runs (index filled via add_sequence was never marked built), checks the
  arm binding sites, and no longer counts isoforms of the same gene as off-targets
- BLAST counts hits on any isoform of the target gene as on-target; `genome` db removed from defaults
- Probe selection keeps the best-scoring probes; spacing includes the junction base
- IDT export refuses placeholder (N) barcodes and gives every probe a unique name; `--barcodes` CLI option
- CLI default preset follows `--protocol` (was a missing `sop_default`); batch fetches sequences once
- Variant CDS start uses the longest ORF instead of Kozak scoring
- Mutation probes: rule misses are warnings (the junction cannot move), WT and MUT get their own barcodes
- Log lines were printed twice on the CLI

### Changed

- Arm Tm via Biopython `Tm_NN` (DNA_NN3, Owczarzy 2008 salt correction incl. K+/Tris/Mg2+, formamide, DMSO)
  at each preset's own buffer
- SCRINSHOT preset follows Oligo Designer Toolsuite; T4RNL2 follows Moldia PLP_directRNA_design_V2;
  KOD uses the Moldia rules in 1x KOD ligation buffer
- GC is checked on the whole target; hairpin is checked per arm

### Removed

- Never-working accessibility score; unused RNA/DNA hybrid and Mg2+ Tm functions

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
