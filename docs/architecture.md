# Architecture

Padlock Probe Designer follows a layered pipeline architecture with clean separation between transcript fetching, probe design, quality control, scoring, and export.

## Pipeline Overview

```
Gene List / HGVS Variants
         │
         ▼
┌─────────────────┐
│  Adapter Layer  │  NCBI RefSeq, Ensembl REST, Local FASTA
│  (adapters/)    │  Fetches mRNA transcripts per gene
└────────┬────────┘
         │
         ▼
┌─────────────────┐
│  Region Builder │  Isoform consensus, designable region extraction
│  (core/regions) │  Handles multi-transcript genes
└────────┬────────┘
         │
         ▼
┌─────────────────┐
│  K-mer Index    │  Pre-built from all target transcripts
│  (qc/kmer)      │  Fast uniqueness prefilter
└────────┬────────┘
         │
         ▼
┌─────────────────────────────────────────────┐
│              Design Engine                   │
│  (core/designer)                             │
│                                              │
│  For each gene × each junction position:     │
│    1. Enumerate arm length combinations      │
│    2. Hard filter: length, GC, Tm, hp        │
│    3. K-mer prefilter arms                   │
│    4. Build rN suffix (protocol-specific)    │
│    5. Check hairpin ΔG                       │
│    6. Score on 6 criteria                    │
│    7. Rank and select top-N                  │
└────────┬────────────────────────────────────┘
         │
         ▼
┌─────────────────┐
│  BLAST QC       │  (Optional) Off-target arm specificity
│  (qc/blast)     │  Updates specificity sub-score
└────────┬────────┘
         │
         ▼
┌─────────────────┐
│  Export Layer   │  CSV, TSV, IDT order sheets, FASTA
│  (export/)      │  30+ columns per probe
└─────────────────┘
```

## Module Responsibilities

### `core/pipeline.py` — Orchestrator

The pipeline module coordinates all design steps end-to-end. Key functions:

- `fetch_sequences_for_genes()` — Retrieves mRNA transcripts using the appropriate adapter
- `run_pipeline()` — Full gene-list pipeline: fetch → region build → k-mer index → design → BLAST → export
- `run_variant_pipeline()` — Variant-specific pipeline with HGVS coordinate mapping

The pipeline supports progress callbacks for UI integration and returns a `PipelineResult` dataclass with all candidates, log messages, and gene-level diagnostics.

### `core/designer.py` — Design Engine

Generates and filters probe candidates for a single target region. The design loop:

1. Iterates over junction positions (center ± shift range)
2. For each junction, iterates over arm length combinations
3. Applies hard filters (arm length delta, GC, homopolymer, Tm range, Tm delta)
4. Runs k-mer prefilter on both arms
5. Builds protocol-specific rN suffix
6. Checks hairpin structure
7. Computes composite score
8. Returns top-N candidates with diagnostic counters

### `core/protocols.py` — Strategy Pattern

Each protocol (KOD, T4RNL2, SCRINSHOT) is a `ProtocolStrategy` subclass implementing:

- `build_rn_suffix()` — Protocol-specific discriminatory ribonucleotide
- `assemble_probe()` — Full probe sequence construction
- `assemble_idt()` — IDT ordering notation
- `validate_junction()` — Junction quality classification

The strategy pattern allows adding new protocols without modifying existing code.

### `core/scoring.py` — Composite Scoring

Six sub-scores normalized to [0, 1], combined with configurable weights:

- `score_tm_balance()` — Arm Tm matching and centering
- `score_gc_content()` — GC content centering
- `score_junction_quality()` — Protocol-specific junction quality
- `score_specificity()` — K-mer + BLAST off-target penalty
- `score_structure()` — Hairpin ΔG penalty
- `score_accessibility()` — mRNA accessibility at binding site

### `core/tm.py` — Thermodynamics

Nearest-neighbor Tm calculation:

- Sugimoto (1995) RNA/DNA hybrid parameters for KOD and T4RNL2 arms
- Allawi & SantaLucia (1997) DNA/DNA parameters (Biopython `DNA_NN3`) for SCRINSHOT arms
- Owczarzy (2008) Mg²⁺ salt correction
- SantaLucia (1998) unified parameters for the quick buffer-free estimate (`calc_tm`)

### `core/variants.py` — Variant Processing

HGVS parsing and CDS-to-mRNA coordinate mapping:

- Parses `GENE c.POS REF>ALT` notation
- Maps CDS position to mRNA coordinate using transcript CDS boundaries
- Returns a `VariantSpec` for the design engine

### `adapters/` — Transcript Sources

Abstract `TranscriptAdapter` base class with three implementations:

- `NCBIRefSeqAdapter` — NCBI E-utilities API (default)
- `EnsemblAdapter` — Ensembl REST API
- `LocalFastaAdapter` — Local FASTA file parsing with Biopython

### `qc/` — Quality Control

- `qc/kmer.py` — `KmerIndex` built from all targets, checks arm uniqueness
- `qc/blast.py` — BLAST+ subprocess wrapper for arm specificity
- `qc/bowtie.py` — Bowtie2 alignment QC (alternative to BLAST)
- `qc/structure.py` — Hairpin ΔG estimation and mRNA accessibility

### `export/` — Output Formats

- `csv_export.py` — CSV/TSV with 30+ columns
- `idt_export.py` — IDT ordering format with 5'Phos notation

### `data/models.py` — Data Models

All core dataclasses:

- `ProbeTarget` — Input: gene, mRNA sequence, target region, variant info
- `ProbeCandidate` — Output: arms, Tm, GC, scores, QC report, IDT notation
- `RestraintsProfile` — All design parameters (from preset JSON)
- `ActiveRestraints` — Runtime restraints with overrides applied
- `Protocol` — Enum (KOD, T4RNL2, SCRINSHOT)
- `SpeciesInfo` — Species registry with genome builds and housekeeping genes

## Design Principles

**Strategy pattern for protocols.** New ligation chemistries can be added by implementing `ProtocolStrategy` without touching existing code.

**Adapter pattern for data sources.** New transcript databases (e.g., UCSC, local databases) can be added by implementing `TranscriptAdapter`.

**Scoring over filtering.** Rather than binary pass/fail, candidates are scored continuously so the user sees the best available probes even when no candidate is "perfect."

**Separation of concerns.** The design engine knows nothing about transcript fetching or file export. The pipeline orchestrator connects the layers. The UI communicates through progress callbacks, never by reaching into core logic.
