# Padlock Probe Designer

> **Lab-internal, pre-publication.** This repository is private. Lab members:
> start with [docs/LAB_SETUP.md](docs/LAB_SETUP.md). Please don't redistribute
> the code or anything in `validation/` until the paper is out.

An open-source tool for automated padlock probe design across multiple ligation protocols, with composite scoring, variant-aware design, and multi-species support.

Padlock Probe Designer automates the design of padlock (molecular inversion) probes for in-situ sequencing methods including HybISS, SCRINSHOT, and related spatial transcriptomics workflows. It replaces manual probe design with a reproducible, scored pipeline that handles transcript fetching, candidate generation, thermodynamic filtering, off-target checking, and export to common ordering formats.

## Features

- **Multi-protocol support**: KOD, T4RNL2, and SCRINSHOT ligation strategies with protocol-specific arm construction and backbone sequences
- **Variant-aware design**: HGVS notation parsing (e.g., `KRAS c.35G>A`) with automatic CDS-to-mRNA coordinate mapping for mutation-spanning probes
- **Probe tiling**: Candidate junctions are walked across the entire designable region, then thinned by a greedy non-overlap selector so probes are spread along the transcript rather than clustered
- **Composite scoring**: Five sub-scores (Tm balance, GC content, arm length symmetry, homopolymer penalty, specificity) combined with configurable weights
- **Nearest-neighbor Tm**: Sugimoto (1995) RNA/DNA parameters for KOD and T4RNL2 arms, Allawi & SantaLucia (1997) DNA/DNA parameters for SCRINSHOT arms, Owczarzy (2008) salt correction
- **Off-target QC**: K-mer uniqueness prefilter, BLAST of each probe's whole binding site (both arms must match), secondary structure ΔG estimation
- **10 species**: Human, mouse, rat, zebrafish, fruit fly, chicken, pig, macaque, nematode, and frog with genome builds and housekeeping gene sets
- **Multiple transcript sources**: NCBI RefSeq, Ensembl REST API, or local FASTA files
- **Batch mode**: Parallel processing for large gene panels
- **Web UI and CLI**: A browser-based projects workflow (Inputs, Design, Barcodes, Check, Order) plus a full command-line interface
- **Honest QC reporting**: A gene that failed to download is reported separately from a gene that genuinely does not exist, and a specificity check that could not run is reported as `UNKNOWN` rather than as a pass

## Installation

```bash
# Clone the repository
git clone https://github.com/NickSh4/PadlockSmith.git   # private, see docs/LAB_SETUP.md
cd PadlockSmith

# Install with pip (requires Python >= 3.11)
pip install .

# Optional: desktop-window mode instead of a browser tab
pip install ".[native]"

# Or install in development mode
pip install -e ".[dev]"
```

### Dependencies

- Python >= 3.11
- Biopython >= 1.81
- NiceGUI >= 2.0 (web interface)
- pandas (used by `tools/padlock_qc.py`)
- pywebview >= 5.0 (optional, desktop-window mode)

## Quick Start

### CLI: design probes for a gene panel

```bash
# Design KOD probes for three genes, export as CSV
python cli.py design --genes KRAS,TP53,EGFR --output probes.csv

# Design SCRINSHOT probes for mouse genes
python cli.py design --genes Actb,Gapdh --species "Mus musculus" --protocol SCRINSHOT --output mouse_probes.csv

# Design variant-specific probes using HGVS notation
python cli.py variant --variants "KRAS c.35G>A,TP53 c.742C>T" --output variant_probes.csv

# Batch mode with parallelism
python cli.py batch --gene-list genes.txt --output-dir ./results --parallel 8
```

### CLI: advanced options

```bash
# Use Ensembl as transcript source with BLAST QC enabled
python cli.py design --genes MYC --source Ensembl --blast --output myc.csv

# Use a local FASTA file
python cli.py design --genes KRAS --source Local_FASTA --fasta-path transcripts.fa --output kras.csv

# Override restraints with a custom JSON config
python cli.py design --genes KRAS --json-config my_restraints.json --output kras.csv

# Export in IDT order-sheet format
python cli.py design --genes KRAS,TP53 --format idt --output order.csv
```

### Web interface

```bash
python app.py              # opens http://127.0.0.1:8080 in your browser
python app.py --native     # desktop window instead (requires the [native] extra)
python app.py --light      # light theme
python app.py --headless   # verify the install without opening anything
```

`python app.py` opens a Projects list. The sidebar has Projects, New panel, Barcodes,
Presets and Anchors. "New panel" creates a project.

A project page shows a five-step strip: Inputs, Design, Barcodes, Check, Order. Its tabs
are Probes, Genes, Barcodes, Files, History and Design. The Design tab holds the design
settings, including **Specificity · BLAST+**.

The Files tab shows **Check before export** (blockers and warnings) and the export
formats CSV, TSV, **IDT plates + pooling** and FASTA. Plate export writes the IDT 96-well
plate order (padded to IDT's 288-oligo minimum), a header `.txt`, and one pooling sheet
per panel. Blockers disable the plate export.

For KOD and T4RNL2 expression and mutation panels, the design must be run with BLAST
before the probes can be ordered. See [docs/LAB_SETUP.md](docs/LAB_SETUP.md).

### Checking probes before you order

Any probe list, whether or not this tool produced it, can be validated
against a protocol's requirements:

```bash
python tools/padlock_qc.py probes.csv --protocol KOD
python tools/padlock_qc.py probes.csv --protocol KOD --target-fasta target.fa
```

Exits non-zero if it finds a blocker (wrong arm orientation, wrong
ribonucleotide count, missing 5′ phosphate, barcode collision), so it can
be wired into CI. Supplying `--target-fasta` enables the arm-orientation
check; without it the tool reports that orientation was **not** verified
rather than implying it passed.

## Architecture

```
padlock_designer/
├── core/                  # Pipeline engine
│   ├── pipeline.py        # Orchestrator: fetch → design → QC → export
│   ├── designer.py        # Probe candidate generation and scoring
│   ├── protocols.py       # Strategy pattern: KOD, T4RNL2, SCRINSHOT
│   ├── scoring.py         # Composite scoring (5 sub-scores)
│   ├── tm.py              # Nearest-neighbor Tm calculation
│   ├── variants.py        # HGVS parsing, CDS→mRNA mapping
│   ├── regions.py         # Genomic region builder
│   ├── restraints.py      # Preset loading and validation
│   ├── cache.py           # Disk cache with TTL
│   └── controls.py        # Control probe generation
├── adapters/              # Transcript source adapters
│   ├── base.py            # Abstract base class
│   ├── ncbi.py            # NCBI RefSeq
│   ├── ensembl.py         # Ensembl REST API
│   └── local_fasta.py     # Local FASTA files
├── qc/                    # Quality control modules
│   ├── blast.py           # BLAST off-target check
│   ├── bowtie.py          # Bowtie2 alignment QC
│   ├── kmer.py            # K-mer uniqueness index
│   └── structure.py       # Secondary structure ΔG
├── export/                # Output formatters
│   ├── csv_export.py      # CSV/TSV export (30+ columns)
│   └── idt_export.py      # IDT order sheet format
├── data/                  # Data models and I/O
│   ├── models.py          # Dataclasses, enums, species registry
│   └── project_io.py      # Project save/load (JSON)
├── ui_web/                # NiceGUI web interface (projects workflow)
├── tools/                 # Standalone utilities
│   └── padlock_qc.py      # Pre-order probe validator
├── presets/               # Default restraints presets
├── tests/                 # 261 tests
├── cli.py                 # Command-line interface
├── main.py                # Convenience entry point
└── app.py                 # Application entry point
```

## Supported Protocols

| Protocol | Ligase | Discriminator | Arm Tm | Use case |
|----------|--------|---------------|--------|----------|
| KOD | KOD1Rnl (KOD ligase) | 1 rN at 3′ end, or all DNA for expression panels | no filter (Moldia 15 + 15 nt rules) | Direct RNA (KODFISH): expression and mutations |
| T4RNL2 | T4 RNA Ligase 2 | 1 terminating rN at 3′ end | no filter (Moldia 15 + 15 nt rules) | dRNA-HybISS / HybRISS: expression only |
| SCRINSHOT | SplintR / PBCV-1 | none, pure DNA | 50–60 °C | Expression profiling |

Exactly one ribonucleotide is permitted for the rN-based protocols: phi29
stalls on RNA during rolling-circle amplification, so a longer chimeric
tail blocks amplification. A KOD expression panel can instead order the same
probes all DNA (3′ base as DNA), which the lab's KODFISH notes ligate for
24 h instead of 2 h; set it in the project's Design tab.

KOD is the Nilsson lab's own protocol and is unpublished; there is no
peer-reviewed source for it yet. The published sources for T4RNL2,
SCRINSHOT, the barcode layout and the Tm models are listed in
[docs/guide/protocols.md](docs/guide/protocols.md#sources).

### Buffer conditions

Tm thresholds are meaningless without the buffer they assume. The shipped
presets declare `na_conc`, `mg_conc` and `oligo_conc` explicitly and
default to **2×SSC (≈300 mM Na⁺)**. A 20-mer at 50% GC melts near 56 °C in
50 mM Na⁺ but near 64 °C in 2×SSC, so a Tm window written for one salt
condition is unreachable in the other. If your hybridisation buffer
differs, set `na_conc` in your preset; `validate_restraints_consistency()`
will warn at load time if the resulting Tm window cannot be reached inside
the GC window.

## Running Tests

```bash
# Full test suite
pytest

# With coverage
pytest --cov=core --cov=adapters --cov=qc --cov=export --cov-report=term-missing

# Verbose output
pytest -v
```

## Citation

If you use Padlock Probe Designer in your research, please cite:

```bibtex
@software{shakari2026padlock,
  author    = {Shakari, Nick},
  title     = {Padlock Probe Designer},
  year      = {2026},
  url       = {https://github.com/NickSh4/PadlockSmith},
  version   = {1.0.0}
}
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and guidelines.
