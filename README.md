# Padlock Probe Designer

> **Lab-internal, pre-publication.** This repository is private. Lab members:
> start with [docs/LAB_SETUP.md](docs/LAB_SETUP.md). Please don't redistribute
> the code or anything in `validation/` until the paper is out.

An open-source tool for automated padlock probe design across multiple ligation protocols, with composite scoring, variant-aware design, and multi-species support.

Padlock Probe Designer automates the design of padlock (molecular inversion) probes for in-situ sequencing methods including HybISS, SCRINSHOT, and related spatial transcriptomics workflows. It replaces manual probe design with a reproducible, scored pipeline that handles transcript fetching, candidate generation, thermodynamic filtering, off-target checking, and export to common ordering formats.

## Features

- **Multi-protocol support** â€” KOD, T4RNL2, and SCRINSHOT ligation strategies with protocol-specific arm construction and backbone sequences
- **Variant-aware design** â€” HGVS notation parsing (e.g., `KRAS c.35G>A`) with automatic CDS-to-mRNA coordinate mapping for mutation-spanning probes
- **Probe tiling** â€” Candidate junctions are walked across the entire designable region, then thinned by a greedy non-overlap selector so probes are spread along the transcript rather than clustered
- **Composite scoring** â€” Five sub-scores (Tm balance, GC content, arm length symmetry, homopolymer penalty, specificity) combined with configurable weights
- **Nearest-neighbor Tm** â€” SantaLucia (1998), Sugimoto (1995), and Owczarzy (2008) salt correction models
- **Off-target QC** â€” K-mer uniqueness prefilter, BLAST arm-specificity checking, secondary structure Î”G estimation
- **10 species** â€” Human, mouse, rat, zebrafish, fruit fly, chicken, pig, macaque, nematode, and frog with genome builds and housekeeping gene sets
- **Multiple transcript sources** â€” NCBI RefSeq, Ensembl REST API, or local FASTA files
- **Batch mode** â€” Parallel processing for large gene panels
- **Web UI and CLI** â€” A browser-based six-step wizard plus a full command-line interface
- **Honest QC reporting** â€” A gene that failed to download is reported separately from a gene that genuinely does not exist, and a specificity check that could not run is reported as `UNKNOWN` rather than as a pass

## Installation

```bash
# Clone the repository
git clone https://github.com/NickSH4/PadlockSmith.git   # private â€” see docs/LAB_SETUP.md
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
- pywebview >= 5.0 (optional â€” desktop-window mode)

## Quick Start

### CLI â€” Design probes for a gene panel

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

### CLI â€” Advanced options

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

A six-step wizard: Setup â†’ Panel â†’ Variants â†’ Parameters â†’ Design â†’ Results â†’ Export.

### Checking probes before you order

Any probe list â€” whether or not this tool produced it â€” can be validated
against a protocol's requirements:

```bash
python tools/padlock_qc.py probes.csv --protocol KOD
python tools/padlock_qc.py probes.csv --protocol KOD --target-fasta target.fa
```

Exits non-zero if it finds a blocker (wrong arm orientation, wrong
ribonucleotide count, missing 5â€² phosphate, barcode collision), so it can
be wired into CI. Supplying `--target-fasta` enables the arm-orientation
check; without it the tool reports that orientation was **not** verified
rather than implying it passed.

## Architecture

```
padlock_designer/
â”œâ”€â”€ core/                  # Pipeline engine
â”‚   â”œâ”€â”€ pipeline.py        # Orchestrator: fetch â†’ design â†’ QC â†’ export
â”‚   â”œâ”€â”€ designer.py        # Probe candidate generation and scoring
â”‚   â”œâ”€â”€ protocols.py       # Strategy pattern: KOD, T4RNL2, SCRINSHOT
â”‚   â”œâ”€â”€ scoring.py         # Composite scoring (5 sub-scores)
â”‚   â”œâ”€â”€ tm.py              # Nearest-neighbor Tm calculation
â”‚   â”œâ”€â”€ variants.py        # HGVS parsing, CDSâ†’mRNA mapping
â”‚   â”œâ”€â”€ regions.py         # Genomic region builder
â”‚   â”œâ”€â”€ restraints.py      # Preset loading and validation
â”‚   â”œâ”€â”€ cache.py           # Disk cache with TTL
â”‚   â””â”€â”€ controls.py        # Control probe generation
â”œâ”€â”€ adapters/              # Transcript source adapters
â”‚   â”œâ”€â”€ base.py            # Abstract base class
â”‚   â”œâ”€â”€ ncbi.py            # NCBI RefSeq
â”‚   â”œâ”€â”€ ensembl.py         # Ensembl REST API
â”‚   â””â”€â”€ local_fasta.py     # Local FASTA files
â”œâ”€â”€ qc/                    # Quality control modules
â”‚   â”œâ”€â”€ blast.py           # BLAST off-target check
â”‚   â”œâ”€â”€ bowtie.py          # Bowtie2 alignment QC
â”‚   â”œâ”€â”€ kmer.py            # K-mer uniqueness index
â”‚   â””â”€â”€ structure.py       # Secondary structure Î”G
â”œâ”€â”€ export/                # Output formatters
â”‚   â”œâ”€â”€ csv_export.py      # CSV/TSV export (30+ columns)
â”‚   â””â”€â”€ idt_export.py      # IDT order sheet format
â”œâ”€â”€ data/                  # Data models and I/O
â”‚   â”œâ”€â”€ models.py          # Dataclasses, enums, species registry
â”‚   â””â”€â”€ project_io.py      # Project save/load (JSON)
â”œâ”€â”€ ui_web/                # NiceGUI web interface (six-step wizard)
â”œâ”€â”€ tools/                 # Standalone utilities
â”‚   â””â”€â”€ padlock_qc.py      # Pre-order probe validator
â”œâ”€â”€ presets/               # Default restraints presets
â”œâ”€â”€ tests/                 # 261 tests
â”œâ”€â”€ cli.py                 # Command-line interface
â”œâ”€â”€ main.py                # Convenience entry point
â””â”€â”€ app.py                 # Application entry point
```

## Supported Protocols

| Protocol | Ligase | Discriminator | Arm Tm | Use case |
|----------|--------|---------------|--------|----------|
| KOD | KOD1Rnl (KOD ligase) | 1 rN at 3′ end | no filter (Moldia 15 + 15 nt rules) | Direct RNA (KODFISH): expression and mutations |
| T4RNL2 | T4 RNA Ligase 2 | 1 terminating rN at 3′ end | no filter (Moldia 15 + 15 nt rules) | dRNA-HybISS / HybRISS: expression only |
| SCRINSHOT | SplintR / PBCV-1 | none, pure DNA | 50–60 °C | Expression profiling |

Exactly one ribonucleotide is permitted for the rN-based protocols: phi29
stalls on RNA during rolling-circle amplification, so a longer chimeric
tail blocks amplification.

### Buffer conditions

Tm thresholds are meaningless without the buffer they assume. The shipped
presets declare `na_conc`, `mg_conc` and `oligo_conc` explicitly and
default to **2Ã—SSC (â‰ˆ300 mM Naâº)**. A 20-mer at 50% GC melts near 56 Â°C in
50 mM Naâº but near 64 Â°C in 2Ã—SSC â€” so a Tm window written for one salt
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
  url       = {https://github.com/nickshakari/padlock-designer},
  version   = {1.0.0}
}
```

## License

This project is licensed under the MIT License â€” see [LICENSE](LICENSE) for details.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and guidelines.
