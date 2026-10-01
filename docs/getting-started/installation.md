# Installation

## Requirements

- Python 3.11 or later
- Biopython >= 1.81
- NiceGUI >= 2.0 for the web interface (installed automatically)
- (Optional) pywebview >= 5.0 for desktop-window mode — `pip install ".[native]"`
- (Optional) BLAST+ command-line tools for off-target checking
- (Optional) Bowtie2 for genome-wide alignment QC

## Install from Source

```bash
git clone https://github.com/nickshakari/padlock-designer.git
cd padlock-designer
pip install .
```

## Install with GUI Support

```bash
pip install ".[gui]"
```

## Install for Development

```bash
pip install -e ".[dev]"
```

This installs pytest, pytest-cov, ruff, and mypy for testing and linting.

## Verify Installation

```bash
python cli.py design --help
```

You should see the CLI help output with three subcommands: `design`, `variant`, and `batch`.

## Optional: BLAST Setup

For off-target checking, install NCBI BLAST+ and download the appropriate database:

```bash
# On Ubuntu/Debian
sudo apt install ncbi-blast+

# Download human RefSeq mRNA database
update_blastdb.pl --decompress refseq_mrna
```

Then enable BLAST QC with the `--blast` flag:

```bash
python cli.py design --genes KRAS --blast --output kras.csv
```

## Optional: Pre-commit Hooks

If you plan to contribute, install pre-commit hooks for automatic code formatting:

```bash
pip install pre-commit
pre-commit install
```
