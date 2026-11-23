# Installation

## Requirements

- Python 3.11 or later
- Biopython >= 1.81
- NiceGUI >= 2.0 for the web interface (installed automatically)
- (Optional) pywebview >= 5.0 for desktop-window mode — `pip install ".[native]"`
- (Optional) BLAST+ command-line tools for off-target checking
- (Optional) Bowtie2 for genome-wide alignment QC

## Environment Variables

Both are optional, and both affect how fast transcript fetching runs.

| Variable | Effect |
|---|---|
| `NCBI_EMAIL` | Contact address sent with every E-utilities request. NCBI asks for a real one and may block anonymous heavy use. Defaults to `user@example.com`. |
| `NCBI_API_KEY` | Raises NCBI's rate limit from ~3 requests/second to ~10, and the adapter paces itself accordingly. |

The key is worth setting for anything beyond a handful of genes. A cold 100-gene
fetch makes two requests per gene, so at 3/s it spends roughly 68 seconds purely
waiting on the rate limit; at 10/s that falls to about 22. Keys are free from your
[NCBI account settings](https://www.ncbi.nlm.nih.gov/account/settings/); see
[New API Keys for the E-utilities](https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities).

```bash
export NCBI_EMAIL="you@institution.edu"
export NCBI_API_KEY="your-key-here"
```

Without a key the run logs one line at startup saying so, with the figures above.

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
