# Examples

This directory contains example inputs for Padlock Probe Designer.

## Files

- `gene_list.txt` — A simple gene list (one gene per line) for use with the `batch` subcommand
- `variants.txt` — Example HGVS variant strings for variant-aware probe design
- `custom_restraints.json` — Example restraints override file showing all tunable parameters

## Usage

```bash
# Design probes for the example gene list
python cli.py batch --gene-list examples/gene_list.txt --output-dir examples/output/ --parallel 4

# Design variant-specific probes
python cli.py variant --variants "$(cat examples/variants.txt | tr '\n' ',')" --output examples/variant_probes.csv

# Use custom restraints
python cli.py design --genes KRAS --json-config examples/custom_restraints.json --output examples/kras_custom.csv
```
