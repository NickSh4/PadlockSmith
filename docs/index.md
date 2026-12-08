# Padlock Probe Designer

**Automated padlock probe design for in-situ sequencing and spatial transcriptomics.**

Padlock Probe Designer replaces manual probe design with a reproducible, scored pipeline that supports multiple ligation protocols, variant-aware design, and batch processing for large gene panels.

## Key Features

- **Multi-protocol**: KOD, T4RNL2, and SCRINSHOT ligation strategies in one tool
- **Variant-aware**: Design probes spanning specific mutations using HGVS notation
- **Scored ranking**: Composite scoring with six sub-scores, not just first-valid selection
- **Rigorous QC**: K-mer uniqueness, BLAST specificity, hairpin ΔG, mRNA accessibility
- **10 species**: Human, mouse, rat, zebrafish, fruit fly, chicken, pig, macaque, nematode, frog
- **Flexible input**: NCBI RefSeq, Ensembl REST, or local FASTA files
- **Web UI + CLI**: A projects workflow in the browser (Inputs, Design, Barcodes, Check, Order) for interactive use, CLI for scripting and batch jobs

## Quick Example

```bash
# Design KOD probes for three genes
python cli.py design --genes KRAS,TP53,EGFR --output probes.csv

# Design variant-specific probes
python cli.py variant --variants "KRAS c.35G>A" --output kras_variant.csv
```

## Getting Started

Head to [Installation](getting-started/installation.md) to set up the tool, or jump to [Quick Start](getting-started/quickstart.md) for a hands-on walkthrough.

## Citation

If you use Padlock Probe Designer in your research, please cite:

```bibtex
@software{shakari2026padlock,
  author  = {Shakari, Nick},
  title   = {Padlock Probe Designer},
  year    = {2026},
  url     = {https://github.com/NickSh4/PadlockSmith},
  version = {1.0.0}
}
```
