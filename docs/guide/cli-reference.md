# CLI Reference

Padlock Probe Designer provides three subcommands: `design`, `variant`, and `batch`.

```bash
python cli.py {design,variant,batch} [options]
```

## `design` — Standard Gene Panel

Design probes for one or more genes.

```bash
python cli.py design --genes GENES --output OUTPUT [options]
```

### Required Arguments

| Argument | Description |
|----------|-------------|
| `--genes GENES` | Comma-separated gene symbols (e.g., `KRAS,TP53,EGFR`) |
| `--output OUTPUT` | Output file path |

### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--species SPECIES` | `Homo sapiens` | Species name. See [Supported Species](#supported-species) |
| `--protocol {KOD,T4RNL2,SCRINSHOT}` | `KOD` | Ligation protocol |
| `--format {csv,tsv,idt,fasta}` | `csv` | Export format |
| `--source {NCBI,Ensembl,Local_FASTA}` | `NCBI` | Transcript source |
| `--fasta-path PATH` | — | Path to local FASTA (required if `source=Local_FASTA`) |
| `--blast` | off | Enable BLAST off-target QC |
| `--top-n N` | `5` | Maximum probes per gene |
| `--strict` | off | Enable strict filtering (reject warnings as errors) |
| `--preset NAME` | `sop_default` | Restraints preset name |
| `--json-config PATH` | — | JSON file with restraints overrides |

### Examples

```bash
# Basic design
python cli.py design --genes KRAS,TP53 --output probes.csv

# SCRINSHOT protocol for mouse
python cli.py design --genes Actb,Gapdh --species "Mus musculus" \
  --protocol SCRINSHOT --output mouse.csv

# With BLAST QC and custom top-N
python cli.py design --genes MYC --blast --top-n 10 --output myc.csv

# IDT order sheet format
python cli.py design --genes KRAS --format idt --output order.csv

# Override specific restraints via JSON
python cli.py design --genes KRAS --json-config custom.json --output kras.csv
```

---

## `variant` — Mutation-Specific Probes

Design probes that discriminate a specific point mutation.

```bash
python cli.py variant --variants VARIANTS --output OUTPUT [options]
```

### Required Arguments

| Argument | Description |
|----------|-------------|
| `--variants VARIANTS` | Comma-separated HGVS strings (e.g., `KRAS c.35G>A,TP53 c.742C>T`) |
| `--output OUTPUT` | Output file path |

### Optional Arguments

Same as `design` except `--genes` and `--top-n` are not available.

### Examples

```bash
# Single variant
python cli.py variant --variants "KRAS c.35G>A" --output kras_g12d.csv

# Multiple variants
python cli.py variant --variants "KRAS c.35G>A,TP53 c.742C>T,BRAF c.1799T>A" \
  --output variants.csv

# With BLAST and Ensembl source
python cli.py variant --variants "EGFR c.2573T>G" \
  --source Ensembl --blast --output egfr.csv
```

---

## `batch` — Parallel Batch Processing

Process many genes from a file with parallelism.

```bash
python cli.py batch --gene-list FILE --output-dir DIR [options]
```

### Required Arguments

| Argument | Description |
|----------|-------------|
| `--gene-list FILE` | Text file with one gene symbol per line |
| `--output-dir DIR` | Directory for output files (one per gene) |

### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--parallel N` | `4` | Number of parallel workers |

All other options from `design` are also available (`--species`, `--protocol`, `--format`, `--source`, `--blast`, `--preset`, `--json-config`).

### Examples

```bash
# Basic batch
python cli.py batch --gene-list genes.txt --output-dir ./results

# Parallel with 8 workers and BLAST
python cli.py batch --gene-list genes.txt --output-dir ./results \
  --parallel 8 --blast

# SCRINSHOT protocol batch
python cli.py batch --gene-list genes.txt --output-dir ./results \
  --protocol SCRINSHOT --species "Mus musculus"
```

---

## Supported Species

| Species | Common Name | Genome Build |
|---------|-------------|--------------|
| `Homo sapiens` | Human | GRCh38 |
| `Mus musculus` | Mouse | GRCm39 |
| `Rattus norvegicus` | Rat | mRatBN7.2 |
| `Danio rerio` | Zebrafish | GRCz11 |
| `Drosophila melanogaster` | Fruit fly | BDGP6 |
| `Gallus gallus` | Chicken | GRCg7b |
| `Sus scrofa` | Pig | Sscrofa11.1 |
| `Macaca fascicularis` | Cynomolgus macaque | Macaca_fascicularis_6.0 |
| `Caenorhabditis elegans` | Nematode | WBcel235 |
| `Xenopus tropicalis` | Frog | UCB_Xtro_10.0 |

---

## Exit Codes

| Code | Meaning |
|------|---------|
| 0 | Success |
| 1 | Error (missing arguments, gene not found, network error, etc.) |

## JSON Config Format

The `--json-config` option accepts a JSON file with any subset of restraint parameters. Only the fields you include will override the preset defaults:

```json
{
  "arm_length_min": 16,
  "arm_length_max": 22,
  "tm_min": 62.0,
  "tm_max": 72.0,
  "gc_min": 0.35,
  "gc_max": 0.65,
  "top_n_per_gene": 10,
  "weights": {
    "tm_balance": 0.25,
    "gc_content": 0.20,
    "junction_quality": 0.20,
    "specificity": 0.25,
    "structure": 0.10
  }
}
```

See [Custom Presets](presets.md) for the full list of tunable parameters.
