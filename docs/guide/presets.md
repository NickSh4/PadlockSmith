# Custom Presets

Padlock Probe Designer uses restraints presets to define the design parameter space. Three default presets ship with the tool, one per protocol. You can customize any parameter via JSON overrides.

## Default Presets

| Preset | Protocol | File |
|--------|----------|------|
| `kod_sop_default` | KOD | `presets/default_presets/kod_sop_default.json` |
| `t4rnl2_sop_default` | T4RNL2 | `presets/default_presets/t4rnl2_sop_default.json` |
| `scrinshot_sop_default` | SCRINSHOT | `presets/default_presets/scrinshot_sop_default.json` |

When you run `--protocol KOD`, the corresponding SOP default preset is loaded automatically.

## All Tunable Parameters

### Arm Parameters

| Parameter | Type | Default (KOD) | Description |
|-----------|------|---------------|-------------|
| `arm_length_min` | int | 15 | Minimum arm length (nt) |
| `arm_length_max` | int | 20 | Maximum arm length (nt) |
| `arm_length_delta_max` | int | 2 | Maximum difference between arm lengths |
| `target_window` | int | 40 | Target window size on mRNA |

### Junction Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `junction_shift_min` | int | -3 | Minimum junction shift from window center |
| `junction_shift_max` | int | +3 | Maximum junction shift from window center |
| `junction_preferred` | list | `["AT","TA","GA","AG"]` | Preferred junction dinucleotides (SCRINSHOT) |
| `junction_neutral` | list | `["TT","CT",...]` | Neutral dinucleotides |
| `junction_nonpreferred` | list | `["CG","GT","GG","GC"]` | Non-preferred dinucleotides |
| `kod_purine_at_minus1` | str | `"prefer"` | KOD purine preference: `"prefer"`, `"enforce"`, or `"ignore"` |

### Thermodynamic Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `tm_min` | float | 65.0 | Minimum melting temperature (°C) |
| `tm_max` | float | 75.0 | Maximum melting temperature (°C) |
| `tm_delta_max` | float | 3.0 | Maximum Tm difference between arms (°C) |
| `gc_min` | float | 0.40 | Minimum GC fraction |
| `gc_max` | float | 0.60 | Maximum GC fraction |
| `homopolymer_max` | int | 5 | Maximum homopolymer run length |

### QC Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `blast_identity_threshold` | float | 85.0 | BLAST identity cutoff (%) |
| `blast_min_aligned_length` | int | 15 | Minimum BLAST alignment length (nt) |
| `blast_databases` | list | `["refseq_mrna","genome"]` | BLAST databases to search |
| `hairpin_dg_threshold` | float | -5.0 | Hairpin ΔG cutoff (kcal/mol) |
| `target_structure_dg_threshold` | float | -30.0 | Target structure ΔG cutoff |
| `kmer_size` | int | 15 | K-mer length for uniqueness check |
| `kmer_max_hits` | int | 3 | Maximum k-mer hits before flagging |

### Probe Structure Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `lbar_length` | int | 20 | L-barcode length (nt) |
| `backbone_length` | int | 20 | Backbone/anchor length (nt) |
| `total_probe_length_min` | int | 75 | Minimum total probe length |
| `total_probe_length_max` | int | 100 | Maximum total probe length |

### Scoring Weights

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `weights.tm_balance` | float | 0.30 | Weight for Tm balance sub-score |
| `weights.junction_quality` | float | 0.25 | Weight for junction quality |
| `weights.specificity` | float | 0.20 | Weight for off-target specificity |
| `weights.gc_content` | float | 0.15 | Weight for GC content |
| `weights.structure` | float | 0.10 | Weight for secondary structure |
| `weights.accessibility` | float | 0.00 | Weight for mRNA accessibility |

### Selection Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `top_n_per_gene` | int | 5 | Maximum probes to return per gene |
| `max_candidates_per_target` | int | 200 | Maximum candidates to evaluate per target |

## Overriding Parameters

### Via JSON File

Create a JSON file with only the parameters you want to change:

```json
{
  "tm_min": 60.0,
  "tm_max": 72.0,
  "arm_length_max": 22,
  "top_n_per_gene": 10
}
```

```bash
python cli.py design --genes KRAS --json-config my_params.json --output kras.csv
```

### Via GUI

The Parameters step in the GUI lets you adjust all restraints interactively using sliders and text fields. Changes are applied before the design run.

## Creating a New Preset

To create a reusable preset:

1. Copy an existing preset from `presets/default_presets/`
2. Modify the parameters
3. Save with a descriptive name (e.g., `high_stringency.json`)
4. Place in the `presets/` directory
5. Use with `--preset high_stringency`

The preset name matches the JSON filename without the extension.
