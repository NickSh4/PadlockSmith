# Benchmarks

Publication benchmarks for Padlock Probe Designer. Three tiers of validation.

## Quick Start

```bash
# Install extra deps
pip install matplotlib numpy

# Run all benchmarks (Tier 1 + Tier 2)
python benchmarks/run_benchmarks.py --tier all

# Generate figures
python benchmarks/plot_benchmarks.py
```

## Tier 1: Tool Comparison

Head-to-head against [multi_padlock_design](https://github.com/Moldia/multi_padlock_design) on a 10-gene panel.

### Setup

1. Clone multi_padlock_design:
   ```bash
   git clone https://github.com/Moldia/multi_padlock_design.git /path/to/mpd
   ```

2. Install its dependencies (BLAST+, ClustalW, numpy) and configure `config.py`

3. Run the comparison:
   ```bash
   python benchmarks/run_benchmarks.py --tier 1 --mpd-path /path/to/mpd
   ```

### Manual Mode

If multi_padlock_design can't be run automatically (it's GUI-based):

1. Open multi_padlock_design and design probes for the genes in `gene_lists/panel_10.txt`
2. Use the same parameters: arm length 15–20, Tm 65–75 °C, human
3. Save the output to `benchmarks/results/tier1/mpd_output/`
4. Re-run the benchmark — it will pick up the existing results:
   ```bash
   python benchmarks/run_benchmarks.py --tier 1 --mpd-path /path/to/mpd
   ```

## Tier 2: Performance & Scaling

Runs automatically — no external tools needed.

```bash
python benchmarks/run_benchmarks.py --tier 2
```

This runs three experiments:

- **2A: Scaling** — 1, 5, 10, 50, 100 genes (measures wall time and memory)
- **2B: Parallel speedup** — 1, 2, 4, 8 workers on 50-gene panel
- **2C: Protocol comparison** — KOD vs T4RNL2 vs SCRINSHOT on 10-gene panel

## Tier 3: Retrospective Validation

Compares tool output against your experimentally validated probes.

### Setup

1. Copy the template and fill in your validated probes:
   ```bash
   cp benchmarks/validated_probes_template.csv benchmarks/validated_probes.csv
   ```

2. Edit `validated_probes.csv` — one row per validated probe:
   ```csv
   gene_symbol,arm5,arm3,protocol,experiment,signal_quality,notes
   ACTB,GCATGTAGCCATGAGCG,TAGCTGATCGATCGATC,KOD,HybISS_brain_2025,strong,housekeeping control
   KRAS,ATCGATCGATCGATCGA,CGATCGATCGATCGATC,KOD,HybISS_brain_2025,moderate,oncogene
   ```

   Columns:
   - `gene_symbol` — Gene name (must match what NCBI/Ensembl returns)
   - `arm5` — 5' arm DNA sequence from your validated probe
   - `arm3` — 3' arm DNA sequence from your validated probe
   - `protocol` — KOD, T4RNL2, or SCRINSHOT
   - `experiment` — Name/ID of the experiment where this probe was tested
   - `signal_quality` — strong, moderate, or weak
   - `notes` — Free text

3. Run the validation:
   ```bash
   python benchmarks/retrospective_validation.py \
       --validated-probes benchmarks/validated_probes.csv
   ```

The script will design probes for each gene and report:
- Exact match rate (tool's rank #1 = your validated probe)
- Top-5 / Top-10 concordance
- Per-gene sequence similarity
- Suggested manuscript text

## Gene Lists

| File | Genes | Use |
|------|-------|-----|
| `panel_10.txt` | 10 | Core benchmark panel (oncogenes + housekeeping + markers) |
| `panel_50.txt` | 50 | Spatial transcriptomics cell-type panel (brain + immune + stroma) |
| `panel_100.txt` | 100 | Stress test (markers + stem cell + signaling + proliferation) |

## Output

```
benchmarks/
├── results/              # JSON results from benchmark runs
│   ├── tier1_results.json
│   ├── tier2_results.json
│   ├── all_results.json
│   └── retrospective.json
└── figures/              # Publication-ready figures
    ├── fig2_tm_comparison.pdf
    ├── fig3a_scaling.pdf
    ├── fig3b_parallel.pdf
    ├── fig4_protocols.pdf
    ├── fig5_retrospective.pdf
    └── table_features.tex
```

## Figures Generated

| Figure | Description | Manuscript use |
|--------|-------------|----------------|
| `fig2_tm_comparison` | Tm boxplot: PD vs multi_padlock_design | Figure 2 |
| `fig3a_scaling` | Run time vs gene count | Figure 3a |
| `fig3b_parallel` | Parallel speedup curve | Figure 3b |
| `fig4_protocols` | Candidates and Tm by protocol | Figure 4 |
| `fig5_retrospective` | Concordance + per-gene similarity | Figure 5 |
| `table_features.tex` | Feature comparison table (LaTeX) | Table 2 |
