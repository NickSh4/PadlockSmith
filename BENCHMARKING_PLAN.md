# Benchmarking Plan

**Goal:** Generate the Results section for a BMC Bioinformatics Software Article submission.

This plan covers three tiers of validation: computational comparison against existing tools, performance/scaling benchmarks, and (optionally) wet-lab validation. Tiers 1–2 are sufficient for a Software Article; Tier 3 strengthens the paper considerably but is not strictly required.

---

## Tier 1 — Tool Comparison (the core of the Results section)

### Comparable Tools

| Tool | Source | Status | What it does |
|------|--------|--------|-------------|
| **multi_padlock_design** (Moldia) | [GitHub](https://github.com/Moldia/multi_padlock_design) | Active, Python | Multiplexed padlock design for HybISS. Arms 15 nt, Tm 65–75 °C, uses ClustalW + BLAST+. Human + mouse only. |
| **ProbeMaker** | [SourceForge](https://probemaker.sourceforge.net/) | Unmaintained (2008), Java | General oligo probe framework. GUI-based, no CLI batch mode. |
| **AutoPLP** | [ACS Inf. Dis. 2023](https://pubs.acs.org/doi/abs/10.1021/acsinfecdis.2c00436) | Published, Python | Pathogen-focused. 3-module pipeline with conservation analysis, Tm/GC/structure filtering, BLAST cross-hybridization check. |

### Head-to-Head: Padlock Designer vs multi_padlock_design

This is the primary comparison because multi_padlock_design is the tool most HybISS labs actually use (Nilsson lab, Stockholm University).

**Benchmark gene panel (10 genes):**

| Gene | Rationale |
|------|-----------|
| KRAS | Oncogene, heavily validated in ISS literature |
| TP53 | Tumor suppressor, complex transcript structure |
| EGFR | Large gene, many isoforms |
| ACTB | Housekeeping gene, high expression (positive control) |
| GAPDH | Housekeeping, should be easy to design |
| MYC | Short mRNA, limited design space |
| SOX2 | Stem cell marker, used in spatial studies |
| EPCAM | Epithelial marker, commonly targeted in tissue |
| VIM | Mesenchymal marker |
| CD44 | High isoform complexity |

**Metrics to compare:**

| Metric | How to measure | Why it matters |
|--------|---------------|----------------|
| **Probes generated** | Count of passing candidates per gene | More candidates = more design flexibility |
| **Tm range** | Mean, SD, min, max of arm Tms | Tighter Tm = better multiplexing (all probes ligate at same temperature) |
| **Tm balance** | Mean |Tm5′ – Tm3′| per probe | Lower delta = more balanced hybridization |
| **GC content** | Mean, SD of arm GC fractions | Should cluster near 0.50 |
| **Off-target hits** | BLAST hits to non-target genes | Fewer = more specific |
| **Run time** | Wall clock seconds for 10-gene panel | User experience |
| **Species support** | Number of species | multi_padlock_design: 2 (human, mouse). Ours: 10 |
| **Protocol support** | Ligation protocols available | multi_padlock_design: 1 (KOD-like). Ours: 3 |
| **Variant support** | Can it design mutation-specific probes? | multi_padlock_design: No. Ours: Yes |

**Protocol:**

1. Clone multi_padlock_design from GitHub
2. Run both tools on the same 10-gene panel for human (Homo sapiens), KOD protocol
3. Use the same Tm range (65–75 °C), arm length (15–20 nt), and BLAST database
4. Collect all metrics above
5. Present as a comparison table (Table 1) and Tm distribution boxplot (Figure 2)

### Head-to-Head: Padlock Designer vs AutoPLP

AutoPLP targets pathogens, not human ISS genes, so this is a methodology comparison rather than a direct run.

**What to compare (from the AutoPLP paper):**

| Dimension | AutoPLP | Padlock Designer |
|-----------|---------|------------------|
| Target organisms | Pathogens (rabies, TB) | Any species with RefSeq/Ensembl transcripts |
| Scoring | Filter-based (pass/fail) | Composite scoring (ranked, 6 sub-scores) |
| Variant handling | Conservation-based (consensus from alignment) | HGVS-based (specific known mutations) |
| Input | Multiple sequence alignment | Gene symbols or HGVS strings |
| Batch mode | Yes (within gene families) | Yes (parallel workers) |
| GUI | No | Yes (Tkinter wizard) |

Present as a feature comparison table (Table 2). No need to run AutoPLP — cite their published Tm results and compare methodology.

### Head-to-Head: Padlock Designer vs ProbeMaker

ProbeMaker is the only previously published tool in a bioinformatics journal. Compare features and note that it:
- Has not been updated since 2008
- Requires Java runtime
- No batch mode, no variant support, no composite scoring
- Limited to the species databases available at time of release

This is a brief paragraph in the Discussion, not a full benchmark.

---

## Tier 2 — Performance & Scaling Benchmarks

These demonstrate the tool can handle realistic workloads.

### Experiment 2A: Scaling with Gene Count

Run the pipeline for increasing gene panel sizes and measure wall clock time and peak memory.

| Panel size | Genes | Expected time |
|-----------|-------|---------------|
| 1 gene | KRAS | Baseline |
| 5 genes | KRAS, TP53, EGFR, ACTB, GAPDH | ~5× baseline |
| 10 genes | Full benchmark panel | ~10× baseline |
| 50 genes | Top 50 HybISS markers | Practical workload |
| 100 genes | Spatial transcriptomics panel | Stress test |
| 500 genes | Whole-transcriptome panel | Scaling limit |

**Metrics:** Wall clock time (seconds), peak RSS memory (MB), probes generated.

**Presentation:** Log-log scaling plot (Figure 3a) showing linear or sub-linear scaling.

### Experiment 2B: Parallel Speedup

Run the 100-gene panel with different `--parallel` worker counts.

| Workers | Expected speedup |
|---------|-----------------|
| 1 | Baseline |
| 2 | ~2× |
| 4 | ~4× |
| 8 | Near-linear or diminishing returns |

**Presentation:** Speedup curve (Figure 3b).

### Experiment 2C: Protocol Comparison

Run the 10-gene panel with all three protocols and compare:
- Number of passing candidates (SCRINSHOT typically generates more because no rN constraint)
- Tm distribution differences
- Run time differences

**Presentation:** Grouped bar chart (Figure 4).

### How to Run (Script)

```bash
#!/usr/bin/env bash
# benchmarks/run_benchmarks.sh

GENES_1="KRAS"
GENES_5="KRAS,TP53,EGFR,ACTB,GAPDH"
GENES_10="KRAS,TP53,EGFR,ACTB,GAPDH,MYC,SOX2,EPCAM,VIM,CD44"

OUTPUT_DIR="benchmarks/results"
mkdir -p "$OUTPUT_DIR"

# Experiment 2A: Scaling
for size in 1 5 10; do
    GENES_VAR="GENES_${size}"
    /usr/bin/time -v python cli.py design \
        --genes "${!GENES_VAR}" \
        --output "$OUTPUT_DIR/scale_${size}.csv" \
        2> "$OUTPUT_DIR/scale_${size}_time.txt"
done

# Experiment 2B: Parallel speedup (100 genes)
for workers in 1 2 4 8; do
    /usr/bin/time -v python cli.py batch \
        --gene-list benchmarks/genes_100.txt \
        --output-dir "$OUTPUT_DIR/parallel_${workers}/" \
        --parallel $workers \
        2> "$OUTPUT_DIR/parallel_${workers}_time.txt"
done

# Experiment 2C: Protocol comparison
for protocol in KOD T4RNL2 SCRINSHOT; do
    /usr/bin/time -v python cli.py design \
        --genes "$GENES_10" \
        --protocol $protocol \
        --output "$OUTPUT_DIR/protocol_${protocol}.csv" \
        2> "$OUTPUT_DIR/protocol_${protocol}_time.txt"
done
```

---

## Tier 3 — Wet-Lab Validation (Optional but High-Impact)

This is the highest-value evidence for reviewers. Even a small validation dramatically strengthens the paper.

### Minimum Viable Validation

**What you need:** 3–5 probes designed by the tool that have been experimentally tested in a HybISS, SCRINSHOT, or related experiment.

**How to present:**

| Gene | Protocol | Probe Rank | Ligation? | RCA Signal? | Notes |
|------|----------|-----------|-----------|-------------|-------|
| ACTB | KOD | #1 | Yes | Strong | Housekeeping control |
| KRAS | KOD | #1 | Yes | Moderate | Oncogene target |
| TP53 | KOD | #2 | Yes | Strong | Rank #1 had hairpin issue |

Even a single sentence in the Results — "Probes designed by our tool were successfully used in a HybISS experiment on human brain tissue sections, detecting N target genes with signal-to-noise ratios comparable to manually designed probes" — adds significant weight.

### Ideal Validation (if time/resources permit)

1. Design probes for 10–20 genes using Padlock Designer (top-ranked probes)
2. Also design probes for the same genes using multi_padlock_design
3. Test both sets in the same tissue
4. Compare: detection rate, signal intensity, off-target background
5. Present as a comparison figure with representative microscopy images

### Alternative: Retrospective Validation

If you or your lab have already run HybISS/SCRINSHOT experiments with manually designed probes:

1. Take the target genes from a past experiment
2. Run Padlock Designer on them
3. Compare: did the tool's top-ranked probe match the manually chosen probe? How did the scores compare?
4. Present as a concordance analysis: "Of N probes manually designed by experienced researchers, Padlock Designer's rank-1 probe matched the experimentally validated probe in X/N cases (Y%)"

This requires no new wet-lab work — just running the tool against your existing data.

---

## Figure Plan

| Figure | Content | Type |
|--------|---------|------|
| Fig. 1 | Architecture/pipeline overview | Diagram (existing `architecture.svg`) |
| Fig. 2 | Tm distribution: Padlock Designer vs multi_padlock_design | Boxplot |
| Fig. 3a | Scaling: run time vs gene count | Log-log line plot |
| Fig. 3b | Parallel speedup curve | Line plot |
| Fig. 4 | Protocol comparison: candidates per gene × protocol | Grouped bar chart |
| Fig. S1 | Score component distributions | Violin plots (supplementary) |
| Fig. S2 | GUI screenshot | Screenshot (supplementary) |

---

## Table Plan

| Table | Content |
|-------|---------|
| Table 1 | Head-to-head comparison: Padlock Designer vs multi_padlock_design (10-gene panel metrics) |
| Table 2 | Feature comparison: Padlock Designer vs AutoPLP vs ProbeMaker |
| Table 3 | Performance benchmarks (gene count scaling, memory, parallel speedup) |
| Table S1 | All benchmark probe sequences and scores (supplementary) |

---

## Timeline

| Task | Effort | Dependency |
|------|--------|-----------|
| Clone & set up multi_padlock_design | 2 hours | None |
| Run Tier 1 comparison (10 genes, both tools) | 4 hours | Tool setup |
| Run Tier 2A scaling benchmarks | 2 hours | None |
| Run Tier 2B parallel benchmarks | 1 hour | Gene list |
| Run Tier 2C protocol comparison | 1 hour | None |
| Generate figures (Python/matplotlib) | 4 hours | All benchmark data |
| Write Results section draft | 1 day | All figures/tables |
| (Optional) Tier 3 retrospective validation | 2 hours | Past experiment data |
| (Optional) Tier 3 wet-lab validation | 1–2 weeks | Lab access |
| **Total (Tiers 1–2)** | **~3 days** | |

---

## What I Can Build Now

I can create the benchmark harness script (`benchmarks/run_benchmarks.sh`) and the figure-generation Python script (`benchmarks/plot_benchmarks.py`) so that once you run the benchmarks, the figures are auto-generated. I can also create the 50-gene and 100-gene lists from commonly used spatial transcriptomics marker panels.

The one thing that requires your input is:

1. **Do you have access to multi_padlock_design?** If so, I can write a wrapper script that runs both tools and collects the comparison data automatically.
2. **Do you have past HybISS/SCRINSHOT experiment data?** If so, the retrospective validation (Tier 3) is the fastest way to add wet-lab evidence without doing new experiments.
