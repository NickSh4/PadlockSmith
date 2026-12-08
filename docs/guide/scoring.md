# Scoring & Quality Control

Padlock Probe Designer uses a composite scoring system to rank probe candidates. Rather than selecting the first probe that passes all filters, every candidate is scored on six criteria and ranked by weighted composite score.

## Scoring Pipeline

```
Candidate → Filter (hard rejects) → Score (6 sub-scores) → Rank → Top-N selection
```

### Hard Filters (Pass/Fail)

Before scoring, candidates must pass these hard filters:

| Filter | Condition | Rejection |
|--------|-----------|-----------|
| Arm length | Each arm within `[arm_length_min, arm_length_max]` | Rejected |
| Arm length delta | `|len(arm5) - len(arm3)| ≤ arm_length_delta_max` | Rejected |
| GC content | Each arm within `[gc_min, gc_max]` | Warning (error in strict mode) |
| Homopolymer | Each arm ≤ `homopolymer_max` | Warning (error in strict mode) |
| Tm range | Each arm within `[tm_min, tm_max]` | Warning (error in strict mode) |
| Tm delta | `|Tm(arm5) - Tm(arm3)| ≤ tm_delta_max` | Warning (error in strict mode) |

In **strict mode** (`--strict`), warnings become hard rejections.

## Sub-Scores

Each sub-score is normalized to [0, 1] where 1.0 is optimal.

### 1. Tm Balance (`tm_balance`)

Measures how well-matched the two arm melting temperatures are and how centered they are within the allowed range.

- **Delta component (70% weight):** `1.0 - |Tm5 - Tm3| / tm_delta_max`
- **Centering component (30% weight):** `1.0 - |avg_Tm - mid_range| / half_range`

A score of 1.0 means both arms have identical Tms at the center of the allowed range.

### 2. GC Content (`gc_content`)

Measures how close the average arm GC content is to the center of the allowed range.

`score = 1.0 - |avg_GC - mid_range| / half_range`

A score of 1.0 means GC content is exactly at the midpoint (typically 50%).

### 3. Junction Quality (`junction_quality`)

Protocol-specific junction scoring:

- **KOD/T4RNL2:** Checks if the -1 base (last base of 3' arm) is a purine. Purine → 1.0 (preferred), pyrimidine → 0.5 (neutral).
- **SCRINSHOT:** Classifies the junction dinucleotide. Preferred → 1.0, neutral → 0.5, non-preferred → 0.0.

### 4. Specificity (`specificity`)

Combines k-mer uniqueness and BLAST off-target results:

- **K-mer penalty:** If k-mer check fails, penalizes based on total hit count relative to `kmer_max_hits`
- **BLAST penalty:** If BLAST check fails, penalizes based on number of off-target hits (scaled to 10)
- **Unknown:** If no QC was run, returns 0.5 (neutral)

A score of 1.0 means no off-target hits detected.

### 5. Secondary Structure (`structure`)

Evaluates hairpin formation risk:

- **No hairpin:** 1.0
- **Weak hairpin (ΔG above threshold):** 1.0
- **Strong hairpin (ΔG below threshold):** Scaled from 1.0 to 0.0 based on severity
- **Unknown:** 0.5

### 6. mRNA Accessibility (`accessibility`)

Estimates how accessible the probe binding site is on the target mRNA, considering local secondary structure at the junction position.

- **Accessible region:** 1.0
- **Structured region:** Lower score
- **Unknown / unavailable:** 0.5

## Composite Score

The final score is a weighted sum:

```
total = w₁·tm_balance + w₂·gc_content + w₃·junction_quality
      + w₄·specificity + w₅·structure + w₆·accessibility
```

### Default Weights

| Sub-score | Weight |
|-----------|--------|
| `tm_balance` | 0.30 |
| `junction_quality` | 0.25 |
| `specificity` | 0.20 |
| `gc_content` | 0.15 |
| `structure` | 0.10 |
| `accessibility` | 0.00 |

Weights are configurable via preset JSON or `--json-config`. They do not need to sum to 1.0, but it's conventional.

## Ranking

After scoring, candidates are sorted by:

1. **Error count** (ascending) — candidates with QC errors sort last
2. **Composite score** (descending) — best score first
3. **Tm delta** (ascending) — tiebreaker favoring balanced Tms

The top N candidates per gene are returned (default N=5, configurable with `--top-n`).

## Quality Control Modules

### K-mer Uniqueness

Before scoring, a k-mer index is built from all target transcripts. Each probe arm is checked against this index:

- K-mer size: 15 (configurable)
- Max hits threshold: 3 (configurable)
- Arms with too many k-mer hits across different genes are flagged

This is a fast prefilter that catches obvious off-target problems without requiring BLAST.

### BLAST Specificity

When `--blast` is enabled, each probe's whole binding site (5′ arm, rN, 3′ arm) is BLASTed
against the RefSeq mRNA database as one query:

- Identity threshold: 85%
- Minimum aligned length: 15 nt
- A hit to another gene is flagged only if it covers at least 10 nt of **both** arms
  (`blast_min_arm_overlap`): a padlock circularises only where both arms bind

On 21 real GAPDH, EGFR and KRAS sites, BLASTing each 15-nt arm on its own failed 12 of them
on exact matches to one arm, and missed any match with a single mismatch. The whole-site
check failed 4 of them, one being the GAPDHS paralog (92% over 26 nt).

BLAST QC is slower but more thorough than k-mer filtering. Both checks contribute to the specificity sub-score.

### Hairpin Structure

Probe sequences are checked for self-complementary hairpin formation:

- Estimated using a simplified nearest-neighbor approach
- Default ΔG threshold: -5.0 kcal/mol
- Probes with strong hairpins score lower on the structure sub-score

### Melting Temperature

Tm is calculated using the nearest-neighbor method:

- **Sugimoto (1995)**: RNA/DNA hybrid parameters for KOD and T4RNL2 arms
- **Allawi & SantaLucia (1997)**: DNA/DNA parameters (Biopython `DNA_NN3`) for SCRINSHOT arms
- **Owczarzy (2008)**: Mg²⁺ salt correction
- **SantaLucia (1998)**: unified parameters for the quick buffer-free estimate (`calc_tm`)

Default conditions: 50 mM NaCl, 200 nM oligo concentration, following the standard SOP.
