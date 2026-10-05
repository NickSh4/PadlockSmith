# KOD Protocol QC Report — Esophageal Panel
**Date:** 2026-04-07
**Panel:** Esophageal_Panel_Redesigned.csv (72 probes across 8 genes: TP53, CHEK2, EP300, CTNND1, PPM1D, NOTCH1, NOTCH2, FAT1, CUL3)
**Protocol:** KOD Ligase (HybISS SOP v2)
**Reference restraints:** `presets/default_presets/kod_sop_default.json`

---

## Executive Summary

| Category | Count |
|----------|-------|
| Total probes | 72 |
| **Hard errors** (structural — would prevent correct ligation) | **0** |
| Warnings only (thermodynamic) | 72 |
| Fully clean | 0 |

**The good news:** No probe has a hard structural error. Every probe has the correct arm lengths (19–20 nt), correct rN complement, correct lbar (20 nt) and backbone (20 nt), correct `/5Phos/` IDT prefix, correct arm5+lbar+backbone+arm3 assembly order, and correct total probe length (80 nt).

**The concern:** All 72 probes fall below the KOD SOP Tm target range (65–75°C). This is a systematic property of the target sequences, not a design error — the mutation sites in these cancer genes often sit in AT-rich or sequence-constrained regions where it is difficult to achieve a 65°C arm Tm with ≤20 nt arms. These are biological constraints, not probe design mistakes.

---

## What Was Checked

For each probe, the following KOD SOP restraints were validated against `kod_sop_default.json`:

| Parameter | SOP Value | Check |
|-----------|-----------|-------|
| Arm length (each) | 15–20 nt | ✅ All pass |
| Arm length delta | ≤ 2 nt | ✅ All pass |
| Lbar length | 20 nt | ✅ All pass |
| Backbone length | 20 nt | ✅ All pass |
| Total probe length | 75–100 nt | ✅ All pass (all = 80 nt) |
| IDT format | `/5Phos/` + core + ` rN` | ✅ All pass |
| IDT assembly order | arm5 + lbar + backbone + arm3 | ✅ All pass |
| rN identity | complement of mRNA variant base | ✅ All pass |
| Arm Tm (each) | 65–75°C | ⚠️ 72/72 below range |
| Tm imbalance \|ΔTm\| | ≤ 3°C | ⚠️ 42/72 exceed |
| Arm GC content | 40–60% | ⚠️ 48/72 have ≥1 arm out of range |
| Homopolymer run | ≤ 5 nt | ⚠️ 2/72 exceed |
| Junction −1 base | Purine preferred | ⚠️ 28/72 pyrimidine |

---

## Issue Breakdown by Type

### 1. Arm Tm Below 65°C (affects all 72 probes)

All probes have at least one arm with a calculated Tm below the 65°C minimum. This is the most widespread issue. It is a **biological constraint** of these mutation sites — many of the target loci are AT-rich, and the 19–20 nt arms available near the SNV position cannot reach 65°C without violating the arm length limit.

Calculated Tm range across all arms: **40.3°C – 72.3°C** (SOP target: 65–75°C).

The probes most likely to work despite low Tm are those where **both arms are in the 55–65°C range with balanced ΔTm**. The highest-risk probes are:

| Probe | 5' Tm | 3' Tm | ΔTm | Risk |
|-------|-------|-------|-----|------|
| FAT1mt9729 / FAT1ref9729 | 40.3°C | 45.2°C | 4.9°C | HIGH — both arms very low |
| FAT1mt5405 / FAT1ref5405 | 41.8°C | 56.7°C | 14.9°C | HIGH — severe imbalance |
| PPM1Dmt0713 / PPM1Dref0713 | 42.0°C | 58.5°C | 16.5°C | HIGH — worst imbalance |
| CHEK2mt2950 / CHEK2ref2950 | 52.8°C | 45.2°C | 7.6°C | MODERATE |
| CHEK2mt1030 / CHEK2ref1030 | 55.3°C | 46.8°C | 8.5°C | MODERATE |

**Practical note:** In published HybISS experiments, probes with arm Tm of 55–65°C often still work when ligation is performed at a temperature matched to the actual Tm. If your protocol uses a fixed 65°C ligation temperature, the low-Tm probes (especially FAT1mt9729, FAT1mt5405, PPM1D 0713) may underperform.

### 2. Tm Imbalance >3°C (42/72 probes)

The KOD SOP requires |Tm5′ − Tm3′| ≤ 3°C to ensure both arms hybridise with equal efficiency. 42 probes exceed this — meaning one arm is significantly more stable than the other, which can reduce ligation efficiency because the probe is more likely to circularise with one arm not yet fully hybridised.

The five worst offenders are PPM1D 0713 (ΔTm = 16.5°C) and FAT1 5405 (ΔTm = 14.9°C). For these, consider checking whether shifting the probe window by 1–2 nt in either direction could reduce the imbalance.

### 3. GC Content Out of Range (48/72 probes have ≥1 arm outside 40–60%)

Two patterns emerge:

**Too high (>60% GC):** Mostly NOTCH1 probes targeting GC-rich exons. The worst is TP53mt8461 / TP53ref8461 with a 3' arm at 90% GC (`GCGGGTGCCGGGCGGGGGTG`). This arm has a 5× G homopolymer run and likely forms secondary structures.

**Too low (<40% GC):** FAT1 targets in AT-rich regions. The worst are FAT1mt9729 / FAT1ref9729 with 5' arm at 21% GC, and FAT1mt5405 / FAT1ref5405 also at 21% GC. Low GC arms will have poor hybridisation kinetics.

### 4. Homopolymer Runs >5 (2 probes)

Only NOTCH2mt0558 and NOTCH2ref0558 have a homopolymer run exceeding the limit — a 6× T run in their 3' arm (`CTGGGACTCTGCTTTTTTCT`). Long T-runs can form hairpins or cause polymerase slippage during synthesis. Consider whether an alternative window is available.

### 5. Pyrimidine at Junction −1 Position (28/72 probes)

KOD ligase prefers a purine (A or G) at the last base of the 3' arm immediately before the discriminatory rN. 28 probes have a pyrimidine (T or C) at this position. Per the SOP preset, this is a soft preference ("prefer", not "enforce"), so it is scored down but does not disqualify a probe. For the most critical variant-discrimination probes (e.g., TP53 hotspots), a purine at −1 is advisable.

---

## Structurally Correct Elements (Verified)

These aspects of the design are correct and should not be changed:

**rN assignment** — All 72 rN bases are correctly assigned as the Watson-Crick RNA complement of the mRNA base at the variant site:
- mRNA A → rU ✅
- mRNA T/U → rA ✅
- mRNA G → rC ✅
- mRNA C → rG ✅

**Probe assembly order** — All IDT sequences follow the correct KOD format:
`/5Phos/ [arm5] [lbar] [backbone] [arm3] [rN]`

**Lbar and backbone** — All lbars are 20 nt, all backbones (AP2 = `CTGATTCCTTTGACTCACAT`) are 20 nt.

**IDT order type** — Correctly specified as "Ultramer RNA Oligo" for all probes (appropriate for sequences with an RNA rN base and total length ~80 nt).

---

## Recommendations

1. **For the experiment:** Use a hybridisation and ligation temperature tuned to the actual arm Tm of your probes (≈55–60°C for most, rather than the SOP's 65°C) to maximise ligation efficiency. This is a known adaptation when designing probes for AT-rich or sequence-constrained targets.

2. **Highest-priority probes to re-examine:** PPM1D 0713 (ΔTm 16.5°C), FAT1 5405 and FAT1 9729 (very low Tm + large imbalance). For these, try shifting the probe window by ±2 nt to see if a better-balanced sequence is available.

3. **TP53 8461 (90% GC 3' arm):** The 3' arm `GCGGGTGCCGGGCGGGGGTG` has extreme GC content and likely hairpin-forming potential. If this probe is important, this window may need to be reconsidered or a locked nucleic acid (LNA) or PNA modification explored.

4. **NOTCH2 0558 (poly-T):** The 6× T homopolymer in the 3' arm may cause synthesis issues or secondary structure. If a nearby window can be used, it's worth redesigning.

5. **No action needed on rN, assembly order, or IDT format** — these are all correct.
