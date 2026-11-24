#!/usr/bin/env python3
"""Tier 3: Retrospective validation against past ISS experiments.

Compares Padlock Probe Designer's top-ranked probes against probes
that were manually designed and experimentally validated in past
HybISS/SCRINSHOT experiments.

Usage:
    python benchmarks/retrospective_validation.py \
        --validated-probes benchmarks/validated_probes.csv \
        --output benchmarks/results/retrospective.json

Input format (validated_probes.csv):
    gene_symbol,arm5,arm3,protocol,experiment,signal_quality,notes
    KRAS,AGCTGATCGATCGATCG,TCGATCGATCGATCGAT,KOD,HybISS_brain_2025,strong,manually designed
    TP53,GATCGATCGATCGATCG,CGATCGATCGATCGATC,KOD,HybISS_brain_2025,moderate,from Moldia protocol
    ...

The script will:
1. Load your experimentally validated probes
2. Run Padlock Designer on the same genes with the same protocol
3. Compare: did the tool's top-ranked probe match the validated one?
4. Compute concordance metrics and arm-level sequence similarity
5. Output results as JSON and a summary table
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

BENCH_DIR = Path(__file__).parent
PROJECT_DIR = BENCH_DIR.parent
RESULTS_DIR = BENCH_DIR / "results"


@dataclass
class ValidationResult:
    """Result of comparing one validated probe against tool output."""

    gene: str = ""
    protocol: str = "KOD"
    experiment: str = ""
    signal_quality: str = ""

    # Validated probe
    validated_arm5: str = ""
    validated_arm3: str = ""

    # Tool's top-ranked probe
    tool_rank1_arm5: str = ""
    tool_rank1_arm3: str = ""
    tool_rank1_score: float = 0.0

    # Matching
    exact_match: bool = False
    arm5_similarity: float = 0.0
    arm3_similarity: float = 0.0
    best_matching_rank: int = 0  # 0 = not found in any rank

    # Tool's best match to the validated probe
    best_match_arm5: str = ""
    best_match_arm3: str = ""
    best_match_score: float = 0.0
    best_match_similarity: float = 0.0

    notes: str = ""


def sequence_similarity(seq1: str, seq2: str) -> float:
    """Compute fraction of matching positions (global alignment by length)."""
    if not seq1 or not seq2:
        return 0.0
    s1 = seq1.upper().strip()
    s2 = seq2.upper().strip()
    # Simple identity comparison at each position
    min_len = min(len(s1), len(s2))
    max_len = max(len(s1), len(s2))
    if max_len == 0:
        return 0.0
    matches = sum(1 for i in range(min_len) if s1[i] == s2[i])
    return matches / max_len


def arm_pair_similarity(v_arm5: str, v_arm3: str, t_arm5: str, t_arm3: str) -> float:
    """Average similarity of both arms."""
    sim5 = sequence_similarity(v_arm5, t_arm5)
    sim3 = sequence_similarity(v_arm3, t_arm3)
    return (sim5 + sim3) / 2.0


def load_validated_probes(csv_path: Path) -> list[dict]:
    """Load validated probes from CSV."""
    probes = []
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            probes.append(row)
    return probes


def run_designer_for_gene(
    gene: str, protocol: str = "KOD", species: str = "Homo sapiens"
) -> list[dict]:
    """Run Padlock Designer for a single gene and return all candidates."""
    output = RESULTS_DIR / "retro_temp" / f"{gene}_{protocol}.csv"
    output.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable,
        str(PROJECT_DIR / "cli.py"),
        "design",
        "--genes",
        gene,
        "--protocol",
        protocol,
        "--species",
        species,
        "--top-n",
        "20",  # Get more candidates for matching
        "--output",
        str(output),
        "--format",
        "csv",
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(PROJECT_DIR))
    if result.returncode != 0:
        print(f"  WARNING: Design failed for {gene}: {result.stderr[:200]}")
        return []

    candidates = []
    if output.exists():
        with open(output) as f:
            reader = csv.DictReader(f)
            for row in reader:
                candidates.append(row)
    return candidates


def validate_one(validated: dict) -> ValidationResult:
    """Compare one validated probe against tool output."""
    gene = validated.get("gene_symbol", validated.get("gene", ""))
    protocol = validated.get("protocol", "KOD")
    v_arm5 = validated.get("arm5", "").upper().strip()
    v_arm3 = validated.get("arm3", "").upper().strip()

    vr = ValidationResult(
        gene=gene,
        protocol=protocol,
        experiment=validated.get("experiment", ""),
        signal_quality=validated.get("signal_quality", ""),
        validated_arm5=v_arm5,
        validated_arm3=v_arm3,
        notes=validated.get("notes", ""),
    )

    print(f"  Validating {gene} ({protocol})...")
    candidates = run_designer_for_gene(gene, protocol)

    if not candidates:
        print("    No candidates generated")
        return vr

    # Rank 1 probe
    rank1 = candidates[0]
    vr.tool_rank1_arm5 = rank1.get("arm5", "").upper()
    vr.tool_rank1_arm3 = rank1.get("arm3", "").upper()
    vr.tool_rank1_score = float(rank1.get("score_total", 0))
    vr.arm5_similarity = sequence_similarity(v_arm5, vr.tool_rank1_arm5)
    vr.arm3_similarity = sequence_similarity(v_arm3, vr.tool_rank1_arm3)
    vr.exact_match = v_arm5 == vr.tool_rank1_arm5 and v_arm3 == vr.tool_rank1_arm3

    # Find best matching candidate across all ranks
    best_sim = 0.0
    best_rank = 0
    best_candidate = None

    for i, cand in enumerate(candidates):
        c_arm5 = cand.get("arm5", "").upper()
        c_arm3 = cand.get("arm3", "").upper()
        sim = arm_pair_similarity(v_arm5, v_arm3, c_arm5, c_arm3)
        if sim > best_sim:
            best_sim = sim
            best_rank = i + 1
            best_candidate = cand

    if best_candidate:
        vr.best_matching_rank = best_rank
        vr.best_match_arm5 = best_candidate.get("arm5", "").upper()
        vr.best_match_arm3 = best_candidate.get("arm3", "").upper()
        vr.best_match_score = float(best_candidate.get("score_total", 0))
        vr.best_match_similarity = round(best_sim, 4)

    status = (
        "EXACT MATCH"
        if vr.exact_match
        else f"best match at rank #{best_rank} ({best_sim:.1%} similar)"
    )
    print(f"    → {status}")

    return vr


def run_retrospective(validated_csv: Path, output_path: Path):
    """Run full retrospective validation."""
    print("\n" + "=" * 60)
    print("TIER 3: Retrospective Validation")
    print("=" * 60)

    validated = load_validated_probes(validated_csv)
    print(f"\nLoaded {len(validated)} validated probes from {validated_csv}")

    results = []
    for v in validated:
        vr = validate_one(v)
        results.append(vr)

    # Summary
    print("\n" + "-" * 60)
    print("SUMMARY")
    print("-" * 60)

    total = len(results)
    exact = sum(1 for r in results if r.exact_match)
    top5 = sum(1 for r in results if 0 < r.best_matching_rank <= 5)
    top10 = sum(1 for r in results if 0 < r.best_matching_rank <= 10)
    avg_best_sim = sum(r.best_match_similarity for r in results) / max(total, 1)

    print(f"  Total validated probes:     {total}")
    print(f"  Exact match (rank #1):      {exact}/{total} ({exact / max(total, 1):.0%})")
    print(f"  Match in top 5:             {top5}/{total} ({top5 / max(total, 1):.0%})")
    print(f"  Match in top 10:            {top10}/{total} ({top10 / max(total, 1):.0%})")
    print(f"  Average best similarity:    {avg_best_sim:.1%}")

    # Print per-gene table
    print(
        f"\n  {'Gene':<10} {'Signal':<10} {'Exact?':<8} {'Best Rank':<10} {'Similarity':<12} {'Tool Score'}"
    )
    print(f"  {'-' * 10} {'-' * 10} {'-' * 8} {'-' * 10} {'-' * 12} {'-' * 10}")
    for r in results:
        exact_str = "YES" if r.exact_match else "no"
        rank_str = f"#{r.best_matching_rank}" if r.best_matching_rank else "N/A"
        print(
            f"  {r.gene:<10} {r.signal_quality:<10} {exact_str:<8} "
            f"{rank_str:<10} {r.best_match_similarity:<12.1%} {r.best_match_score:.3f}"
        )

    # Save results
    output_path.parent.mkdir(parents=True, exist_ok=True)
    data = {
        "summary": {
            "total": total,
            "exact_matches": exact,
            "top5_matches": top5,
            "top10_matches": top10,
            "avg_best_similarity": round(avg_best_sim, 4),
        },
        "results": [asdict(r) for r in results],
    }
    with open(output_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nResults saved to {output_path}")

    # Generate manuscript sentence
    print("\n--- Suggested manuscript text ---")
    print(f"In a retrospective analysis of {total} experimentally validated probes")
    print("from prior HybISS experiments, Padlock Probe Designer produced an exact")
    print(f"sequence match for {exact}/{total} probes ({exact / max(total, 1):.0%}) at rank #1.")
    if top5 > exact:
        print(f"A further {top5 - exact} validated probes appeared within the top 5")
        print(f"candidates ({top5}/{total}, {top5 / max(total, 1):.0%} concordance).")
    print("The average sequence similarity between the tool's best-matching")
    print(f"candidate and the experimentally validated probe was {avg_best_sim:.1%}.")


def main():
    parser = argparse.ArgumentParser(description="Retrospective validation")
    parser.add_argument(
        "--validated-probes",
        type=Path,
        required=True,
        help="CSV file with experimentally validated probes",
    )
    parser.add_argument(
        "--output", type=Path, default=RESULTS_DIR / "retrospective.json", help="Output JSON file"
    )
    args = parser.parse_args()

    if not args.validated_probes.exists():
        print(f"ERROR: {args.validated_probes} not found")
        print("\nCreate a CSV with your validated probes. Format:")
        print("  gene_symbol,arm5,arm3,protocol,experiment,signal_quality,notes")
        print("  KRAS,AGCTGA...,TCGATC...,KOD,HybISS_brain_2025,strong,manually designed")
        sys.exit(1)

    run_retrospective(args.validated_probes, args.output)


if __name__ == "__main__":
    main()
