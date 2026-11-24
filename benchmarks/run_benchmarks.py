#!/usr/bin/env python3
"""Benchmark harness for Padlock Probe Designer.

Runs Tier 1 (tool comparison) and Tier 2 (performance/scaling) benchmarks.
Results are saved as JSON for downstream figure generation.

Usage:
    python benchmarks/run_benchmarks.py --tier 1      # Tool comparison only
    python benchmarks/run_benchmarks.py --tier 2      # Performance only
    python benchmarks/run_benchmarks.py --tier all     # Everything
    python benchmarks/run_benchmarks.py --tier 1 --mpd-path /path/to/multi_padlock_design
"""

from __future__ import annotations

import argparse
import csv
import json
import resource
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

BENCH_DIR = Path(__file__).parent
PROJECT_DIR = BENCH_DIR.parent
RESULTS_DIR = BENCH_DIR / "results"
GENE_LISTS_DIR = BENCH_DIR / "gene_lists"


# ── Data Classes ────────────────────────────────────────────────────────


@dataclass
class ProbeStats:
    """Aggregated statistics from a design run."""

    gene_count: int = 0
    probes_total: int = 0
    probes_per_gene_mean: float = 0.0
    tm_mean: float = 0.0
    tm_std: float = 0.0
    tm_min: float = 0.0
    tm_max: float = 0.0
    tm_delta_mean: float = 0.0
    gc_mean: float = 0.0
    gc_std: float = 0.0
    score_mean: float = 0.0
    score_std: float = 0.0
    wall_time_s: float = 0.0
    peak_memory_mb: float = 0.0


@dataclass
class BenchmarkResult:
    """Complete benchmark result."""

    tool: str = ""
    panel: str = ""
    protocol: str = "KOD"
    species: str = "Homo sapiens"
    parallel: int = 1
    stats: ProbeStats = field(default_factory=ProbeStats)
    raw_probes: list[dict] = field(default_factory=list)


# ── Utility Functions ───────────────────────────────────────────────────


def parse_padlock_csv(csv_path: Path) -> list[dict]:
    """Parse Padlock Probe Designer CSV output into a list of probe dicts."""
    probes = []
    if not csv_path.exists():
        return probes
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            probes.append(row)
    return probes


def compute_stats(probes: list[dict], wall_time: float, peak_mem: float) -> ProbeStats:
    """Compute aggregate statistics from a list of probe dicts."""
    import statistics

    stats = ProbeStats()
    stats.wall_time_s = round(wall_time, 2)
    stats.peak_memory_mb = round(peak_mem, 1)
    stats.probes_total = len(probes)

    if not probes:
        return stats

    # Collect per-gene counts
    genes = {}
    tms = []
    tm_deltas = []
    gcs = []
    scores = []

    for p in probes:
        gene = p.get("gene_symbol", p.get("gene", ""))
        genes[gene] = genes.get(gene, 0) + 1

        # Tm values — try multiple column name conventions
        tm5 = _float(p, "arm5_tm", "tm_5", "Tm_5prime")
        tm3 = _float(p, "arm3_tm", "tm_3", "Tm_3prime")
        if tm5 and tm3:
            tms.extend([tm5, tm3])
            tm_deltas.append(abs(tm5 - tm3))

        gc5 = _float(p, "arm5_gc", "gc_5", "GC_5prime")
        gc3 = _float(p, "arm3_gc", "gc_3", "GC_3prime")
        if gc5 and gc3:
            gcs.extend([gc5, gc3])

        sc = _float(p, "score_total", "total_score", "score")
        if sc is not None:
            scores.append(sc)

    stats.gene_count = len(genes)
    stats.probes_per_gene_mean = round(stats.probes_total / max(len(genes), 1), 1)

    if tms:
        stats.tm_mean = round(statistics.mean(tms), 2)
        stats.tm_std = round(statistics.stdev(tms), 2) if len(tms) > 1 else 0.0
        stats.tm_min = round(min(tms), 2)
        stats.tm_max = round(max(tms), 2)

    if tm_deltas:
        stats.tm_delta_mean = round(statistics.mean(tm_deltas), 2)

    if gcs:
        stats.gc_mean = round(statistics.mean(gcs), 4)
        stats.gc_std = round(statistics.stdev(gcs), 4) if len(gcs) > 1 else 0.0

    if scores:
        stats.score_mean = round(statistics.mean(scores), 4)
        stats.score_std = round(statistics.stdev(scores), 4) if len(scores) > 1 else 0.0

    return stats


def _float(row: dict, *keys: str) -> float | None:
    """Try multiple column names, return first valid float or None."""
    for k in keys:
        v = row.get(k)
        if v is not None and v != "":
            try:
                return float(v)
            except (ValueError, TypeError):
                pass
    return None


def get_peak_memory_mb() -> float:
    """Get peak RSS in MB (Linux/macOS)."""
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    # On Linux, ru_maxrss is in KB; on macOS it's in bytes
    if sys.platform == "darwin":
        return ru.ru_maxrss / (1024 * 1024)
    return ru.ru_maxrss / 1024


# ── Padlock Designer Runner ────────────────────────────────────────────


def run_padlock_designer(
    genes: str | None = None,
    gene_list: Path | None = None,
    output: Path | None = None,
    protocol: str = "KOD",
    species: str = "Homo sapiens",
    parallel: int = 1,
    blast: bool = False,
) -> BenchmarkResult:
    """Run Padlock Probe Designer and collect metrics."""
    if output is None:
        output = RESULTS_DIR / "pd_temp.csv"
    output.parent.mkdir(parents=True, exist_ok=True)

    cmd = [sys.executable, str(PROJECT_DIR / "cli.py")]

    if gene_list:
        cmd += [
            "batch",
            "--gene-list",
            str(gene_list),
            "--output-dir",
            str(output.parent / output.stem),
        ]
        cmd += ["--parallel", str(parallel)]
    else:
        cmd += ["design", "--genes", genes, "--output", str(output)]

    cmd += ["--protocol", protocol, "--species", species, "--format", "csv"]
    if blast:
        cmd += ["--blast"]

    print(f"  Running: {' '.join(cmd)}")

    start = time.perf_counter()
    result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(PROJECT_DIR))
    wall_time = time.perf_counter() - start
    peak_mem = get_peak_memory_mb()

    if result.returncode != 0:
        print(f"  WARNING: Exit code {result.returncode}")
        if result.stderr:
            print(f"  stderr: {result.stderr[:500]}")

    # Parse output
    if gene_list:
        # Batch mode: collect all CSVs from output dir
        batch_dir = output.parent / output.stem
        probes = []
        if batch_dir.is_dir():
            for f in batch_dir.glob("*.csv"):
                probes.extend(parse_padlock_csv(f))
    else:
        probes = parse_padlock_csv(output)

    stats = compute_stats(probes, wall_time, peak_mem)

    return BenchmarkResult(
        tool="padlock_designer",
        panel=genes or str(gene_list.name) if gene_list else "",
        protocol=protocol,
        species=species,
        parallel=parallel,
        stats=stats,
        raw_probes=probes,
    )


# ── multi_padlock_design Runner ─────────────────────────────────────────


def run_multi_padlock_design(
    gene_list: Path,
    output_dir: Path,
    mpd_path: Path,
    arm_length: int = 15,
    tm_low: float = 65.0,
    tm_high: float = 75.0,
) -> BenchmarkResult:
    """Run multi_padlock_design and collect metrics.

    NOTE: multi_padlock_design is GUI-based (probedesign.py). This function
    assumes you've either:
    (a) Modified it to accept command-line args, or
    (b) Will run it manually and point this script at the output directory.

    If running manually, set output_dir to where multi_padlock_design saves
    its results, then call this function with the results already in place.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Check if results already exist (manual run mode)
    existing_csvs = list(output_dir.glob("*.csv")) + list(output_dir.glob("*.txt"))
    if existing_csvs:
        print(f"  Found {len(existing_csvs)} existing result files in {output_dir}")
        probes = []
        for f in existing_csvs:
            probes.extend(_parse_mpd_output(f))
        stats = compute_stats(probes, 0.0, 0.0)
        return BenchmarkResult(
            tool="multi_padlock_design",
            panel=str(gene_list.name),
            stats=stats,
            raw_probes=probes,
        )

    # Attempt automated run (if probedesign.py supports CLI)
    probedesign = mpd_path / "probedesign.py"
    if not probedesign.exists():
        print(f"  ERROR: {probedesign} not found.")
        print("  Please run multi_padlock_design manually and place results in:")
        print(f"    {output_dir}")
        print("  Then re-run this benchmark.")
        return BenchmarkResult(tool="multi_padlock_design", panel=str(gene_list.name))

    # Try running — this may need adaptation based on the tool's interface
    cmd = [
        sys.executable,
        str(probedesign),
        "--input",
        str(gene_list),
        "--output",
        str(output_dir),
        "--arm_length",
        str(arm_length),
        "--tm_low",
        str(tm_low),
        "--tm_high",
        str(tm_high),
    ]

    print(f"  Attempting: {' '.join(cmd)}")
    print("  (If this fails, run multi_padlock_design manually)")

    start = time.perf_counter()
    result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(mpd_path))
    wall_time = time.perf_counter() - start
    if result.returncode != 0:
        detail = (result.stderr or result.stdout).strip()[-300:]
        print(f"  FAILED (exit {result.returncode}): {detail}")
    peak_mem = get_peak_memory_mb()

    probes = []
    for f in output_dir.glob("*.csv"):
        probes.extend(_parse_mpd_output(f))
    for f in output_dir.glob("*.txt"):
        probes.extend(_parse_mpd_output(f))

    stats = compute_stats(probes, wall_time, peak_mem)
    return BenchmarkResult(
        tool="multi_padlock_design",
        panel=str(gene_list.name),
        stats=stats,
        raw_probes=probes,
    )


def _parse_mpd_output(filepath: Path) -> list[dict]:
    """Parse multi_padlock_design output.

    Adapt this function to match the actual output format of your
    multi_padlock_design installation. Common output columns include:
    gene, arm5_seq, arm3_seq, Tm_5prime, Tm_3prime, etc.
    """
    probes = []
    try:
        with open(filepath) as f:
            # Try CSV first
            sample = f.read(2048)
            f.seek(0)
            if "," in sample or "\t" in sample:
                dialect = csv.Sniffer().sniff(sample)
                reader = csv.DictReader(f, dialect=dialect)
                for row in reader:
                    probes.append(row)
            else:
                # Tab-separated or custom format — add parsing here
                pass
    except Exception as e:
        print(f"  WARNING: Could not parse {filepath}: {e}")
    return probes


# ── Tier 1: Tool Comparison ────────────────────────────────────────────


def tier1_comparison(mpd_path: Path | None) -> list[BenchmarkResult]:
    """Run head-to-head comparison on 10-gene panel."""
    print("\n" + "=" * 60)
    print("TIER 1: Tool Comparison (10-gene panel)")
    print("=" * 60)

    results = []
    genes_10 = "KRAS,TP53,EGFR,ACTB,GAPDH,MYC,SOX2,EPCAM,VIM,CD44"

    # Run Padlock Designer
    print("\n[1/2] Running Padlock Probe Designer...")
    pd_result = run_padlock_designer(
        genes=genes_10,
        output=RESULTS_DIR / "tier1" / "padlock_designer_10.csv",
        protocol="KOD",
    )
    results.append(pd_result)
    _print_stats("Padlock Designer", pd_result.stats)

    # Run multi_padlock_design
    if mpd_path:
        print("\n[2/2] Running multi_padlock_design...")
        mpd_result = run_multi_padlock_design(
            gene_list=GENE_LISTS_DIR / "panel_10.txt",
            output_dir=RESULTS_DIR / "tier1" / "mpd_output",
            mpd_path=mpd_path,
        )
        results.append(mpd_result)
        _print_stats("multi_padlock_design", mpd_result.stats)
    else:
        print("\n[2/2] Skipping multi_padlock_design (--mpd-path not set)")
        print("  To include comparison, run with:")
        print("    --mpd-path /path/to/multi_padlock_design")
        print("  Or place multi_padlock_design results in:")
        print(f"    {RESULTS_DIR / 'tier1' / 'mpd_output'}/")

    return results


# ── Tier 2: Performance & Scaling ──────────────────────────────────────


def tier2_performance() -> list[BenchmarkResult]:
    """Run scaling, parallel, and protocol benchmarks."""
    print("\n" + "=" * 60)
    print("TIER 2: Performance & Scaling Benchmarks")
    print("=" * 60)

    results = []

    # 2A: Gene count scaling
    print("\n--- Experiment 2A: Scaling with gene count ---")
    scaling_panels = {
        "1": "KRAS",
        "5": "KRAS,TP53,EGFR,ACTB,GAPDH",
        "10": "KRAS,TP53,EGFR,ACTB,GAPDH,MYC,SOX2,EPCAM,VIM,CD44",
    }

    for label, genes in scaling_panels.items():
        print(f"\n  Panel size: {label} genes")
        r = run_padlock_designer(
            genes=genes,
            output=RESULTS_DIR / "tier2" / f"scale_{label}.csv",
        )
        r.panel = f"scale_{label}"
        results.append(r)
        _print_stats(f"  {label} genes", r.stats)

    # Also run 50 and 100 via batch mode
    for size in [50, 100]:
        gene_list = GENE_LISTS_DIR / f"panel_{size}.txt"
        if gene_list.exists():
            print(f"\n  Panel size: {size} genes (batch mode)")
            r = run_padlock_designer(
                gene_list=gene_list,
                output=RESULTS_DIR / "tier2" / f"scale_{size}.csv",
                parallel=4,
            )
            r.panel = f"scale_{size}"
            results.append(r)
            _print_stats(f"  {size} genes", r.stats)

    # 2B: Parallel speedup
    print("\n--- Experiment 2B: Parallel speedup (50-gene panel) ---")
    gene_list_50 = GENE_LISTS_DIR / "panel_50.txt"
    if gene_list_50.exists():
        for workers in [1, 2, 4, 8]:
            print(f"\n  Workers: {workers}")
            r = run_padlock_designer(
                gene_list=gene_list_50,
                output=RESULTS_DIR / "tier2" / f"parallel_{workers}.csv",
                parallel=workers,
            )
            r.panel = f"parallel_{workers}"
            r.parallel = workers
            results.append(r)
            _print_stats(f"  {workers} workers", r.stats)

    # 2C: Protocol comparison
    print("\n--- Experiment 2C: Protocol comparison (10-gene panel) ---")
    genes_10 = "KRAS,TP53,EGFR,ACTB,GAPDH,MYC,SOX2,EPCAM,VIM,CD44"
    for protocol in ["KOD", "T4RNL2", "SCRINSHOT"]:
        print(f"\n  Protocol: {protocol}")
        r = run_padlock_designer(
            genes=genes_10,
            output=RESULTS_DIR / "tier2" / f"protocol_{protocol}.csv",
            protocol=protocol,
        )
        r.panel = f"protocol_{protocol}"
        r.protocol = protocol
        results.append(r)
        _print_stats(f"  {protocol}", r.stats)

    return results


# ── Output ──────────────────────────────────────────────────────────────


def _print_stats(label: str, s: ProbeStats):
    print(f"    {label}:")
    print(f"      Genes: {s.gene_count} | Probes: {s.probes_total} ({s.probes_per_gene_mean}/gene)")
    print(
        f"      Tm: {s.tm_mean}±{s.tm_std} °C [{s.tm_min}, {s.tm_max}] | ΔTm: {s.tm_delta_mean} °C"
    )
    print(f"      GC: {s.gc_mean}±{s.gc_std}")
    if s.score_mean:
        print(f"      Score: {s.score_mean}±{s.score_std}")
    print(f"      Time: {s.wall_time_s}s | Peak mem: {s.peak_memory_mb} MB")


def save_results(results: list[BenchmarkResult], filename: str):
    """Save benchmark results as JSON."""
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = RESULTS_DIR / filename
    data = []
    for r in results:
        d = {
            "tool": r.tool,
            "panel": r.panel,
            "protocol": r.protocol,
            "species": r.species,
            "parallel": r.parallel,
            "stats": asdict(r.stats),
            "probe_count": len(r.raw_probes),
        }
        data.append(d)
    with open(out, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nResults saved to {out}")


# ── Main ────────────────────────────────────────────────────────────────


def main():
    parser = argparse.ArgumentParser(description="Padlock Probe Designer Benchmarks")
    parser.add_argument(
        "--tier", choices=["1", "2", "all"], default="all", help="Which tier to run"
    )
    parser.add_argument(
        "--mpd-path", type=Path, default=None, help="Path to multi_padlock_design directory"
    )
    args = parser.parse_args()

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    all_results = []

    if args.tier in ("1", "all"):
        all_results.extend(tier1_comparison(args.mpd_path))
        save_results(all_results, "tier1_results.json")

    if args.tier in ("2", "all"):
        all_results.extend(tier2_performance())
        save_results(all_results, "tier2_results.json")

    save_results(all_results, "all_results.json")
    print("\n" + "=" * 60)
    print("BENCHMARKS COMPLETE")
    print("=" * 60)
    print(f"  Results: {RESULTS_DIR}")
    print("  Next: python benchmarks/plot_benchmarks.py")


if __name__ == "__main__":
    main()
