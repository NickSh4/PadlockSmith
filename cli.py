#!/usr/bin/env python3
"""Padlock Probe Designer v1.0 — CLI interface for headless/batch probe design.

Usage:
    python cli.py design --genes KRAS,TP53 --output results.csv
    python cli.py variant --variants "KRAS c.35G>A,TP53 c.742C>T" --output results.csv
    python cli.py batch --gene-list genes.txt --output-dir ./results --parallel 4
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

# Ensure the package root is on sys.path
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from core.pipeline import (
    build_kmer_index,
    fetch_sequences_for_genes,
    run_pipeline,
    run_variant_pipeline,
)
from core.restraints import build_active, load_all_presets
from core.variants import parse_hgvs_line
from data.models import ActiveRestraints, Protocol
from export.csv_export import export_csv, export_fasta, export_tsv
from export.idt_export import export_idt_order, parse_barcodes
from qc.kmer import KmerIndex

# Batch worker processes design one gene each but share the panel's cross-gene k-mers, so a
# gene designed on its own still sees the others; the parent builds this index once.
_BATCH_INDEX: KmerIndex | None = None


def _init_batch_worker(shared_index: KmerIndex) -> None:
    global _BATCH_INDEX
    _BATCH_INDEX = shared_index


def _log_stderr(msg: str):
    """Log progress to stderr."""
    print(msg, file=sys.stderr, flush=True)


def _log_stdout(msg: str):
    """Print result to stdout."""
    print(msg, flush=True)


def _retry_exit(result) -> int:
    """0, or 1 after naming the genes that failed to download: the panel is missing them."""
    if not result.genes_failed:
        return 0
    _log_stdout(
        f"Failed to download, retry before ordering: {', '.join(sorted(result.genes_failed))}"
    )
    return 1


def _default_preset(protocol: Protocol) -> str:
    return f"{protocol.value.lower()}_sop_default"


def _load_barcodes(path: str | None) -> dict[str, str]:
    """Read a two-column CSV (name, barcode sequence). Header row optional."""
    if not path:
        return {}
    with open(path, newline="", encoding="utf-8") as f:
        return parse_barcodes(f)


def design_subcommand(args) -> int:
    """Run the standard gene-list pipeline.

    Args:
        args: Parsed argparse Namespace

    Returns:
        Exit code (0 for success, non-zero for failure)
    """
    _log_stderr("=== Padlock Probe Designer CLI: Gene Design ===")

    # Parse input arguments
    gene_list = [g.strip() for g in args.genes.split(",")]
    protocol = Protocol(args.protocol)
    species = args.species
    output_file = Path(args.output)
    output_format = args.format
    transcript_source = args.source
    local_fasta_path = args.fasta_path if args.source == "Local_FASTA" else ""
    run_blast = args.blast
    top_n = args.top_n
    strict = args.strict
    preset_name = args.preset or _default_preset(protocol)
    json_config = args.json_config

    _log_stderr(f"Genes: {', '.join(gene_list)}")
    _log_stderr(f"Species: {species}")
    _log_stderr(f"Protocol: {protocol.value}")
    _log_stderr(f"Source: {transcript_source}")
    _log_stderr(f"Output: {output_file}")

    # Load restraints preset
    presets = load_all_presets()
    if preset_name not in presets:
        _log_stderr(f"ERROR: Preset '{preset_name}' not found.")
        _log_stderr(f"Available presets: {', '.join(sorted(presets.keys()))}")
        return 1

    preset = presets[preset_name]
    _log_stderr(f"Loaded preset: {preset_name} (protocol={preset.protocol.value})")

    # Build active restraints with optional JSON overrides
    overrides = {}
    if json_config:
        json_path = Path(json_config)
        if not json_path.exists():
            _log_stderr(f"ERROR: JSON config file not found: {json_config}")
            return 1
        try:
            overrides = json.loads(json_path.read_text())
            _log_stderr(f"Loaded JSON overrides from {json_config}")
        except json.JSONDecodeError as e:
            _log_stderr(f"ERROR: Failed to parse JSON config: {e}")
            return 1

    active = build_active(preset, overrides=overrides)

    # Run pipeline
    try:
        result = run_pipeline(
            gene_symbols=gene_list,
            active=active,
            protocol=protocol,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            run_blast=run_blast,
            max_probes_per_gene=top_n,
            strict=strict,
            lbar_map=_load_barcodes(args.barcodes),
            on_progress=_log_stderr,
        )

        if not result.success:
            _log_stderr("Pipeline failed.")
            for msg in result.log_messages:
                _log_stderr(msg)
            return 1

        # Export results
        output_file.parent.mkdir(parents=True, exist_ok=True)

        if output_format == "csv":
            export_csv(result.candidates, output_file)
        elif output_format == "tsv":
            export_tsv(result.candidates, output_file)
        elif output_format == "idt":
            export_idt_order(result.candidates, output_file)
        elif output_format == "fasta":
            export_fasta(result.candidates, output_file)
        else:
            _log_stderr(f"ERROR: Unknown format '{output_format}'")
            return 1

        # Summary to stdout
        _log_stdout(f"Designed {len(result.candidates)} probe(s)")
        _log_stdout(f"Genes found: {len(result.genes_found)}")
        _log_stdout(f"Genes not found: {len(result.genes_not_found)}")
        _log_stdout(f"Output saved to: {output_file}")

        return _retry_exit(result)

    except Exception as e:
        _log_stderr(f"ERROR: {str(e)}")
        import traceback

        traceback.print_exc(file=sys.stderr)
        return 1


def variant_subcommand(args) -> int:
    """Run the variant-specific pipeline.

    Args:
        args: Parsed argparse Namespace

    Returns:
        Exit code (0 for success, non-zero for failure)
    """
    _log_stderr("=== Padlock Probe Designer CLI: Variant Design ===")

    # Parse variant input
    variants_str_list = [v.strip() for v in args.variants.split(",")]
    variants = []
    for v_str in variants_str_list:
        v = parse_hgvs_line(v_str)
        if v is None:
            _log_stderr(f"WARNING: Could not parse variant '{v_str}'")
            continue
        variants.append(v)

    if not variants:
        _log_stderr("ERROR: No valid variants provided.")
        return 1

    _log_stderr(f"Variants: {', '.join([v.hgvs for v in variants])}")

    # Parse other arguments
    protocol = Protocol(args.protocol)
    species = args.species
    output_file = Path(args.output)
    output_format = args.format
    transcript_source = args.source
    local_fasta_path = args.fasta_path if args.source == "Local_FASTA" else ""
    run_blast = args.blast
    preset_name = args.preset or _default_preset(protocol)
    json_config = args.json_config

    _log_stderr(f"Species: {species}")
    _log_stderr(f"Protocol: {protocol.value}")
    _log_stderr(f"Output: {output_file}")

    # Load restraints preset
    presets = load_all_presets()
    if preset_name not in presets:
        _log_stderr(f"ERROR: Preset '{preset_name}' not found.")
        _log_stderr(f"Available presets: {', '.join(sorted(presets.keys()))}")
        return 1

    preset = presets[preset_name]
    _log_stderr(f"Loaded preset: {preset_name}")

    # Build active restraints with optional JSON overrides
    overrides = {}
    if json_config:
        json_path = Path(json_config)
        if not json_path.exists():
            _log_stderr(f"ERROR: JSON config file not found: {json_config}")
            return 1
        try:
            overrides = json.loads(json_path.read_text())
            _log_stderr(f"Loaded JSON overrides from {json_config}")
        except json.JSONDecodeError as e:
            _log_stderr(f"ERROR: Failed to parse JSON config: {e}")
            return 1

    active = build_active(preset, overrides=overrides)

    # Run variant pipeline
    try:
        result = run_variant_pipeline(
            variants=variants,
            active=active,
            protocol=protocol,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            run_blast=run_blast,
            lbar_map=_load_barcodes(args.barcodes),
            on_progress=_log_stderr,
        )

        if not result.success:
            _log_stderr("Variant pipeline failed.")
            for msg in result.log_messages:
                _log_stderr(msg)
            return 1

        # Export results
        output_file.parent.mkdir(parents=True, exist_ok=True)

        if output_format == "csv":
            export_csv(result.candidates, output_file)
        elif output_format == "tsv":
            export_tsv(result.candidates, output_file)
        elif output_format == "idt":
            export_idt_order(result.candidates, output_file)
        elif output_format == "fasta":
            export_fasta(result.candidates, output_file)
        else:
            _log_stderr(f"ERROR: Unknown format '{output_format}'")
            return 1

        # Summary to stdout
        _log_stdout(f"Designed {len(result.candidates)} probe(s)")
        _log_stdout(f"Output saved to: {output_file}")

        return _retry_exit(result)

    except Exception as e:
        _log_stderr(f"ERROR: {str(e)}")
        import traceback

        traceback.print_exc(file=sys.stderr)
        return 1


def _design_single_gene_worker(
    gene: str,
    species: str,
    protocol: Protocol,
    transcript_source: str,
    local_fasta_path: str,
    run_blast: bool,
    active: ActiveRestraints,
    output_dir: Path,
    output_format: str,
    isoform_seqs: dict[str, str],
    lbar_map: dict[str, str],
) -> tuple[str, bool]:
    """Worker function for batch design (one gene at a time).

    Args:
        gene: Gene symbol
        species: Species name
        protocol: Protocol enum
        transcript_source: Transcript source
        local_fasta_path: Path to local FASTA (if applicable)
        run_blast: Whether to run BLAST
        active: Preset plus JSON overrides, built once by the parent
        output_dir: Output directory
        output_format: Export format (csv, tsv, etc.)

    Returns:
        Tuple of (gene, success)
    """
    # Run pipeline for single gene
    try:
        result = run_pipeline(
            gene_symbols=[gene],
            active=active,
            protocol=protocol,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            run_blast=run_blast,
            isoform_sequences={gene: isoform_seqs},
            lbar_map=lbar_map,
            on_progress=lambda msg: print(f"[{gene}] {msg}", file=sys.stderr),
            kmer_index=_BATCH_INDEX,
        )

        if not result.success:
            print(f"[{gene}] Pipeline failed", file=sys.stderr)
            return (gene, False)

        if not result.candidates:
            print(f"[{gene}] No probes designed", file=sys.stderr)
            return (gene, False)

        # Export to per-gene file
        output_file = output_dir / f"{gene}.{output_format}"
        if output_format == "csv":
            export_csv(result.candidates, output_file)
        elif output_format == "tsv":
            export_tsv(result.candidates, output_file)
        elif output_format == "idt":
            export_idt_order(result.candidates, output_file)
        elif output_format == "fasta":
            export_fasta(result.candidates, output_file)

        print(
            f"[{gene}] Designed {len(result.candidates)} probe(s), saved to {output_file}",
            file=sys.stderr,
        )
        return (gene, True)

    except Exception as e:
        print(f"[{gene}] ERROR: {str(e)}", file=sys.stderr)
        return (gene, False)


def batch_subcommand(args) -> int:
    """Run design for many genes from a file, with parallelism.

    Args:
        args: Parsed argparse Namespace

    Returns:
        Exit code (0 for success, non-zero for failure)
    """
    _log_stderr("=== Padlock Probe Designer CLI: Batch Design ===")

    # Read gene list
    gene_list_file = Path(args.gene_list)
    if not gene_list_file.exists():
        _log_stderr(f"ERROR: Gene list file not found: {gene_list_file}")
        return 1

    genes = []
    try:
        with open(gene_list_file) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith("#"):
                    genes.append(line)
    except Exception as e:
        _log_stderr(f"ERROR: Failed to read gene list: {e}")
        return 1

    if not genes:
        _log_stderr("ERROR: No genes found in gene list file.")
        return 1

    _log_stderr(f"Loaded {len(genes)} gene(s) from {gene_list_file}")

    # Parse other arguments
    protocol = Protocol(args.protocol)
    species = args.species
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_format = args.format
    transcript_source = args.source
    local_fasta_path = args.fasta_path if args.source == "Local_FASTA" else ""
    run_blast = args.blast
    parallel = args.parallel
    preset_name = args.preset or _default_preset(protocol)
    json_config = args.json_config

    _log_stderr(f"Protocol: {protocol.value}")
    _log_stderr(f"Species: {species}")
    _log_stderr(f"Output directory: {output_dir}")
    _log_stderr(f"Parallel workers: {parallel}")
    _log_stderr(f"Preset: {preset_name}")

    # Verify preset exists
    presets = load_all_presets()
    if preset_name not in presets:
        _log_stderr(f"ERROR: Preset '{preset_name}' not found.")
        _log_stderr(f"Available presets: {', '.join(sorted(presets.keys()))}")
        return 1

    overrides = {}
    if json_config:
        try:
            overrides = json.loads(Path(json_config).read_text())
        except (OSError, json.JSONDecodeError) as e:
            _log_stderr(f"ERROR: Failed to load JSON config: {e}")
            return 1
    active = build_active(presets[preset_name], overrides=overrides)

    try:
        lbar_map = _load_barcodes(args.barcodes)
    except (OSError, ValueError) as e:
        _log_stderr(f"ERROR: {e}")
        return 1

    # Fetch every gene here, one at a time: parallel workers would each call NCBI
    # and together exceed its 3 requests/second limit.
    fetched = fetch_sequences_for_genes(
        genes, species, transcript_source, local_fasta_path, on_progress=_log_stderr
    )
    all_seqs = fetched.sequences
    # not found, and failed to download (rate limit, network): both are missing from the panel
    failed_genes = fetched.not_found + sorted(fetched.failed)
    success_count = 0
    # A gene's arms can only hit k-mers that another gene also holds, so the workers get just
    # those: the full index costs ~310 bytes per k-mer, once per worker process.
    shared = build_kmer_index(all_seqs, active.get("kmer_size")).shared_only()

    try:
        with ProcessPoolExecutor(
            max_workers=parallel, initializer=_init_batch_worker, initargs=(shared,)
        ) as executor:
            futures = {
                executor.submit(
                    _design_single_gene_worker,
                    gene,
                    species,
                    protocol,
                    transcript_source,
                    local_fasta_path,
                    run_blast,
                    active,
                    output_dir,
                    output_format,
                    all_seqs[gene],
                    lbar_map,
                ): gene
                for gene in all_seqs
            }

            for future in as_completed(futures):
                gene, success = future.result()
                if success:
                    success_count += 1
                else:
                    failed_genes.append(gene)

    except Exception as e:
        _log_stderr(f"ERROR: Batch processing failed: {e}")
        import traceback

        traceback.print_exc(file=sys.stderr)
        return 1

    # Summary to stdout
    _log_stdout("Batch design completed")
    _log_stdout(f"Successful: {success_count}/{len(genes)}")
    if failed_genes:
        _log_stdout(f"Failed genes: {', '.join(failed_genes)}")
    _log_stdout(f"Results saved to: {output_dir}")

    return 0 if success_count == len(genes) else 1


def main():
    """Parse CLI arguments and dispatch to appropriate subcommand."""
    parser = argparse.ArgumentParser(
        description="Padlock Probe Designer v1.0: CLI interface for headless/batch probe design",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Design probes for multiple genes
  python cli.py design --genes KRAS,TP53,EGFR --output results.csv

  # Design variant-specific probes
  python cli.py variant --variants "KRAS c.35G>A,TP53 c.742C>T" --output variants.csv

  # Batch design with 8 parallel workers
  python cli.py batch --gene-list genes.txt --output-dir ./results --parallel 8

  # Using a custom preset and FASTA source
  python cli.py design --genes MYC --preset custom_preset --source Local_FASTA --fasta-path seqs.fa

  # With JSON restraints overrides
  python cli.py design --genes KRAS --json-config overrides.json --output kras.csv
        """,
    )

    subparsers = parser.add_subparsers(dest="subcommand", help="Subcommand to run")

    # ── DESIGN subcommand ────────────────────────────────────────────────
    design_parser = subparsers.add_parser(
        "design",
        help="Run the standard gene-list pipeline",
    )
    design_parser.add_argument(
        "--genes",
        required=True,
        help="Comma-separated gene symbols (e.g., 'KRAS,TP53,EGFR')",
    )
    design_parser.add_argument(
        "--species",
        default="Homo sapiens",
        help="Species name (default: Homo sapiens)",
    )
    design_parser.add_argument(
        "--protocol",
        choices=["KOD", "T4RNL2", "SCRINSHOT"],
        default="KOD",
        help="Ligation protocol (default: KOD)",
    )
    design_parser.add_argument(
        "--output",
        required=True,
        help="Output file path (required)",
    )
    design_parser.add_argument(
        "--format",
        choices=["csv", "tsv", "idt", "fasta"],
        default="csv",
        help="Export format (default: csv)",
    )
    design_parser.add_argument(
        "--source",
        choices=["NCBI", "Ensembl", "Local_FASTA"],
        default="NCBI",
        help="Transcript source (default: NCBI)",
    )
    design_parser.add_argument(
        "--fasta-path",
        help="Path to local FASTA file (required if source=Local_FASTA)",
    )
    design_parser.add_argument(
        "--blast",
        action="store_true",
        help="Enable BLAST QC",
    )
    design_parser.add_argument(
        "--top-n",
        type=int,
        default=5,
        help="Max probes per gene (default: 5)",
    )
    design_parser.add_argument(
        "--strict",
        action="store_true",
        help="Enable strict filtering mode",
    )
    design_parser.add_argument(
        "--preset",
        default=None,
        help="Restraints preset name (default: <protocol>_sop_default)",
    )
    design_parser.add_argument(
        "--barcodes",
        help="CSV of name,barcode. Name = gene symbol (one barcode per gene)",
    )
    design_parser.add_argument(
        "--json-config",
        help="Path to JSON file with full restraints overrides",
    )
    design_parser.set_defaults(func=design_subcommand)

    # ── VARIANT subcommand ───────────────────────────────────────────────
    variant_parser = subparsers.add_parser(
        "variant",
        help="Run the variant-specific pipeline",
    )
    variant_parser.add_argument(
        "--variants",
        required=True,
        help="Comma-separated HGVS strings (e.g., 'KRAS c.35G>A,TP53 c.742C>T')",
    )
    variant_parser.add_argument(
        "--species",
        default="Homo sapiens",
        help="Species name (default: Homo sapiens)",
    )
    variant_parser.add_argument(
        "--protocol",
        choices=["KOD", "SCRINSHOT"],  # T4RNL2 ligates across a mismatch
        default="KOD",
        help="Ligation protocol (default: KOD)",
    )
    variant_parser.add_argument(
        "--output",
        required=True,
        help="Output file path (required)",
    )
    variant_parser.add_argument(
        "--format",
        choices=["csv", "tsv", "idt", "fasta"],
        default="csv",
        help="Export format (default: csv)",
    )
    variant_parser.add_argument(
        "--source",
        choices=["NCBI", "Ensembl", "Local_FASTA"],
        default="NCBI",
        help="Transcript source (default: NCBI)",
    )
    variant_parser.add_argument(
        "--fasta-path",
        help="Path to local FASTA file (required if source=Local_FASTA)",
    )
    variant_parser.add_argument(
        "--blast",
        action="store_true",
        help="Enable BLAST QC",
    )
    variant_parser.add_argument(
        "--preset",
        default=None,
        help="Restraints preset name (default: <protocol>_sop_default)",
    )
    variant_parser.add_argument(
        "--barcodes",
        help="CSV of name,barcode. Name = probe name, e.g. KRAS_WT_c35 and its MUT name",
    )
    variant_parser.add_argument(
        "--json-config",
        help="Path to JSON file with full restraints overrides",
    )
    variant_parser.set_defaults(func=variant_subcommand)

    # ── BATCH subcommand ─────────────────────────────────────────────────
    batch_parser = subparsers.add_parser(
        "batch",
        help="Run design for many genes from a file, with parallelism",
    )
    batch_parser.add_argument(
        "--gene-list",
        required=True,
        help="Path to text file with one gene per line",
    )
    batch_parser.add_argument(
        "--parallel",
        type=int,
        default=4,
        help="Number of parallel workers (default: 4)",
    )
    batch_parser.add_argument(
        "--output-dir",
        required=True,
        help="Output directory (required)",
    )
    batch_parser.add_argument(
        "--species",
        default="Homo sapiens",
        help="Species name (default: Homo sapiens)",
    )
    batch_parser.add_argument(
        "--protocol",
        choices=["KOD", "T4RNL2", "SCRINSHOT"],
        default="KOD",
        help="Ligation protocol (default: KOD)",
    )
    batch_parser.add_argument(
        "--format",
        choices=["csv", "tsv", "idt", "fasta"],
        default="csv",
        help="Export format (default: csv)",
    )
    batch_parser.add_argument(
        "--source",
        choices=["NCBI", "Ensembl", "Local_FASTA"],
        default="NCBI",
        help="Transcript source (default: NCBI)",
    )
    batch_parser.add_argument(
        "--fasta-path",
        help="Path to local FASTA file (required if source=Local_FASTA)",
    )
    batch_parser.add_argument(
        "--blast",
        action="store_true",
        help="Enable BLAST QC",
    )
    batch_parser.add_argument(
        "--preset",
        default=None,
        help="Restraints preset name (default: <protocol>_sop_default)",
    )
    batch_parser.add_argument(
        "--barcodes",
        help="CSV of name,barcode. Name = gene symbol (one barcode per gene)",
    )
    batch_parser.add_argument(
        "--json-config",
        help="Path to JSON file with full restraints overrides",
    )
    batch_parser.set_defaults(func=batch_subcommand)

    # Parse arguments
    args = parser.parse_args()

    # Dispatch to subcommand
    if not hasattr(args, "func"):
        parser.print_help()
        return 1

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
