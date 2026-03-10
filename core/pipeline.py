"""End-to-end probe design pipeline orchestrator (Phase 2).

This module coordinates all design steps:
1. Fetch sequences for gene list from chosen adapter
2. Build genomic regions (isoform consensus)
3. Build k-mer index from all sequences
4. For each gene: design probes (enumerate → filter → score → rank)
5. Select non-overlapping probes with minimum spacing (Moldia greedy algorithm)
6. Post-design BLAST QC (if enabled)
7. Assemble final probes with anchors and lbars
8. Return all results with provenance

The pipeline is fully composable and supports progress callbacks for UI integration.
Uses PipelineLogger for SCRINSHOT-style structured logging output.
"""
from __future__ import annotations
import datetime
import threading
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

from data.models import (
    Protocol, ProbeTarget, ProbeCandidate, ActiveRestraints, ANCHORS,
    APP_VERSION, ProvenanceMetadata
)
from core.designer import design_probes, design_variant_probes
from core.logger import PipelineLogger
from core.sequence import validate_sequence
from core.variants import VariantSpec, map_variant_to_mrna
from core.regions import build_designable_regions, DesignableRegion
from core.scoring import rank_candidates
from qc.kmer import KmerIndex
from qc.blast import check_arm_specificity, blast_available
from adapters.ncbi import NCBIRefSeqAdapter
from adapters.ensembl import EnsemblAdapter
from adapters.local_fasta import LocalFastaAdapter


@dataclass
class PipelineResult:
    """Complete results from a pipeline run."""
    candidates: list[ProbeCandidate] = field(default_factory=list)
    genes_found: list[str] = field(default_factory=list)
    genes_not_found: list[str] = field(default_factory=list)
    genes_no_consensus: list[str] = field(default_factory=list)
    regions_by_gene: dict[str, list[DesignableRegion]] = field(default_factory=dict)
    log_messages: list[str] = field(default_factory=list)
    log_file: Path | None = None
    success: bool = True


def _log(msg: str, result: PipelineResult, callback: Optional[Callable[[str], None]] = None):
    """Log a message to result and optionally invoke callback."""
    result.log_messages.append(msg)
    if callback:
        try:
            callback(msg)
        except Exception:
            pass  # Callback failures don't break the pipeline


def _get_adapter(transcript_source: str, species: str, local_fasta_path: str):
    """Get the appropriate transcript adapter."""
    if transcript_source == "NCBI":
        return NCBIRefSeqAdapter()
    elif transcript_source == "Ensembl":
        return EnsemblAdapter()
    elif transcript_source == "Local_FASTA":
        return LocalFastaAdapter(local_fasta_path)
    else:
        # Default to NCBI
        return NCBIRefSeqAdapter()


def fetch_sequences_for_genes(
    gene_symbols: list[str],
    species: str,
    transcript_source: str,
    local_fasta_path: str = "",
    isoform_sequences: dict[str, dict[str, str]] | None = None,
    on_progress: Callable[[str], None] | None = None,
    on_gene_progress: Callable[[int, int], None] | None = None,
    cancel_event: threading.Event | None = None,
) -> tuple[dict[str, dict[str, str]], list[str], list[str]]:
    """Fetch transcript sequences for a list of genes.

    Args:
        gene_symbols: List of gene names to fetch
        species: Species name (e.g., "Homo sapiens")
        transcript_source: "NCBI", "Ensembl", or "Local_FASTA"
        local_fasta_path: Path to local FASTA file if using Local_FASTA
        isoform_sequences: Pre-loaded sequences {gene -> {transcript_id -> seq}}.
                          If provided, skips adapter fetch for those genes.
        on_progress: Callback for progress messages

    Returns:
        Tuple of (all_sequences, genes_found, genes_not_found)
        where all_sequences = {gene_symbol: {transcript_id: sequence}}
    """
    all_sequences = {}
    genes_found = []
    genes_not_found = []

    # Use pre-loaded sequences if provided
    if isoform_sequences:
        for gene, seqs in isoform_sequences.items():
            if seqs:
                all_sequences[gene] = seqs
                genes_found.append(gene)

    # For any genes not in pre-loaded, fetch from adapter
    genes_to_fetch = [g for g in gene_symbols if g not in genes_found]

    if genes_to_fetch:
        adapter = _get_adapter(transcript_source, species, local_fasta_path)

        for i, gene in enumerate(genes_to_fetch):
            if cancel_event and cancel_event.is_set():
                break
            if on_gene_progress:
                on_gene_progress(i, len(genes_to_fetch))
            try:
                records = adapter.fetch_by_gene(gene, species)
                if records:
                    # Validate sequences at adapter boundary
                    seqs = {}
                    for r in records:
                        try:
                            validated = validate_sequence(r.sequence, alphabet="dna")
                            seqs[r.transcript_id] = validated
                        except ValueError as ve:
                            if on_progress:
                                on_progress(f"Warning: {gene}/{r.transcript_id} skipped — {ve}")
                    if seqs:
                        all_sequences[gene] = seqs
                        genes_found.append(gene)
                        if on_progress:
                            on_progress(f"Fetched {len(seqs)} valid transcript(s) for {gene}")
                    else:
                        genes_not_found.append(gene)
                        if on_progress:
                            on_progress(f"No valid transcripts for {gene} (all failed validation)")
                else:
                    genes_not_found.append(gene)
                    if on_progress:
                        on_progress(f"No transcripts found for {gene}")
            except Exception as e:
                genes_not_found.append(gene)
                if on_progress:
                    on_progress(f"Error fetching {gene}: {str(e)}")

    return all_sequences, genes_found, genes_not_found


def select_non_overlapping(
    candidates: list[ProbeCandidate],
    arm_length: int,
    min_spacing: int = 0,
) -> list[ProbeCandidate]:
    """Select non-overlapping probes using Moldia greedy algorithm.

    Greedy algorithm:
    1. Sort candidates by junction position (3' to 5')
    2. Start from 3' end, select highest-scoring probe
    3. Move backward by (arm_length * 2 + min_spacing)
    4. Find next valid candidate at or before that position
    5. Repeat until start of sequence

    Args:
        candidates: List of scored probe candidates
        arm_length: Length of each arm (used to calculate spacing)
        min_spacing: Minimum gap between probes (default 0)

    Returns:
        List of selected candidates, sorted by junction position.
    """
    if not candidates:
        return []

    # Sort by junction position, highest first (3' to 5')
    sorted_cands = sorted(candidates, key=lambda c: -c.junction_pos)

    selected = []
    last_junction = None

    for cand in sorted_cands:
        # Check if this candidate is far enough from the last selected
        if last_junction is None:
            # First candidate (rightmost/3')
            selected.append(cand)
            last_junction = cand.junction_pos
        else:
            # Required spacing: both arms (2 * arm_length) + user min_spacing
            required_spacing = arm_length * 2 + min_spacing
            if cand.junction_pos <= last_junction - required_spacing:
                selected.append(cand)
                last_junction = cand.junction_pos

    # Sort result by position for output
    selected.sort(key=lambda c: c.junction_pos)
    return selected


def run_pipeline(
    gene_symbols: list[str],
    active: ActiveRestraints,
    protocol: Protocol,
    species: str = "Homo sapiens",
    anchor_name: str = "Anchor1",
    lbar_map: dict[str, str] | None = None,
    strict: bool = False,
    run_blast: bool = False,
    enable_provenance: bool = True,
    min_spacing: int = 0,
    max_probes_per_gene: int | None = None,
    transcript_source: str = "NCBI",
    local_fasta_path: str = "",
    isoform_sequences: dict[str, dict[str, str]] | None = None,
    on_progress: Callable[[str], None] | None = None,
    log_dir: str | Path | None = None,
    genome_build: str = "GRCh38",
    cancel_event: threading.Event | None = None,
) -> PipelineResult:
    """Run the complete probe design pipeline.

    This is the main entry point. It coordinates all steps from sequence
    fetching through final probe assembly.

    Args:
        gene_symbols: List of gene names to design probes for
        active: ActiveRestraints with design constraints
        protocol: Protocol (KOD, T4RNL2, SCRINSHOT)
        species: Species name (default "Homo sapiens")
        anchor_name: Anchor to use (default "Anchor1")
        lbar_map: Optional mapping of {gene -> lbar_sequence}
        strict: If True, filter candidates more aggressively
        run_blast: If True, run BLAST QC (requires BLAST+ installed)
        enable_provenance: If True, attach provenance metadata to probes
        min_spacing: Minimum spacing between selected probes (nt)
        max_probes_per_gene: Max probes to return per gene (None = no limit)
        transcript_source: "NCBI", "Ensembl", or "Local_FASTA"
        local_fasta_path: Path to FASTA file if transcript_source="Local_FASTA"
        isoform_sequences: Pre-loaded sequences {gene -> {transcript_id -> seq}}
        on_progress: Callback function for progress messages
        log_dir: Directory path for saving structured log files

    Returns:
        PipelineResult with all candidates and metadata
    """
    result = PipelineResult()

    # Total steps depends on whether BLAST is enabled
    total_steps = 7

    # Create structured logger — feeds both file and UI callback
    log = PipelineLogger(log_dir=log_dir, on_message=on_progress)

    try:
        # ── Pipeline header ──────────────────────────────────────────────
        log.pipeline_start(protocol.value, species, len(gene_symbols))

        # ── Step 1: Fetch sequences ──────────────────────────────────────
        log.step_start(1, "Fetching transcript sequences", total_steps)

        all_sequences, genes_found, genes_not_found = fetch_sequences_for_genes(
            gene_symbols=gene_symbols,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            isoform_sequences=isoform_sequences,
            on_progress=lambda msg: log.info(msg),
            cancel_event=cancel_event,
        )
        result.genes_found = genes_found
        result.genes_not_found = genes_not_found

        if cancel_event and cancel_event.is_set():
            log.info("Pipeline cancelled by user.")
            result.success = False
            result.log_messages = log.messages
            return result

        if not genes_found:
            log.error("No genes found. Aborting pipeline.")
            log.step_end(1, success=False, summary="no genes resolved")
            result.success = False
            result.log_messages = log.messages
            return result

        log.step_end(1, success=True,
                     summary=f"{len(genes_found)} found, {len(genes_not_found)} not found")

        # ── Step 2: Build designable regions ─────────────────────────────
        log.step_start(2, "Building consensus regions across isoforms", total_steps)
        regions_by_gene = {}
        for gene in genes_found:
            regions = build_designable_regions(
                gene_symbol=gene,
                isoform_sequences=all_sequences[gene],
                min_region_length=active.get("target_window"),
            )
            if regions:
                regions_by_gene[gene] = regions
                log.info(f"{gene}: {len(regions)} designable region(s)")
            else:
                result.genes_no_consensus.append(gene)
                log.warning(f"{gene}: no consensus regions found")

        result.regions_by_gene = regions_by_gene

        if not regions_by_gene:
            log.error("No consensus regions found in any gene. Aborting.")
            log.step_end(2, success=False)
            result.success = False
            result.log_messages = log.messages
            return result

        log.step_end(2, success=True,
                     summary=f"{len(regions_by_gene)} gene(s) with regions")

        # ── Step 3: Build k-mer index ────────────────────────────────────
        log.step_start(3, "Building k-mer uniqueness index", total_steps)
        kmer_index = KmerIndex(k=active.get("kmer_size"))
        n_seqs = 0
        for gene, isoforms in all_sequences.items():
            for transcript_id, seq in isoforms.items():
                kmer_index.add_sequence(transcript_id, seq)
                n_seqs += 1
        log.info(f"Indexed {n_seqs} transcript(s)")
        log.info(f"{kmer_index.num_kmers} unique {active.get('kmer_size')}-mers")
        log.step_end(3, success=True,
                     summary=f"{kmer_index.num_kmers} k-mers from {n_seqs} seqs")

        # ── Step 4: Design probes for each gene ──────────────────────────
        log.step_start(4, "Designing probe candidates per gene", total_steps)

        # Get anchor and lbar defaults
        anchor = ANCHORS.get(anchor_name, ANCHORS["Anchor1"])
        lbar_map = lbar_map or {}
        total_candidates = 0

        for gene in genes_found:
            if cancel_event and cancel_event.is_set():
                break
            if gene not in regions_by_gene:
                continue

            regions = regions_by_gene[gene]
            gene_candidates = []

            for region in regions:
                first_transcript = region.transcript_ids[0]
                full_mrna = all_sequences[gene][first_transcript]

                target = ProbeTarget(
                    gene_symbol=gene,
                    transcript_id=first_transcript,
                    mrna_sequence=full_mrna,
                    target_start=region.start,
                    target_end=region.end,
                    is_control=False,
                )

                lbar_seq = lbar_map.get(gene, "N" * active.get("lbar_length"))
                lbar_id = gene

                candidates, diag = design_probes(
                    target=target,
                    active=active,
                    protocol=protocol,
                    lbar_id=lbar_id,
                    lbar_seq=lbar_seq,
                    anchor_name=anchor_name,
                    strict=strict,
                    kmer_index=kmer_index,
                    enable_provenance=enable_provenance,
                )

                gene_candidates.extend(candidates)

                # Log rejection diagnostics when no candidates survived
                if diag and diag.get("tested", 0) > 0 and len(candidates) == 0:
                    log.detail(
                        f"  {gene} region {region.start}-{region.end}: "
                        f"{diag['tested']} combos tested, "
                        f"rejected: arm_delta={diag['fail_arm_delta']}, "
                        f"GC={diag['fail_gc']}, HP={diag['fail_hp']}, "
                        f"Tm_range={diag['fail_tm_range']}, "
                        f"Tm_delta={diag['fail_tm_delta']}"
                    )

            total_candidates += len(gene_candidates)

            if gene_candidates:
                result.candidates.extend(gene_candidates)

            log.gene_result(gene, len(gene_candidates), len(gene_candidates))

        log.step_end(4, success=True,
                     summary=f"{total_candidates} total candidates")

        # ── Step 5: Select non-overlapping probes ────────────────────────
        log.step_start(5, "Selecting non-overlapping probes (Moldia greedy)", total_steps)

        selected_all = []
        for gene in genes_found:
            gene_cands = [c for c in result.candidates
                          if c.target.gene_symbol == gene]
            if not gene_cands:
                continue

            arm_len = active.get("arm_length_max")
            selected = select_non_overlapping(
                gene_cands,
                arm_length=arm_len,
                min_spacing=min_spacing,
            )

            if max_probes_per_gene and max_probes_per_gene > 0:
                selected = selected[:max_probes_per_gene]

            log.gene_result(gene, len(gene_cands), len(selected))
            selected_all.extend(selected)

        result.candidates = selected_all

        log.step_end(5, success=True,
                     summary=f"{len(selected_all)} probes selected")

        # ── Step 6: Post-design BLAST QC ─────────────────────────────────
        log.step_start(6, "BLAST specificity QC", total_steps)

        if run_blast and blast_available():
            blast_pass_count = 0
            for cand in result.candidates:
                try:
                    pass5, msgs5, hits5 = check_arm_specificity(
                        cand.arm5,
                        target_transcript_id=cand.target.transcript_id,
                        identity_threshold=active.get("blast_identity_threshold"),
                        min_aligned=active.get("blast_min_aligned_length"),
                        databases=active.get("blast_databases"),
                        use_cache=True,
                    )
                    cand.qc_report.blast_pass = pass5
                    cand.qc_report.blast_hits_arm5 = hits5

                    pass3, msgs3, hits3 = check_arm_specificity(
                        cand.arm3,
                        target_transcript_id=cand.target.transcript_id,
                        identity_threshold=active.get("blast_identity_threshold"),
                        min_aligned=active.get("blast_min_aligned_length"),
                        databases=active.get("blast_databases"),
                        use_cache=True,
                    )
                    cand.qc_report.blast_hits_arm3 = hits3

                    cand.qc_report.blast_pass = pass5 and pass3
                    cand.blast_arm5_pass = pass5
                    cand.blast_arm3_pass = pass3

                    if pass5 and pass3:
                        blast_pass_count += 1

                except Exception as e:
                    log.warning(f"BLAST error for {cand.target.gene_symbol}: {e}")

            log.info(f"{blast_pass_count}/{len(result.candidates)} passed BLAST")
            log.step_end(6, success=True,
                         summary=f"{blast_pass_count} passed")

        elif run_blast and not blast_available():
            log.warning("BLAST requested but blastn not found in PATH")
            log.step_end(6, success=False, summary="BLAST not available")
        else:
            log.info("BLAST QC skipped (not requested)")
            log.step_end(6, success=True, summary="skipped")

        # ── Step 7: Assemble final probes with anchors ───────────────────
        log.step_start(7, "Assembling final probes with anchors", total_steps)

        for cand in result.candidates:
            if not cand.anchor_seq:
                cand.anchor_seq = anchor.sequence
                cand.anchor_name = anchor_name

            if enable_provenance and cand.provenance is None:
                cand.provenance = ProvenanceMetadata(
                    app_version=APP_VERSION,
                    restraints_hash=active.base.compute_hash(),
                    restraints_profile_id=active.base.id,
                    restraints_version=active.base.version,
                    transcript_source=transcript_source,
                    transcript_id=cand.target.transcript_id,
                    genome_build=genome_build,
                    design_timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                )

        log.info(f"Assembled {len(result.candidates)} final probes")

        # Per-gene summary table
        gene_summary: dict[str, list[int, int]] = {}
        for c in result.candidates:
            g = c.target.gene_symbol
            if g not in gene_summary:
                gene_summary[g] = [0, 0]
            gene_summary[g][0] += 1
            if c.passes_qc:
                gene_summary[g][1] += 1

        if gene_summary:
            log.blank()
            log.table(
                ["Gene", "Probes", "QC Pass"],
                [[g, str(cnt[0]), str(cnt[1])] for g, cnt in sorted(gene_summary.items())]
            )

        log.step_end(7, success=True,
                     summary=f"{len(result.candidates)} probes assembled")

        # ── Pipeline summary ─────────────────────────────────────────────
        n_qc_pass = sum(1 for c in result.candidates if c.passes_qc)
        log.pipeline_end(
            n_probes=len(result.candidates),
            n_genes_found=len(genes_found),
            n_genes_not_found=len(genes_not_found),
            n_genes_no_consensus=len(result.genes_no_consensus),
            n_qc_pass=n_qc_pass,
        )

        result.success = True
        result.log_messages = log.messages
        result.log_file = log.log_file

    except Exception as e:
        log.error(f"FATAL: {str(e)}")
        result.success = False
        result.log_messages = log.messages
        result.log_file = log.log_file

    return result


# ═══════════════════════════════════════════════════════════════════
# VARIANT-SPECIFIC PIPELINE
# ═══════════════════════════════════════════════════════════════════

def run_variant_pipeline(
    variants: list[VariantSpec],
    active: ActiveRestraints,
    protocol: Protocol,
    species: str = "Homo sapiens",
    anchor_name: str = "Anchor1",
    lbar_map: dict[str, str] | None = None,
    run_blast: bool = False,
    enable_provenance: bool = True,
    transcript_source: str = "NCBI",
    local_fasta_path: str = "",
    isoform_sequences: dict[str, dict[str, str]] | None = None,
    on_progress: Callable[[str], None] | None = None,
    log_dir: str | Path | None = None,
    genome_build: str = "GRCh38",
    cancel_event: threading.Event | None = None,
) -> PipelineResult:
    """Run the variant-specific probe design pipeline.

    Generates allele-specific padlock probes with the junction locked at each
    variant position. For each variant, produces a mutant probe (and optionally
    a matched WT probe) where only the discriminatory nucleotide differs.

    Args:
        variants: List of VariantSpec from HGVS parsing
        active: Design constraints
        protocol: Ligation protocol (KOD, T4RNL2, SCRINSHOT)
        species: Species name
        anchor_name: Anchor to use
        lbar_map: Optional {gene -> lbar_sequence}
        run_blast: Run BLAST QC
        enable_provenance: Attach provenance metadata
        transcript_source: Sequence source
        local_fasta_path: Local FASTA path
        isoform_sequences: Pre-loaded sequences
        on_progress: UI callback
        log_dir: Log output directory

    Returns:
        PipelineResult with allele-specific probe candidates
    """
    result = PipelineResult()
    total_steps = 5
    log = PipelineLogger(log_dir=log_dir, on_message=on_progress)

    try:
        # ── Header ───────────────────────────────────────────────────────
        unique_genes = sorted(set(v.gene for v in variants))
        log.pipeline_start(protocol.value, species, len(unique_genes))
        log.info(f"Variant-specific mode: {len(variants)} variant(s)")
        for v in variants:
            wt_tag = " +WT" if v.generate_wt else ""
            log.info(f"  {v.hgvs}{wt_tag}")
        log.blank()

        # ── Step 1: Fetch sequences ──────────────────────────────────────
        log.step_start(1, "Fetching transcript sequences", total_steps)

        all_sequences, genes_found, genes_not_found = fetch_sequences_for_genes(
            gene_symbols=unique_genes,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            isoform_sequences=isoform_sequences,
            on_progress=lambda msg: log.info(msg),
            cancel_event=cancel_event,
        )
        result.genes_found = genes_found
        result.genes_not_found = genes_not_found

        if cancel_event and cancel_event.is_set():
            log.info("Pipeline cancelled by user.")
            result.success = False
            result.log_messages = log.messages
            return result

        if not genes_found:
            log.error("No genes found. Aborting.")
            log.step_end(1, success=False, summary="no genes resolved")
            result.success = False
            result.log_messages = log.messages
            return result

        log.step_end(1, success=True,
                     summary=f"{len(genes_found)} gene(s) found")

        # ── Step 2: Build k-mer index ────────────────────────────────────
        log.step_start(2, "Building k-mer uniqueness index", total_steps)
        kmer_index = KmerIndex(k=active.get("kmer_size"))
        n_seqs = 0
        for gene, isoforms in all_sequences.items():
            for tid, seq in isoforms.items():
                kmer_index.add_sequence(tid, seq)
                n_seqs += 1
        log.step_end(2, success=True,
                     summary=f"{kmer_index.num_kmers} k-mers from {n_seqs} seqs")

        # ── Step 3: Design variant-specific probes ───────────────────────
        log.step_start(3, "Designing allele-specific probes per variant", total_steps)

        anchor = ANCHORS.get(anchor_name, ANCHORS["Anchor1"])
        lbar_map = lbar_map or {}

        for v in variants:
            if cancel_event and cancel_event.is_set():
                break
            if v.gene not in genes_found:
                log.warning(f"{v.hgvs}: gene not found, skipping")
                continue

            # Use first transcript for this gene
            gene_seqs = all_sequences[v.gene]
            tid = list(gene_seqs.keys())[0]
            mrna = gene_seqs[tid]

            # Map CDS position to mRNA position
            mrna_pos, info_msg, ok = map_variant_to_mrna(v, mrna)
            log.info(f"{v.hgvs}: {info_msg}")

            if not ok:
                log.warning(f"  Skipping {v.hgvs} — position mapping failed")
                continue

            # Design probes with locked junction
            lbar_seq = lbar_map.get(v.gene, "N" * active.get("lbar_length"))

            probes = design_variant_probes(
                mrna_seq=mrna,
                mrna_variant_pos=mrna_pos,
                gene=v.gene,
                transcript_id=tid,
                ref_base=v.ref_base,
                alt_base=v.alt_base,
                active=active,
                protocol=protocol,
                probe_name_wt=v.probe_name_wt,
                probe_name_mut=v.probe_name_mut,
                generate_wt=v.generate_wt,
                lbar_id=v.gene,
                lbar_seq=lbar_seq,
                anchor_name=anchor_name,
                kmer_index=kmer_index,
                enable_provenance=enable_provenance,
            )

            n_mut = sum(1 for p in probes if p.target.variant_alt is not None)
            n_wt = len(probes) - n_mut
            log.gene_result(
                f"{v.probe_name_mut}",
                n_mut + n_wt,
                len(probes),
            )
            if probes:
                log.detail(f"  MUT probes: {n_mut}, WT probes: {n_wt}")

            result.candidates.extend(probes)

        log.step_end(3, success=True,
                     summary=f"{len(result.candidates)} probes designed")

        # ── Step 4: BLAST QC ─────────────────────────────────────────────
        log.step_start(4, "BLAST specificity QC", total_steps)

        if run_blast and blast_available():
            blast_pass_count = 0
            for cand in result.candidates:
                try:
                    pass5, _, hits5 = check_arm_specificity(
                        cand.arm5,
                        target_transcript_id=cand.target.transcript_id,
                        identity_threshold=active.get("blast_identity_threshold"),
                        min_aligned=active.get("blast_min_aligned_length"),
                        databases=active.get("blast_databases"),
                        use_cache=True,
                    )
                    cand.qc_report.blast_pass = pass5
                    cand.qc_report.blast_hits_arm5 = hits5

                    pass3, _, hits3 = check_arm_specificity(
                        cand.arm3,
                        target_transcript_id=cand.target.transcript_id,
                        identity_threshold=active.get("blast_identity_threshold"),
                        min_aligned=active.get("blast_min_aligned_length"),
                        databases=active.get("blast_databases"),
                        use_cache=True,
                    )
                    cand.qc_report.blast_hits_arm3 = hits3
                    cand.qc_report.blast_pass = pass5 and pass3
                    cand.blast_arm5_pass = pass5
                    cand.blast_arm3_pass = pass3
                    if pass5 and pass3:
                        blast_pass_count += 1
                except Exception as e:
                    log.warning(f"BLAST error: {e}")

            log.info(f"{blast_pass_count}/{len(result.candidates)} passed")
            log.step_end(4, success=True, summary=f"{blast_pass_count} passed")
        elif run_blast:
            log.warning("BLAST not available")
            log.step_end(4, success=False, summary="BLAST not available")
        else:
            log.info("BLAST QC skipped")
            log.step_end(4, success=True, summary="skipped")

        # ── Step 5: Assemble + summary ───────────────────────────────────
        log.step_start(5, "Assembling final probes", total_steps)

        for cand in result.candidates:
            if not cand.anchor_seq:
                cand.anchor_seq = anchor.sequence
                cand.anchor_name = anchor_name
            if enable_provenance and cand.provenance is None:
                cand.provenance = ProvenanceMetadata(
                    app_version=APP_VERSION,
                    restraints_hash=active.base.compute_hash(),
                    restraints_profile_id=active.base.id,
                    restraints_version=active.base.version,
                    transcript_source=transcript_source,
                    transcript_id=cand.target.transcript_id,
                    genome_build=genome_build,
                    design_timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                )

        # Summary table
        log.blank()
        log.table(
            ["Probe", "Allele", "Arm3", "rN", "Arm5", "Tm3", "Tm5"],
            [
                [
                    c.lbar_id,
                    "WT" if c.target.variant_alt is None else "MUT",
                    c.arm3[:8] + "..." if len(c.arm3) > 11 else c.arm3,
                    c.rn_bases,
                    c.arm5[:8] + "..." if len(c.arm5) > 11 else c.arm5,
                    f"{c.arm3_tm:.1f}",
                    f"{c.arm5_tm:.1f}",
                ]
                for c in result.candidates
            ],
        )

        log.step_end(5, success=True,
                     summary=f"{len(result.candidates)} probes assembled")

        # ── Pipeline summary ─────────────────────────────────────────────
        n_qc_pass = sum(1 for c in result.candidates if c.passes_qc)
        log.pipeline_end(
            n_probes=len(result.candidates),
            n_genes_found=len(genes_found),
            n_genes_not_found=len(genes_not_found),
            n_genes_no_consensus=0,
            n_qc_pass=n_qc_pass,
        )

        result.success = True
        result.log_messages = log.messages
        result.log_file = log.log_file

    except Exception as e:
        log.error(f"FATAL: {str(e)}")
        result.success = False
        result.log_messages = log.messages
        result.log_file = log.log_file

    return result
