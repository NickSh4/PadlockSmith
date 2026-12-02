"""End-to-end probe design pipeline orchestrator.

Two entry points share one set of stages:

    run_pipeline()          tiling probes across consensus regions
    run_variant_pipeline()  allele-specific probes locked to a variant

Both compose the same building blocks — fetch, k-mer index, BLAST QC,
assembly, summary — which live as ``_stage_*`` functions below. Before
this refactor the two entry points were ~70% duplicated, so every fix had
to be applied twice; that is what this structure exists to prevent.

Retrieval failure semantics
---------------------------
A gene that could not be fetched is NOT the same as a gene that does not
exist. ``PipelineResult`` therefore separates:

    genes_found       resolved to at least one validated transcript
    genes_not_found   source responded; the gene genuinely isn't there
    genes_failed      retrieval failed (rate limit, network, bad config)
                      -> {gene: reason}; these are RETRYABLE

Silently folding ``genes_failed`` into ``genes_not_found`` would let a
flaky connection produce an incomplete probe panel with no warning.
"""

from __future__ import annotations

import datetime
import threading
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from adapters.ensembl import EnsemblAdapter
from adapters.local_fasta import LocalFastaAdapter
from adapters.ncbi import NCBIRefSeqAdapter
from core.designer import design_probes, design_variant_probes
from core.errors import (
    AdapterError,
    AdapterRateLimited,
    AdapterUnavailable,
    InvalidSequenceError,
    TranscriptNotFound,
)
from core.logger import PipelineLogger
from core.regions import DesignableRegion, build_designable_regions
from core.sequence import validate_sequence
from core.variants import VariantSpec, map_variant_to_mrna
from data.models import (
    ANCHORS,
    APP_VERSION,
    ActiveRestraints,
    ProbeCandidate,
    ProbeTarget,
    Protocol,
    ProvenanceMetadata,
)
from qc.blast import blast_available, check_arms_specificity
from qc.kmer import KmerIndex

# ═══════════════════════════════════════════════════════════════════
# RESULT TYPES
# ═══════════════════════════════════════════════════════════════════


@dataclass
class PipelineResult:
    """Complete results from a pipeline run."""

    candidates: list[ProbeCandidate] = field(default_factory=list)
    genes_found: list[str] = field(default_factory=list)
    genes_not_found: list[str] = field(default_factory=list)
    genes_failed: dict[str, str] = field(default_factory=dict)
    genes_no_consensus: list[str] = field(default_factory=list)
    regions_by_gene: dict[str, list[DesignableRegion]] = field(default_factory=dict)
    log_messages: list[str] = field(default_factory=list)
    log_file: Path | None = None
    success: bool = True
    cancelled: bool = False

    @property
    def has_retryable_failures(self) -> bool:
        """True if any gene failed for a transient/config reason."""
        return bool(self.genes_failed)


@dataclass
class FetchOutcome:
    """Result of the sequence-retrieval stage."""

    sequences: dict[str, dict[str, str]] = field(default_factory=dict)
    found: list[str] = field(default_factory=list)
    not_found: list[str] = field(default_factory=list)
    failed: dict[str, str] = field(default_factory=dict)

    def __iter__(self):
        """Backwards-compatible unpacking: ``seqs, found, not_found = outcome``."""
        return iter((self.sequences, self.found, self.not_found))


# ═══════════════════════════════════════════════════════════════════
# ADAPTER SELECTION
# ═══════════════════════════════════════════════════════════════════


def _get_adapter(transcript_source: str, species: str, local_fasta_path: str):
    """Return the transcript adapter for the requested source."""
    if transcript_source == "Ensembl":
        return EnsemblAdapter()
    if transcript_source == "Local_FASTA":
        return LocalFastaAdapter(local_fasta_path)
    if transcript_source == "SeqRef":
        from adapters.seqref import SeqRefAdapter

        return SeqRefAdapter()
    # "NCBI", "NCBI_RefSeq", or anything unrecognised
    return NCBIRefSeqAdapter()


# ═══════════════════════════════════════════════════════════════════
# STAGE 1 — SEQUENCE RETRIEVAL
# ═══════════════════════════════════════════════════════════════════


def fetch_sequences_for_genes(
    gene_symbols: list[str],
    species: str,
    transcript_source: str,
    local_fasta_path: str = "",
    isoform_sequences: dict[str, dict[str, str]] | None = None,
    on_progress: Callable[[str], None] | None = None,
    on_gene_progress: Callable[[int, int], None] | None = None,
    cancel_event: threading.Event | None = None,
) -> FetchOutcome:
    """Fetch and validate transcript sequences for a list of genes.

    Distinguishes genes that are absent at the source from genes that
    could not be retrieved. Retrieval failures land in ``.failed`` with a
    human-readable reason and are retryable.

    Returns:
        FetchOutcome. Also unpacks as ``(sequences, found, not_found)``
        for backwards compatibility with older call sites.
    """
    out = FetchOutcome()

    # Pre-loaded sequences bypass the adapter entirely.
    if isoform_sequences:
        for gene, seqs in isoform_sequences.items():
            if seqs:
                out.sequences[gene] = seqs
                out.found.append(gene)

    genes_to_fetch = [g for g in gene_symbols if g not in out.found]
    if not genes_to_fetch:
        return out

    adapter = _get_adapter(transcript_source, species, local_fasta_path)

    for i, gene in enumerate(genes_to_fetch):
        if cancel_event and cancel_event.is_set():
            break
        if on_gene_progress:
            on_gene_progress(i, len(genes_to_fetch))

        try:
            records = adapter.fetch_by_gene(gene, species)
        except TranscriptNotFound:
            out.not_found.append(gene)
            if on_progress:
                on_progress(f"{gene}: not found in {transcript_source}")
            continue
        except AdapterRateLimited as e:
            reason = f"rate limited by {e.source or transcript_source}"
            if e.retry_after:
                reason += f" (retry after {e.retry_after:.0f}s)"
            out.failed[gene] = reason
            if on_progress:
                on_progress(f"{gene}: RETRYABLE, {reason}")
            continue
        except AdapterUnavailable as e:
            out.failed[gene] = str(e)
            if on_progress:
                on_progress(f"{gene}: RETRYABLE, {e}")
            continue
        except AdapterError as e:
            out.failed[gene] = str(e)
            if on_progress:
                on_progress(f"{gene}: RETRYABLE, {e}")
            continue

        if not records:
            out.not_found.append(gene)
            if on_progress:
                on_progress(f"{gene}: no transcripts returned")
            continue

        # Validate every sequence at the adapter boundary.
        validated: dict[str, str] = {}
        for r in records:
            try:
                validated[r.transcript_id] = validate_sequence(r.sequence, alphabet="dna")
            except InvalidSequenceError as e:
                if on_progress:
                    on_progress(f"Warning: {gene}/{r.transcript_id} skipped: {e}")

        if validated:
            out.sequences[gene] = validated
            out.found.append(gene)
            if on_progress:
                on_progress(f"Fetched {len(validated)} valid transcript(s) for {gene}")
        else:
            out.not_found.append(gene)
            if on_progress:
                on_progress(f"No valid transcripts for {gene} (all failed validation)")

    return out


def _stage_fetch(
    log: PipelineLogger,
    result: PipelineResult,
    step: int,
    total_steps: int,
    *,
    gene_symbols: list[str],
    species: str,
    transcript_source: str,
    local_fasta_path: str,
    isoform_sequences: dict[str, dict[str, str]] | None,
    cancel_event: threading.Event | None,
    on_gene_progress: Callable[[int, int], None] | None = None,
) -> dict[str, dict[str, str]] | None:
    """Run the fetch stage and record its outcome on ``result``.

    Returns the sequence map, or None if the run should abort.
    """
    log.step_start(step, "Fetching transcript sequences", total_steps)

    outcome = fetch_sequences_for_genes(
        gene_symbols=gene_symbols,
        species=species,
        transcript_source=transcript_source,
        local_fasta_path=local_fasta_path,
        isoform_sequences=isoform_sequences,
        on_progress=log.info,
        on_gene_progress=on_gene_progress,
        cancel_event=cancel_event,
    )
    result.genes_found = outcome.found
    result.genes_not_found = outcome.not_found
    result.genes_failed = outcome.failed

    # Surface retryable failures prominently — these are NOT absent genes.
    if outcome.failed:
        log.warning(
            f"{len(outcome.failed)} gene(s) could not be retrieved "
            f"(retryable, NOT confirmed absent):"
        )
        for gene, reason in outcome.failed.items():
            log.warning(f"  {gene}: {reason}")

    if cancel_event and cancel_event.is_set():
        log.info("Pipeline cancelled by user.")
        result.success = False
        result.cancelled = True
        result.log_messages = log.messages
        return None

    if not outcome.found:
        log.error("No genes resolved. Aborting pipeline.")
        log.step_end(step, success=False, summary="no genes resolved")
        result.success = False
        result.log_messages = log.messages
        return None

    summary = f"{len(outcome.found)} found, {len(outcome.not_found)} not found"
    if outcome.failed:
        summary += f", {len(outcome.failed)} failed"
    log.step_end(step, success=True, summary=summary)
    return outcome.sequences


# ═══════════════════════════════════════════════════════════════════
# STAGE 2 — K-MER INDEX
# ═══════════════════════════════════════════════════════════════════


def build_kmer_index(all_sequences: dict[str, dict[str, str]], k: int) -> KmerIndex:
    """{gene: {transcript: seq}} -> one index, labelled by gene: isoforms are not off-targets."""
    kmer_index = KmerIndex(k=k)
    for gene, isoforms in all_sequences.items():
        for seq in isoforms.values():
            kmer_index.add_sequence(gene, seq)
    return kmer_index


def _stage_kmer_index(
    log: PipelineLogger,
    step: int,
    total_steps: int,
    *,
    all_sequences: dict[str, dict[str, str]],
    active: ActiveRestraints,
) -> KmerIndex:
    """Build the k-mer uniqueness index over every fetched transcript."""
    log.step_start(step, "Building k-mer uniqueness index", total_steps)
    k = active.get("kmer_size")
    kmer_index = build_kmer_index(all_sequences, k)
    n_seqs = sum(len(isoforms) for isoforms in all_sequences.values())
    log.info(f"Indexed {n_seqs} transcript(s)")
    log.info(f"{kmer_index.num_kmers} unique {k}-mers")
    log.step_end(step, success=True, summary=f"{kmer_index.num_kmers} k-mers from {n_seqs} seqs")
    return kmer_index


# ═══════════════════════════════════════════════════════════════════
# STAGE 3 — BLAST SPECIFICITY QC
# ═══════════════════════════════════════════════════════════════════


def _stage_blast_qc(
    log: PipelineLogger,
    step: int,
    total_steps: int,
    *,
    candidates: list[ProbeCandidate],
    active: ActiveRestraints,
    run_blast: bool,
    all_sequences: dict[str, dict[str, str]],
    cancel_event: threading.Event | None = None,
) -> None:
    """Run BLAST specificity QC over both arms of every candidate.

    ``blast_pass`` is left as None when BLAST could not run, so an
    unknown result is never mistaken for a clean one.
    """
    log.step_start(step, "BLAST specificity QC", total_steps)

    if not run_blast:
        log.info("BLAST QC skipped (not requested)")
        log.step_end(step, success=True, summary="skipped")
        return

    if not blast_available():
        log.warning(
            "BLAST requested but blastn not found in PATH, so specificity is UNKNOWN for all probes"
        )
        log.step_end(step, success=False, summary="BLAST not available")
        return

    n_pass = n_fail = n_unknown = 0
    kwargs = dict(
        identity_threshold=active.get("blast_identity_threshold"),
        min_aligned=active.get("blast_min_aligned_length"),
        databases=active.get("blast_databases"),
        use_cache=True,
    )

    if cancel_event and cancel_event.is_set():
        log.step_end(step, success=False, summary="cancelled")
        return
    # One query per probe: the whole site it binds, arm5 + rN + arm3, as the antisense of the
    # mRNA. Per-arm queries failed 12 of 21 real KOD sites on exact 15-nt matches to one arm,
    # which can't circularise, and found nothing once an arm had a single mismatch.
    sites = [
        (
            c.arm5 + c.rn_bases[1:].replace("U", "T") + c.arm3,
            all_sequences[c.target.gene_symbol].keys(),
        )
        for c in candidates
    ]
    spans = [(len(c.arm5), len(c.arm5) + len(c.rn_bases[1:])) for c in candidates]
    log.info(
        f"BLAST: {len(sites)} probe sites against "
        f"{', '.join(kwargs['databases'] or ['refseq_mrna'])}. "
        "This can take minutes; Cancel takes effect when BLAST finishes."
    )
    # one blastn run per database, not per probe
    checked = check_arms_specificity(
        sites,
        genes=[c.target.gene_symbol for c in candidates],
        spans=spans,
        min_arm_overlap=active.get("blast_min_arm_overlap"),
        **kwargs,
    )
    for cand, (passes, msgs, hits) in zip(candidates, checked):
        cand.qc_warnings += [m for m in msgs if m.startswith("Off-target")]
        cand.qc_report.blast_hits = hits
        cand.qc_report.blast_pass = passes  # None = unknown, never read as a pass
        if passes is None:
            n_unknown += 1
        elif passes:
            n_pass += 1
        else:
            n_fail += 1

    log.info(f"{n_pass} passed, {n_fail} failed, {n_unknown} unknown")
    summary = f"{n_pass} passed"
    if n_unknown:
        summary += f", {n_unknown} UNKNOWN"
    log.step_end(step, success=True, summary=summary)


# ═══════════════════════════════════════════════════════════════════
# STAGE 4 — ASSEMBLY + PROVENANCE
# ═══════════════════════════════════════════════════════════════════


def _stage_assemble(
    log: PipelineLogger,
    step: int,
    total_steps: int,
    *,
    candidates: list[ProbeCandidate],
    active: ActiveRestraints,
    anchor_name: str,
    enable_provenance: bool,
    transcript_source: str,
    genome_build: str,
) -> None:
    """Attach anchors and provenance metadata to every candidate."""
    log.step_start(step, "Assembling final probes with anchors", total_steps)

    anchor = ANCHORS.get(anchor_name, ANCHORS["Anchor1"])
    timestamp = datetime.datetime.now(datetime.UTC).isoformat()

    for cand in candidates:
        if not cand.anchor_seq:
            cand.anchor_seq = anchor.sequence
            cand.anchor_name = anchor_name

        if not enable_provenance:
            continue

        if cand.provenance is None:
            cand.provenance = ProvenanceMetadata(
                app_version=APP_VERSION,
                restraints_hash=active.base.compute_hash(),
                restraints_profile_id=active.base.id,
                restraints_version=active.base.version,
                transcript_source=transcript_source,
                transcript_id=cand.target.transcript_id,
                genome_build=genome_build,
                design_timestamp=timestamp,
            )
        else:
            # design_probes() stamps provenance before the pipeline knows
            # the genome build or transcript source, so backfill anything
            # it could not have known. Without this the genome_build column
            # exports blank for every probe, breaking reproducibility.
            prov = cand.provenance
            if not prov.genome_build:
                prov.genome_build = genome_build
            if not prov.transcript_source:
                prov.transcript_source = transcript_source
            if not prov.transcript_id:
                prov.transcript_id = cand.target.transcript_id
            if not prov.design_timestamp:
                prov.design_timestamp = timestamp

    log.info(f"Assembled {len(candidates)} final probes")


def _log_gene_summary_table(log: PipelineLogger, candidates: list[ProbeCandidate]) -> None:
    """Emit the per-gene probe/QC-pass table."""
    summary: dict[str, list[int]] = {}
    for c in candidates:
        g = c.target.gene_symbol
        summary.setdefault(g, [0, 0])
        summary[g][0] += 1
        if c.passes_qc:
            summary[g][1] += 1
    if summary:
        log.blank()
        log.table(
            ["Gene", "Probes", "QC Pass"],
            [[g, str(v[0]), str(v[1])] for g, v in sorted(summary.items())],
        )


def _finalize(log: PipelineLogger, result: PipelineResult) -> PipelineResult:
    """Emit the closing summary and stamp the result."""
    n_qc_pass = sum(1 for c in result.candidates if c.passes_qc)
    log.pipeline_end(
        n_probes=len(result.candidates),
        n_genes_found=len(result.genes_found),
        n_genes_not_found=len(result.genes_not_found),
        n_genes_no_consensus=len(result.genes_no_consensus),
        n_qc_pass=n_qc_pass,
    )
    if result.genes_failed:
        log.warning(
            f"{len(result.genes_failed)} gene(s) failed retrieval and are "
            f"absent from this panel. Re-run them before ordering."
        )
    result.success = True
    result.log_messages = log.messages
    result.log_file = log.log_file
    return result


# ═══════════════════════════════════════════════════════════════════
# PROBE SELECTION
# ═══════════════════════════════════════════════════════════════════


def select_non_overlapping(
    candidates: list[ProbeCandidate],
    arm_length: int,
    min_spacing: int = 0,
) -> list[ProbeCandidate]:
    """Select non-overlapping probes, best-scoring first.

    Walks candidates from best to worst (fewest QC errors, then highest
    score) and keeps each one whose junction is at least
    ``2 * arm_length + 1 + min_spacing`` from every probe kept so far.

    Args:
        candidates: Scored probe candidates for a single gene.
        arm_length: Arm length used to compute the exclusion window.
        min_spacing: Extra gap required between adjacent probes (nt).

    Returns:
        Selected candidates sorted by junction position.
    """
    if not candidates:
        return []

    required_spacing = arm_length * 2 + 1 + min_spacing  # +1: the junction (rN) base
    ranked = sorted(
        candidates, key=lambda c: (len(c.qc_errors), -(c.score.total if c.score else 0.0))
    )

    selected: list[ProbeCandidate] = []
    for cand in ranked:
        if all(abs(cand.junction_pos - s.junction_pos) >= required_spacing for s in selected):
            selected.append(cand)

    selected.sort(key=lambda c: c.junction_pos)
    return selected


# ═══════════════════════════════════════════════════════════════════
# ENTRY POINT — TILING PIPELINE
# ═══════════════════════════════════════════════════════════════════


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
    on_gene_progress: Callable[[int, int], None] | None = None,
    log_dir: str | Path | None = None,
    genome_build: str = "GRCh38",
    cancel_event: threading.Event | None = None,
    kmer_index: KmerIndex | None = None,
) -> PipelineResult:
    """Design tiling padlock probes across consensus regions of each gene.

    Args:
        gene_symbols: Genes to design probes for.
        active: Design constraints (restraints profile + overrides).
        protocol: Ligation chemistry (KOD, T4RNL2, SCRINSHOT).
        species: Species name, e.g. "Homo sapiens".
        anchor_name: Anchor sequence to embed in each probe.
        lbar_map: Optional {gene -> lbar_sequence}.
        strict: Filter candidates more aggressively.
        run_blast: Run BLAST specificity QC (requires BLAST+ on PATH).
        enable_provenance: Attach provenance metadata to each probe.
        min_spacing: Minimum gap between selected probes (nt).
        max_probes_per_gene: Cap probes returned per gene.
        transcript_source: "NCBI", "Ensembl", "Local_FASTA", or "SeqRef".
        local_fasta_path: FASTA path when using Local_FASTA.
        isoform_sequences: Pre-loaded {gene -> {transcript_id -> seq}}.
        on_progress: Callback invoked with each log line.
        on_gene_progress: Called with (index, total) before each gene is fetched.
        log_dir: Directory for the structured log file.
        genome_build: Genome build recorded in provenance.
        cancel_event: Set to request cooperative cancellation.
        kmer_index: Prebuilt index (batch mode designs one gene per call but must
            still flag arms shared with the batch's other genes).

    Returns:
        PipelineResult. Check ``genes_failed`` for retryable retrieval
        errors before treating the panel as complete.
    """
    result = PipelineResult()
    total_steps = 7
    log = PipelineLogger(log_dir=log_dir, on_message=on_progress)

    try:
        log.pipeline_start(protocol.value, species, len(gene_symbols))

        # ── 1. Fetch ─────────────────────────────────────────────
        all_sequences = _stage_fetch(
            log,
            result,
            1,
            total_steps,
            gene_symbols=gene_symbols,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            isoform_sequences=isoform_sequences,
            cancel_event=cancel_event,
            on_gene_progress=on_gene_progress,
        )
        if all_sequences is None:
            return result

        # ── 2. Consensus regions ─────────────────────────────────
        log.step_start(2, "Building consensus regions across isoforms", total_steps)
        regions_by_gene: dict[str, list[DesignableRegion]] = {}
        for gene in result.genes_found:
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
        log.step_end(2, success=True, summary=f"{len(regions_by_gene)} gene(s) with regions")

        # ── 3. K-mer index ───────────────────────────────────────
        if kmer_index is None:
            kmer_index = _stage_kmer_index(
                log, 3, total_steps, all_sequences=all_sequences, active=active
            )

        # ── 4. Design candidates ─────────────────────────────────
        log.step_start(4, "Designing probe candidates per gene", total_steps)
        lbar_map = lbar_map or {}
        total_candidates = 0

        for gene in result.genes_found:
            if cancel_event and cancel_event.is_set():
                break
            if gene not in regions_by_gene:
                continue

            gene_candidates: list[ProbeCandidate] = []
            for region in regions_by_gene[gene]:
                first_transcript = region.transcript_ids[0]
                target = ProbeTarget(
                    gene_symbol=gene,
                    transcript_id=first_transcript,
                    mrna_sequence=all_sequences[gene][first_transcript],
                    target_start=region.start,
                    target_end=region.end,
                    is_control=False,
                )
                candidates, diag = design_probes(
                    target=target,
                    active=active,
                    protocol=protocol,
                    lbar_id=gene,
                    lbar_seq=lbar_map.get(gene, "N" * active.get("lbar_length")),
                    anchor_name=anchor_name,
                    strict=strict,
                    kmer_index=kmer_index,
                    enable_provenance=enable_provenance,
                    # Keep every ranked candidate: step 5 performs the
                    # spacing-aware selection and then applies the per-gene
                    # cap. Truncating to top_n here would discard spatially
                    # diverse probes before the greedy selector sees them.
                    top_n=None,
                )
                gene_candidates.extend(candidates)

                if diag and diag.get("tested", 0) > 0 and not candidates:
                    log.detail(
                        f"  {gene} region {region.start}-{region.end}: "
                        f"{diag['tested']} combos tested, rejected: "
                        f"arm_delta={diag['fail_arm_delta']}, "
                        f"GC={diag['fail_gc']}, HP={diag['fail_hp']}, "
                        f"Tm_range={diag['fail_tm_range']}, "
                        f"Tm_delta={diag['fail_tm_delta']}"
                    )

            total_candidates += len(gene_candidates)
            result.candidates.extend(gene_candidates)
            log.gene_result(gene, len(gene_candidates), len(gene_candidates))

        log.step_end(4, success=True, summary=f"{total_candidates} total candidates")

        # ── 5. Non-overlapping selection ─────────────────────────
        log.step_start(5, "Selecting non-overlapping probes (Moldia greedy)", total_steps)
        arm_len = active.get("arm_length_max")
        selected_all: list[ProbeCandidate] = []
        for gene in result.genes_found:
            gene_cands = [c for c in result.candidates if c.target.gene_symbol == gene]
            if not gene_cands:
                continue
            selected = select_non_overlapping(
                gene_cands, arm_length=arm_len, min_spacing=min_spacing
            )

            # Cap per gene. An explicit max_probes_per_gene wins; otherwise
            # fall back to the profile's top_n_per_gene so the SOP preset (and
            # the Parameters page) still governs how many probes come back.
            cap = max_probes_per_gene
            if not cap or cap <= 0:
                cap = active.get("top_n_per_gene")
            if cap and cap > 0:
                # Keep the highest-scoring probes, then restore 5'→3' order
                # so the exported panel reads along the transcript.
                selected = sorted(selected, key=lambda c: -c.score.total)[:cap]
                selected.sort(key=lambda c: c.junction_pos)
            log.gene_result(gene, len(gene_cands), len(selected))
            selected_all.extend(selected)
        result.candidates = selected_all
        log.step_end(5, success=True, summary=f"{len(selected_all)} probes selected")

        # ── 6. BLAST QC ──────────────────────────────────────────
        _stage_blast_qc(
            log,
            6,
            total_steps,
            candidates=result.candidates,
            active=active,
            run_blast=run_blast,
            all_sequences=all_sequences,
            cancel_event=cancel_event,
        )

        # ── 7. Assemble ──────────────────────────────────────────
        _stage_assemble(
            log,
            7,
            total_steps,
            candidates=result.candidates,
            active=active,
            anchor_name=anchor_name,
            enable_provenance=enable_provenance,
            transcript_source=transcript_source,
            genome_build=genome_build,
        )
        _log_gene_summary_table(log, result.candidates)
        log.step_end(7, success=True, summary=f"{len(result.candidates)} probes assembled")

        return _finalize(log, result)

    except Exception as e:  # noqa: BLE001 — top-level guard, always reported
        log.error(f"FATAL: {type(e).__name__}: {e}")
        result.success = False
        result.log_messages = log.messages
        result.log_file = log.log_file
        return result


# ═══════════════════════════════════════════════════════════════════
# ENTRY POINT — VARIANT-SPECIFIC PIPELINE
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
    on_gene_progress: Callable[[int, int], None] | None = None,
    log_dir: str | Path | None = None,
    genome_build: str = "GRCh38",
    cancel_event: threading.Event | None = None,
) -> PipelineResult:
    """Design allele-specific padlock probes locked to variant positions.

    For each variant, produces a mutant probe (and optionally a matched
    wild-type probe) whose junction sits on the discriminating base, so
    the two differ only at the interrogated nucleotide.

    Args:
        variants: Parsed HGVS variant specifications.
        active: Design constraints.
        protocol: Ligation chemistry.
        species: Species name.
        anchor_name: Anchor sequence to embed.
        lbar_map: Optional {gene -> lbar_sequence}.
        run_blast: Run BLAST specificity QC.
        enable_provenance: Attach provenance metadata.
        transcript_source: Sequence source.
        local_fasta_path: FASTA path when using Local_FASTA.
        isoform_sequences: Pre-loaded sequences.
        on_progress: Callback invoked with each log line.
        on_gene_progress: Called with (index, total) before each gene is fetched.
        log_dir: Directory for the structured log file.
        genome_build: Genome build recorded in provenance.
        cancel_event: Set to request cooperative cancellation.

    Returns:
        PipelineResult with allele-specific candidates.
    """
    if protocol == Protocol.T4RNL2:  # also stops panels saved before this rule from re-running
        raise ValueError(
            "T4RNL2 can't detect mutations: it ligates across a mismatched rN. Use KOD."
        )
    result = PipelineResult()
    total_steps = 5
    log = PipelineLogger(log_dir=log_dir, on_message=on_progress)

    try:
        unique_genes = sorted({v.gene for v in variants})
        log.pipeline_start(protocol.value, species, len(unique_genes))
        log.info(f"Variant-specific mode: {len(variants)} variant(s)")
        for v in variants:
            log.info(f"  {v.hgvs}{' +WT' if v.generate_wt else ''}")
        log.blank()

        # ── 1. Fetch ─────────────────────────────────────────────
        all_sequences = _stage_fetch(
            log,
            result,
            1,
            total_steps,
            gene_symbols=unique_genes,
            species=species,
            transcript_source=transcript_source,
            local_fasta_path=local_fasta_path,
            isoform_sequences=isoform_sequences,
            cancel_event=cancel_event,
            on_gene_progress=on_gene_progress,
        )
        if all_sequences is None:
            return result

        # ── 2. K-mer index ───────────────────────────────────────
        kmer_index = _stage_kmer_index(
            log, 2, total_steps, all_sequences=all_sequences, active=active
        )

        # ── 3. Design allele-specific probes ─────────────────────
        log.step_start(3, "Designing allele-specific probes per variant", total_steps)
        lbar_map = lbar_map or {}

        for v in variants:
            if cancel_event and cancel_event.is_set():
                break
            if v.gene not in result.genes_found:
                if v.gene in result.genes_failed:
                    log.warning(
                        f"{v.hgvs}: gene retrieval FAILED ({result.genes_failed[v.gene]}), skipping"
                    )
                else:
                    log.warning(f"{v.hgvs}: gene not found, skipping")
                continue

            gene_seqs = all_sequences[v.gene]
            # c. numbering differs between isoforms: curated NM_ first, first one whose ref base matches
            tids = sorted(gene_seqs, key=lambda t: not t.startswith("NM_"))
            for tid in tids:
                mrna = gene_seqs[tid]
                mrna_pos, info_msg, ok = map_variant_to_mrna(v, mrna)
                if ok:
                    break
            log.info(
                f"{v.hgvs}: {tid}: {info_msg}"
                if ok
                else f"{v.hgvs}: no fetched transcript matches ({len(tids)} tried); last: {info_msg}"
            )
            if not ok:
                log.warning(f"  Skipping {v.hgvs}: position mapping failed")
                continue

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
                # WT and MUT need different barcodes; missing ones stay N so IDT export refuses them.
                lbar_seq=lbar_map.get(v.probe_name_mut, "N" * active.get("lbar_length")),
                lbar_seq_wt=lbar_map.get(v.probe_name_wt, "N" * active.get("lbar_length")),
                anchor_name=anchor_name,
                kmer_index=kmer_index,
                enable_provenance=enable_provenance,
            )

            n_mut = sum(1 for p in probes if p.target.variant_alt is not None)
            log.gene_result(v.probe_name_mut, len(probes), len(probes))
            if probes:
                log.detail(f"  MUT probes: {n_mut}, WT probes: {len(probes) - n_mut}")
            result.candidates.extend(probes)

        log.step_end(3, success=True, summary=f"{len(result.candidates)} probes designed")

        # ── 4. BLAST QC ──────────────────────────────────────────
        _stage_blast_qc(
            log,
            4,
            total_steps,
            candidates=result.candidates,
            active=active,
            run_blast=run_blast,
            all_sequences=all_sequences,
            cancel_event=cancel_event,
        )

        # ── 5. Assemble ──────────────────────────────────────────
        _stage_assemble(
            log,
            5,
            total_steps,
            candidates=result.candidates,
            active=active,
            anchor_name=anchor_name,
            enable_provenance=enable_provenance,
            transcript_source=transcript_source,
            genome_build=genome_build,
        )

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
        log.step_end(5, success=True, summary=f"{len(result.candidates)} probes assembled")

        return _finalize(log, result)

    except Exception as e:  # noqa: BLE001 — top-level guard, always reported
        log.error(f"FATAL: {type(e).__name__}: {e}")
        result.success = False
        result.log_messages = log.messages
        result.log_file = log.log_file
        return result
