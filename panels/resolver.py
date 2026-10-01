"""PanelResolver: convert a PanelSpec into ProbeTarget objects.

This module bridges the cell-type panel registry (which outputs gene symbols
and mutation descriptors) with the probe designer (which needs full mRNA
sequences and variant coordinates).

Workflow
--------
1. User selects cell types → PanelRegistry.build_panel() → PanelSpec
2. PanelResolver.resolve(panel) → list[ProbeTarget]
3. Each ProbeTarget is fed into design_probes() or design_variant_probes()

Transcript resolution uses the same transcript-fetching infrastructure
as the rest of the app (adapters.transcript_fetcher).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Callable

from data.models import ProbeTarget
from panels.registry import PanelSpec, MutationTarget


@dataclass
class ResolutionResult:
    """Outcome of resolving a PanelSpec into ProbeTargets."""
    detection_targets: list[ProbeTarget] = field(default_factory=list)
    mutation_targets: list[ProbeTarget] = field(default_factory=list)
    failed_genes: list[str] = field(default_factory=list)
    failed_mutations: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def all_targets(self) -> list[ProbeTarget]:
        return self.detection_targets + self.mutation_targets

    @property
    def n_resolved(self) -> int:
        return len(self.detection_targets) + len(self.mutation_targets)

    def summary(self) -> str:
        lines = [
            f"Resolved: {len(self.detection_targets)} detection + "
            f"{len(self.mutation_targets)} mutation targets",
        ]
        if self.failed_genes:
            lines.append(f"Failed genes: {', '.join(self.failed_genes)}")
        if self.failed_mutations:
            lines.append(f"Failed mutations: {', '.join(self.failed_mutations)}")
        for w in self.warnings:
            lines.append(f"  ⚠ {w}")
        return "\n".join(lines)


# Type alias for the transcript-fetching callback.
# Signature: (gene_symbol, species) -> (transcript_id, mrna_sequence) or None
TranscriptFetcher = Callable[[str, str], Optional[tuple[str, str]]]


class PanelResolver:
    """Convert a PanelSpec (gene symbols + mutations) into ProbeTargets.

    Parameters
    ----------
    fetch_transcript : TranscriptFetcher
        A callable that takes (gene_symbol, species) and returns
        (transcript_id, mrna_sequence) or None if not found.
        This decouples the resolver from the specific transcript
        source (NCBI, Ensembl, local FASTA, etc.).
    species : str
        Species for transcript lookup (default: "Homo sapiens").
    target_region_padding : int
        How much flanking sequence around the CDS midpoint to include
        as the initial target window for detection probes (default: 200 nt).
    """

    def __init__(
        self,
        fetch_transcript: TranscriptFetcher,
        species: str = "Homo sapiens",
        target_region_padding: int = 200,
    ):
        self._fetch = fetch_transcript
        self._species = species
        self._padding = target_region_padding

    def resolve(self, panel: PanelSpec) -> ResolutionResult:
        """Resolve a full PanelSpec into ProbeTargets.

        Detection genes get a target window around the CDS midpoint.
        Mutation targets get the variant position mapped onto the mRNA.
        """
        result = ResolutionResult()

        # ── Detection probes ──────────────────────────────────
        for gene in panel.detection_genes:
            try:
                fetched = self._fetch(gene, self._species)
                if fetched is None:
                    result.failed_genes.append(gene)
                    result.warnings.append(
                        f"No transcript found for {gene}"
                    )
                    continue

                tid, mrna = fetched
                # Target the middle of the mRNA ± padding
                mid = len(mrna) // 2
                t_start = max(0, mid - self._padding)
                t_end = min(len(mrna), mid + self._padding)

                target = ProbeTarget(
                    gene_symbol=gene,
                    transcript_id=tid,
                    mrna_sequence=mrna,
                    target_start=t_start,
                    target_end=t_end,
                )
                result.detection_targets.append(target)

            except Exception as e:
                result.failed_genes.append(gene)
                result.warnings.append(f"{gene}: {e}")

        # ── Mutation probes ───────────────────────────────────
        for mt in panel.mutation_targets:
            try:
                # Use the mutation-specific transcript if given
                gene = mt.gene
                fetched = self._fetch(gene, self._species)
                if fetched is None:
                    result.failed_mutations.append(
                        f"{gene}:{mt.variant_ref}>{mt.variant_alt}"
                    )
                    result.warnings.append(
                        f"No transcript found for mutation gene {gene}"
                    )
                    continue

                tid, mrna = fetched
                if mt.transcript_id:
                    tid = mt.transcript_id  # override with user-specified

                # For now, variant_pos in the mutation YAML is genomic-
                # relative or left unset.  If unset, the designer's
                # variant scanning mode will search for the ref→alt change.
                # If set, we pass it through directly.

                # Target window: center on variant if known, else full mRNA
                if mt.variant_pos is not None:
                    vpos = mt.variant_pos
                    t_start = max(0, vpos - self._padding)
                    t_end = min(len(mrna), vpos + self._padding)
                else:
                    t_start = 0
                    t_end = len(mrna)
                    vpos = None

                target = ProbeTarget(
                    gene_symbol=gene,
                    transcript_id=tid,
                    mrna_sequence=mrna,
                    target_start=t_start,
                    target_end=t_end,
                    variant_pos=vpos,
                    variant_ref=mt.variant_ref or None,
                    variant_alt=mt.variant_alt or None,
                )
                result.mutation_targets.append(target)

            except Exception as e:
                result.failed_mutations.append(
                    f"{mt.gene}:{mt.variant_ref}>{mt.variant_alt}"
                )
                result.warnings.append(f"{mt.gene} mutation: {e}")

        return result
