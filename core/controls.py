"""PNK control probe generation (Phase 2).

Generates positive control probes from housekeeping genes.
Uses the same design pipeline but with relaxed restraints for guaranteed success.
"""

from __future__ import annotations

from core.designer import design_probes
from core.restraints import build_active
from data.models import (
    ControlProbeConfig,
    ProbeCandidate,
    ProbeTarget,
    Protocol,
    RestraintsProfile,
)

# Relaxed restraints for control probes (wider windows to ensure we get hits)
CONTROL_RELAXATION = {
    "tm_min": 50.0,
    "tm_max": 85.0,
    "tm_delta_max": 15.0,
    "gc_min": 0.30,
    "gc_max": 0.70,
    "homopolymer_max": 6,
    "total_probe_length_min": 50,
    "total_probe_length_max": 150,
}


def make_control_target(
    gene_symbol: str,
    transcript_id: str,
    mrna_sequence: str,
    target_start: int,
    target_end: int,
) -> ProbeTarget:
    """Create a ProbeTarget marked as control."""
    return ProbeTarget(
        gene_symbol=gene_symbol,
        transcript_id=transcript_id,
        mrna_sequence=mrna_sequence,
        target_start=target_start,
        target_end=target_end,
        is_control=True,
    )


def design_control_probes(
    target: ProbeTarget,
    base_restraints: RestraintsProfile,
    protocol: Protocol,
    num_probes: int = 2,
    lbar_id: str = "",
    lbar_seq: str = "N" * 20,
    anchor_name: str = "Anchor1",
) -> list[ProbeCandidate]:
    """Design control probes with relaxed restraints.

    First tries with normal restraints; if too few candidates,
    relaxes constraints progressively.
    """
    # Try normal restraints first
    active = build_active(base_restraints)
    candidates, _diag = design_probes(
        target,
        active,
        protocol,
        lbar_id=lbar_id,
        lbar_seq=lbar_seq,
        anchor_name=anchor_name,
    )

    if len(candidates) >= num_probes:
        return candidates[:num_probes]

    # Relax restraints
    active_relaxed = build_active(base_restraints, CONTROL_RELAXATION)
    candidates, _diag = design_probes(
        target,
        active_relaxed,
        protocol,
        lbar_id=lbar_id,
        lbar_seq=lbar_seq,
        anchor_name=anchor_name,
    )

    return candidates[:num_probes]


def generate_all_controls(
    config: ControlProbeConfig,
    species: str,
    protocol: Protocol,
    base_restraints: RestraintsProfile,
    transcript_fetcher=None,
    lbar_seq: str = "N" * 20,
    anchor_name: str = "Anchor1",
) -> list[ProbeCandidate]:
    """Generate control probes for all configured genes.

    Args:
        config: Control probe configuration.
        species: Species name for housekeeping gene defaults.
        protocol: Protocol to use.
        base_restraints: Base restraints profile.
        transcript_fetcher: Callable(gene_symbol) -> (transcript_id, mrna_seq, start, end) or None.
        lbar_seq: Lbar sequence.
        anchor_name: Anchor name.

    Returns:
        List of control ProbeCandidate objects.
    """
    all_controls = []
    genes = config.get_all_genes(species)

    for gene in genes:
        if transcript_fetcher is None:
            continue

        result = transcript_fetcher(gene)
        if result is None:
            continue

        transcript_id, mrna_seq, start, end = result
        target = make_control_target(gene, transcript_id, mrna_seq, start, end)

        probes = design_control_probes(
            target,
            base_restraints,
            protocol,
            num_probes=config.num_per_gene,
            lbar_id=f"CTRL_{gene}",
            lbar_seq=lbar_seq,
            anchor_name=anchor_name,
        )
        all_controls.extend(probes)

    return all_controls
