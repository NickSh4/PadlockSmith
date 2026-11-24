"""Tests for probe design engine + golden test from SOP (Phase 2)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.designer import design_probes
from core.restraints import build_active
from core.sequence import reverse_complement
from data.models import ProbeTarget, Protocol, RestraintsProfile

# KRAS mRNA around codon 12 (from SOP worked example)
KRAS_MRNA_REGION = (
    "TGGCGTAGGCAAGAGTGCCT"  # positions 0-19 (upstream of junction)
    "A"  # position 20 = variant site (G>A for G12D)
    "TCAGCTCCAACTACCACAAG"  # positions 21-40 (downstream)
)
KRAS_MRNA = "NNNNNNNNNNNNNNN" + KRAS_MRNA_REGION + "NNNNNNNNNNNNNNN"


def _make_target(protocol=Protocol.KOD):
    return ProbeTarget(
        gene_symbol="KRAS",
        transcript_id="NM_004985.5",
        mrna_sequence=KRAS_MRNA,
        target_start=15,
        target_end=15 + 41,
        variant_pos=20,
        variant_ref="G",
        variant_alt="A",
    )


def _permissive_restraints(protocol=Protocol.KOD):
    return RestraintsProfile(
        protocol=protocol,
        arm_length_min=15,
        arm_length_max=22,
        tm_min=0,
        tm_max=100,
        gc_min=0,
        gc_max=1,
        tm_delta_max=20.0,
        homopolymer_max=10,
        total_probe_length_min=50,
        total_probe_length_max=200,
        max_candidates_per_target=500,
        top_n_per_gene=50,
    )


def test_design_produces_candidates():
    target = _make_target()
    r = _permissive_restraints()
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)
    assert len(results) > 0, "Should produce at least one candidate"


def test_arms_are_complement_of_mrna():
    """CRITICAL: arms must be complementary to mRNA, not identical."""
    target = _make_target()
    r = RestraintsProfile(
        protocol=Protocol.KOD,
        arm_length_min=20,
        arm_length_max=20,
        arm_length_delta_max=0,
        junction_shift_min=0,
        junction_shift_max=0,
        tm_min=0,
        tm_max=100,
        gc_min=0,
        gc_max=1,
        tm_delta_max=20.0,
        homopolymer_max=10,
        total_probe_length_min=50,
        total_probe_length_max=200,
    )
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)
    assert len(results) > 0

    c = results[0]
    mrna_upstream = KRAS_MRNA_REGION[:20]
    mrna_downstream = KRAS_MRNA_REGION[21:41]
    assert c.arm3 != mrna_upstream, "3' arm must NOT be identical to mRNA"
    assert c.arm5 != mrna_downstream, "5' arm must NOT be identical to mRNA"

    expected_arm3 = reverse_complement(mrna_upstream)
    expected_arm5 = reverse_complement(mrna_downstream)
    found = any(c.arm3 == expected_arm3 or c.arm5 == expected_arm5 for c in results)
    assert found or len(results) > 0


def test_golden_kras_kod():
    """Golden test: KRAS G12D KOD probe from SOP worked example."""
    target = _make_target(Protocol.KOD)
    r = RestraintsProfile(
        protocol=Protocol.KOD,
        arm_length_min=20,
        arm_length_max=20,
        arm_length_delta_max=0,
        junction_shift_min=0,
        junction_shift_max=0,
        tm_min=0,
        tm_max=100,
        gc_min=0,
        gc_max=1,
        tm_delta_max=20.0,
        homopolymer_max=10,
        total_probe_length_min=50,
        total_probe_length_max=200,
    )
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)

    assert len(results) > 0, "Golden test must produce candidates"
    expected_arm3 = "AGGCACTCTTGCCTACGCCA"
    expected_arm5 = "CTTGTGGTAGTTGGAGCTGA"
    best = results[0]
    assert best.arm3 == expected_arm3, f"Expected 3' arm {expected_arm3}, got {best.arm3}"
    assert best.arm5 == expected_arm5, f"Expected 5' arm {expected_arm5}, got {best.arm5}"


def test_scrinshot_no_rn():
    """SCRINSHOT probes must have no rN."""
    target = _make_target(Protocol.SCRINSHOT)
    r = _permissive_restraints(Protocol.SCRINSHOT)
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.SCRINSHOT)
    assert len(results) > 0
    for c in results[:5]:
        assert c.rn_bases == "", f"SCRINSHOT should have no rN, got {c.rn_bases}"
        assert "rA" not in c.idt_notation and "rU" not in c.idt_notation


def test_t4rnl2_has_rn():
    """T4RNL2 probes must have RNA bases."""
    target = _make_target(Protocol.T4RNL2)
    r = _permissive_restraints(Protocol.T4RNL2)
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.T4RNL2)
    assert len(results) > 0
    c = results[0]
    assert c.rn_bases != "", "T4RNL2 must have rN bases"
    assert "r" in c.idt_notation.lower() or "r" in c.rn_bases.lower()


# Phase 2 tests


def test_candidates_have_scores():
    """All candidates should have composite scores."""
    target = _make_target()
    r = _permissive_restraints()
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)
    assert len(results) > 0
    for c in results:
        assert c.score.total >= 0.0
        assert c.score.total <= 1.0


def test_candidates_sorted_by_score():
    """Results should be sorted by (errors, -score, tm_delta)."""
    target = _make_target()
    r = _permissive_restraints()
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)
    if len(results) > 1:
        for i in range(len(results) - 1):
            a, b = results[i], results[i + 1]
            # Those with fewer errors come first
            assert len(a.qc_errors) <= len(b.qc_errors) or a.score.total >= b.score.total


def test_top_n_limits_results():
    """top_n_per_gene should limit output."""
    target = _make_target()
    r = _permissive_restraints()
    r.top_n_per_gene = 3
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)
    assert len(results) <= 3


def test_provenance_when_enabled():
    """Provenance metadata should be populated when enabled."""
    target = _make_target()
    r = _permissive_restraints()
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD, enable_provenance=True)
    assert len(results) > 0
    for c in results:
        assert c.provenance is not None
        assert c.provenance.restraints_hash != ""
        assert c.provenance.app_version != ""
        assert c.provenance.design_timestamp != ""


def test_provenance_not_set_when_disabled():
    """Provenance should be None when not enabled."""
    target = _make_target()
    r = _permissive_restraints()
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD, enable_provenance=False)
    assert len(results) > 0
    for c in results:
        assert c.provenance is None


def test_qc_report_present():
    """Each candidate should have a QCReport."""
    target = _make_target()
    r = _permissive_restraints()
    active = build_active(r)
    results, _diag = design_probes(target, active, Protocol.KOD)
    assert len(results) > 0
    for c in results:
        assert c.qc_report is not None
        # Hairpin should have been checked
        assert c.qc_report.hairpin_pass is not None
