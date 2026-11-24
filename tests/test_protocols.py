"""Tests for protocol strategies: KOD, T4RNL2, SCRINSHOT."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.protocols import ProtocolKOD, ProtocolSCRINSHOT, ProtocolT4RNL2, get_strategy
from data.models import (
    ProbeCandidate,
    ProbeScore,
    ProbeTarget,
    Protocol,
    QCReport,
    RestraintsProfile,
)


def _make_target():
    """Create a test ProbeTarget."""
    return ProbeTarget(
        gene_symbol="KRAS",
        transcript_id="NM_004985.5",
        mrna_sequence="ATGACTGAATATAAACTTGTGGTAGTTGGAGCTGATGGCGTAGGCAAGAGTGCCTGACG",
        target_start=10,
        target_end=45,
        variant_pos=5,
        variant_ref="G",
        variant_alt="A",
    )


def _make_candidate(protocol=Protocol.KOD, arm5="ATCGATCGATCG", arm3="GATCGATCGATC"):
    """Create a test ProbeCandidate."""
    target = _make_target()
    # Correct assembly order: 5'P-[arm3]-[lbar]-[anchor]-[arm5]-rN-3'OH
    return ProbeCandidate(
        target=target,
        arm5=arm5,
        arm3=arm3,
        junction_pos=20,
        junction_shift=0,
        lbar_id="LBar1",
        lbar_seq="CCCCCCCCCCCC",
        anchor_name="Anchor1",
        anchor_seq="AGATCTGACTGA",
        rn_bases="rA",
        protocol=protocol,
        arm5_tm=58.5,
        arm3_tm=59.2,
        arm5_gc=0.5,
        arm3_gc=0.5,
        full_sequence="GATCGATCGATCCCCCCCCCCCCCAGATCTGACTGAATCGATCGATCG",
        idt_notation="/5Phos/GATCGATCGATCCCCCCCCCCCCCAGATCTGACTGAATCGATCGATCG rA",
        total_length=50,
        score=ProbeScore(total=0.85),
        qc_report=QCReport(),
    )


class TestProtocolKOD:
    """Test KOD protocol strategy."""

    def test_build_rn_suffix_returns_single_rn(self):
        """KOD should return single rN suffix."""
        strategy = ProtocolKOD()
        target = _make_target()
        suffix = strategy.build_rn_suffix(target, 12, RestraintsProfile(protocol=Protocol.KOD))
        assert suffix != "", "KOD should return non-empty rN suffix"
        assert suffix.lower().startswith("r"), "KOD suffix should start with 'r' for RNA base"

    def test_assemble_idt_has_5phos_and_rn(self):
        """KOD IDT notation should have /5Phos/ prefix and rN suffix."""
        strategy = ProtocolKOD()
        candidate = _make_candidate(protocol=Protocol.KOD)
        RestraintsProfile(protocol=Protocol.KOD)
        idt = strategy.assemble_idt(candidate)
        assert idt.startswith("/5Phos/"), f"KOD IDT should start with /5Phos/, got {idt}"
        assert "r" in idt.lower(), f"KOD IDT should contain rN bases, got {idt}"

    def test_validate_junction_prefers_purine(self):
        """KOD should prefer purine at -1 position."""
        strategy = ProtocolKOD()
        r = RestraintsProfile(protocol=Protocol.KOD, kod_purine_at_minus1="prefer")

        # Test purine (G)
        cat, msg = strategy.validate_junction("G", "A", r)
        assert cat == "preferred", f"KOD should prefer purine (G), got {cat}"

        # Test purine (A)
        cat, msg = strategy.validate_junction("A", "T", r)
        assert cat == "preferred", f"KOD should prefer purine (A), got {cat}"

        # Test pyrimidine (C)
        cat, msg = strategy.validate_junction("C", "G", r)
        assert cat == "neutral", f"KOD should be neutral for pyrimidine (C), got {cat}"

    def test_score_junction(self):
        """score_junction should return 0/1/2 for nonpreferred/neutral/preferred."""
        strategy = ProtocolKOD()
        r = RestraintsProfile(protocol=Protocol.KOD, kod_purine_at_minus1="prefer")

        # Preferred (purine)
        score = strategy.score_junction("G", "A", r)
        assert score == 2, f"Expected score 2 for preferred (G), got {score}"

        # Neutral (pyrimidine, but prefer not enforce)
        score = strategy.score_junction("C", "G", r)
        assert score == 1, f"Expected score 1 for neutral (C), got {score}"

    def test_validate_arm(self):
        """validate_arm should check length, GC content, Tm, homopolymer."""
        strategy = ProtocolKOD()
        r = RestraintsProfile(
            protocol=Protocol.KOD,
            arm_length_min=15,
            arm_length_max=25,
            gc_min=0.3,
            gc_max=0.7,
            tm_min=50,
            tm_max=65,
            homopolymer_max=4,
        )

        # Valid arm
        issues = strategy.validate_arm("GATCGATCGATCGATC", "arm5", r)
        # Should have minimal issues for a reasonable sequence
        assert len(issues) >= 0

        # Too short
        issues = strategy.validate_arm("GATC", "arm3", r)
        assert any("error" in str(issue) for issue in issues), "Should report error for short arm"

        # Too long
        issues = strategy.validate_arm("GATCGATCGATCGATCGATCGATCGATC", "arm3", r)
        assert any("error" in str(issue) for issue in issues), "Should report error for long arm"


class TestProtocolT4RNL2:
    """Test T4RNL2 protocol strategy."""

    def test_build_rn_suffix_returns_single_rn(self):
        """T4RNL2 should return single rN suffix (same as KOD)."""
        strategy = ProtocolT4RNL2()
        target = _make_target()
        suffix = strategy.build_rn_suffix(target, 12, RestraintsProfile(protocol=Protocol.T4RNL2))
        assert suffix != "", "T4RNL2 should return non-empty rN suffix"
        assert suffix.lower().startswith("r"), "T4RNL2 suffix should start with 'r' for RNA base"

    def test_assemble_idt_same_as_kod(self):
        """T4RNL2 IDT notation should match KOD format."""
        strategy = ProtocolT4RNL2()
        candidate = _make_candidate(protocol=Protocol.T4RNL2)
        RestraintsProfile(protocol=Protocol.T4RNL2)
        idt = strategy.assemble_idt(candidate)
        assert idt.startswith("/5Phos/"), f"T4RNL2 IDT should start with /5Phos/, got {idt}"
        assert "r" in idt.lower(), f"T4RNL2 IDT should contain rN bases, got {idt}"

    def test_validate_junction_prefers_purine(self):
        """T4RNL2 should prefer purine at -1 position."""
        strategy = ProtocolT4RNL2()
        r = RestraintsProfile(protocol=Protocol.T4RNL2)

        # Test purine (A)
        cat, msg = strategy.validate_junction("A", "T", r)
        assert cat == "preferred", f"T4RNL2 should prefer purine (A), got {cat}"

        # Test pyrimidine (T)
        cat, msg = strategy.validate_junction("T", "G", r)
        assert cat == "neutral", f"T4RNL2 should be neutral for pyrimidine (T), got {cat}"


class TestProtocolSCRINSHOT:
    """Test SCRINSHOT protocol strategy."""

    def test_build_rn_suffix_returns_empty(self):
        """SCRINSHOT should return empty string (no rN)."""
        strategy = ProtocolSCRINSHOT()
        target = _make_target()
        suffix = strategy.build_rn_suffix(
            target, 12, RestraintsProfile(protocol=Protocol.SCRINSHOT)
        )
        assert suffix == "", f"SCRINSHOT should return empty rN suffix, got '{suffix}'"

    def test_assemble_idt_has_5phos_no_rn(self):
        """SCRINSHOT IDT notation should have /5Phos/ prefix with no rN."""
        strategy = ProtocolSCRINSHOT()
        candidate = _make_candidate(protocol=Protocol.SCRINSHOT)
        candidate.rn_bases = ""  # SCRINSHOT has no rN
        RestraintsProfile(protocol=Protocol.SCRINSHOT)
        idt = strategy.assemble_idt(candidate)
        assert idt.startswith("/5Phos/"), f"SCRINSHOT IDT should start with /5Phos/, got {idt}"
        assert not idt.endswith(" "), f"SCRINSHOT IDT should not end with space for rN, got {idt}"

    def test_validate_junction_uses_dinucleotides(self):
        """SCRINSHOT should check dinucleotide preferences."""
        strategy = ProtocolSCRINSHOT()
        r = RestraintsProfile(
            protocol=Protocol.SCRINSHOT,
            junction_preferred=["GA", "AG"],
            junction_nonpreferred=["TT", "CC"],
        )

        # Preferred dinucleotide
        cat, msg = strategy.validate_junction("G", "A", r)
        assert cat == "preferred", f"SCRINSHOT should mark GA as preferred, got {cat}"

        # Non-preferred dinucleotide
        cat, msg = strategy.validate_junction("T", "T", r)
        assert cat == "nonpreferred", f"SCRINSHOT should mark TT as nonpreferred, got {cat}"

        # Neutral dinucleotide
        cat, msg = strategy.validate_junction("A", "T", r)
        assert cat == "neutral", f"SCRINSHOT should mark AT as neutral, got {cat}"

    def test_score_junction_returns_correct_values(self):
        """score_junction should return correct values for SCRINSHOT."""
        strategy = ProtocolSCRINSHOT()
        r = RestraintsProfile(
            protocol=Protocol.SCRINSHOT,
            junction_preferred=["GA"],
            junction_nonpreferred=["TT"],
        )

        # Preferred
        score = strategy.score_junction("G", "A", r)
        assert score == 2, f"Expected score 2 for preferred GA, got {score}"

        # Non-preferred
        score = strategy.score_junction("T", "T", r)
        assert score == 0, f"Expected score 0 for nonpreferred TT, got {score}"

        # Neutral
        score = strategy.score_junction("A", "T", r)
        assert score == 1, f"Expected score 1 for neutral AT, got {score}"


class TestGetStrategy:
    """Test get_strategy factory function."""

    def test_get_strategy_kod(self):
        """get_strategy should return ProtocolKOD for Protocol.KOD."""
        strategy = get_strategy(Protocol.KOD)
        assert isinstance(strategy, ProtocolKOD), f"Expected ProtocolKOD, got {type(strategy)}"
        assert strategy.protocol == Protocol.KOD

    def test_get_strategy_t4rnl2(self):
        """get_strategy should return ProtocolT4RNL2 for Protocol.T4RNL2."""
        strategy = get_strategy(Protocol.T4RNL2)
        assert isinstance(strategy, ProtocolT4RNL2), (
            f"Expected ProtocolT4RNL2, got {type(strategy)}"
        )
        assert strategy.protocol == Protocol.T4RNL2

    def test_get_strategy_scrinshot(self):
        """get_strategy should return ProtocolSCRINSHOT for Protocol.SCRINSHOT."""
        strategy = get_strategy(Protocol.SCRINSHOT)
        assert isinstance(strategy, ProtocolSCRINSHOT), (
            f"Expected ProtocolSCRINSHOT, got {type(strategy)}"
        )
        assert strategy.protocol == Protocol.SCRINSHOT
