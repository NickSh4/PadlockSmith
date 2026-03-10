"""Tests for Tm calculation."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.tm import calc_tm, basic_tm


def test_tm_short_oligo():
    # 20-mer with known approximate Tm
    seq = "AGGCACTCTTGCCTACGCCA"  # from SOP KRAS example
    tm = calc_tm(seq)
    # Expected ~65-70°C for 20-mer at 50mM NaCl
    assert 55.0 < tm < 80.0, f"Tm={tm} out of expected range"


def test_tm_at_rich():
    # AT-rich should have lower Tm
    seq = "AATATATATATAATATATA"
    tm = calc_tm(seq)
    assert tm < 50.0, f"AT-rich Tm={tm} should be low"


def test_tm_gc_rich():
    # GC-rich should have higher Tm
    seq = "GCGCGCGCGCGCGCGCGCGC"
    tm = calc_tm(seq)
    assert tm > 60.0, f"GC-rich Tm={tm} should be high"


def test_tm_consistency():
    # Same sequence should give same Tm (deterministic)
    seq = "CTTGTGGTAGTTGGAGCTGA"
    tm1 = calc_tm(seq)
    tm2 = calc_tm(seq)
    assert tm1 == tm2


def test_basic_tm():
    seq = "ATGC"
    assert basic_tm(seq) == 2 * 2 + 4 * 2  # 2 AT + 2 GC = 12
