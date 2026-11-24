"""Tests for Tm calculation."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.tm import basic_tm, calc_tm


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


def test_arm_tm_uses_profile_buffer():
    from dataclasses import replace

    from core.tm import arm_tm
    from data.models import RestraintsProfile

    seq = "ATCGATCGATCGATCGATCG"
    r = RestraintsProfile(formamide_pct=10.0)
    assert abs(arm_tm(seq, replace(r, formamide_pct=0)) - arm_tm(seq, r) - 6.5) <= 0.1
    assert arm_tm(seq, replace(r, na_conc=1.0)) > arm_tm(seq, r)


def test_rna_binding_arms_use_rna_dna_parameters():
    """KOD/T4RNL2 arms bind mRNA: Sugimoto RNA/DNA values on the mRNA strand; SCRINSHOT keeps DNA_NN3."""
    from Bio.SeqUtils import MeltingTemp as mt

    from core.sequence import reverse_complement
    from core.tm import arm_tm
    from data.models import Protocol, RestraintsProfile

    arm = "CTTCCTCTTCCCTTCT"  # purine-rich mRNA target: 52.6 C RNA/DNA vs 42.0 C DNA/DNA
    kw = dict(dnac1=10, dnac2=0, saltcorr=7, Na=50, K=0, Tris=0, Mg=0, dNTPs=0)
    rna_dna = round(mt.Tm_NN(reverse_complement(arm), nn_table=mt.R_DNA_NN1, **kw), 1)
    dna_dna = round(mt.Tm_NN(arm, nn_table=mt.DNA_NN3, **kw), 1)
    assert rna_dna != dna_dna  # the test would pass trivially otherwise
    buffer = dict(oligo_conc=10e-9, na_conc=0.05, k_conc=0, tris_conc=0, mg_conc=0, dmso_pct=0)
    for proto in (Protocol.KOD, Protocol.T4RNL2):
        assert arm_tm(arm, RestraintsProfile(protocol=proto, **buffer)) == rna_dna
    assert arm_tm(arm, RestraintsProfile(protocol=Protocol.SCRINSHOT, **buffer)) == dna_dna
