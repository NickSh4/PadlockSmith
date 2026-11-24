"""Tests for composite scoring engine (Phase 2)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.scoring import (
    compute_score,
    rank_candidates,
    score_gc_content,
    score_specificity,
    score_structure,
    score_tm_balance,
)
from data.models import ProbeCandidate, ProbeScore, ProbeTarget, Protocol, RestraintsProfile


def _make_candidate(
    arm5_tm=65.0, arm3_tm=65.0, arm5_gc=0.50, arm3_gc=0.50, protocol=Protocol.KOD
) -> ProbeCandidate:
    target = ProbeTarget(
        gene_symbol="TEST",
        transcript_id="NM_TEST",
        mrna_sequence="A" * 100,
        target_start=0,
        target_end=40,
    )
    return ProbeCandidate(
        target=target,
        arm5="A" * 20,
        arm3="T" * 20,
        junction_pos=20,
        junction_shift=0,
        protocol=protocol,
        arm5_tm=arm5_tm,
        arm3_tm=arm3_tm,
        arm5_gc=arm5_gc,
        arm3_gc=arm3_gc,
    )


def test_tm_balance_perfect():
    r = RestraintsProfile(tm_min=60, tm_max=70, tm_delta_max=5)
    c = _make_candidate(arm5_tm=65.0, arm3_tm=65.0)
    score = score_tm_balance(c, r)
    assert score > 0.9


def test_tm_balance_worst():
    r = RestraintsProfile(tm_min=60, tm_max=70, tm_delta_max=5)
    c = _make_candidate(arm5_tm=60.0, arm3_tm=70.0)
    score = score_tm_balance(c, r)
    assert score <= 0.3


def test_tm_balance_still_ranks_when_the_filter_is_off():
    """The KOD and T4RNL2 presets set tm_delta_max=100 to switch the dTm filter off.

    Scoring must not divide by that bound. It did, which left tm_balance — the
    heaviest single weight at 0.30 — varying by under 2% of the total score across
    any arm pair a real design produces, so the top-weighted criterion could not rank.
    Both candidates here sit at the centre of the Tm range, so the centring half of
    the term cancels and only the dTm half is under test."""
    r = RestraintsProfile(tm_min=65, tm_max=75, tm_delta_max=100)
    balanced = _make_candidate(arm5_tm=70.0, arm3_tm=70.0)
    skewed = _make_candidate(arm5_tm=66.0, arm3_tm=74.0)
    spread = score_tm_balance(balanced, r) - score_tm_balance(skewed, r)
    assert spread > 0.5, f"dTm 0 C and 8 C scored {spread:.3f} apart"


def test_gc_content_centered():
    r = RestraintsProfile(gc_min=0.40, gc_max=0.60)
    c = _make_candidate(arm5_gc=0.50, arm3_gc=0.50)
    score = score_gc_content(c, r)
    assert score > 0.9


def test_gc_content_boundary():
    r = RestraintsProfile(gc_min=0.40, gc_max=0.60)
    c = _make_candidate(arm5_gc=0.40, arm3_gc=0.40)
    score = score_gc_content(c, r)
    assert score < 0.2


def test_specificity_unknown():
    r = RestraintsProfile()
    c = _make_candidate()
    score = score_specificity(c, r)
    assert score == 0.5  # Unknown = neutral


def test_specificity_pass():
    r = RestraintsProfile()
    c = _make_candidate()
    c.qc_report.blast_pass = True
    score = score_specificity(c, r)
    assert score >= 0.8


def test_structure_unknown():
    r = RestraintsProfile()
    c = _make_candidate()
    score = score_structure(c, r)
    assert score == 0.5


def test_structure_pass():
    r = RestraintsProfile()
    c = _make_candidate()
    c.qc_report.hairpin_pass = True
    score = score_structure(c, r)
    assert score == 1.0


def test_compute_score_returns_valid():
    r = RestraintsProfile(tm_min=60, tm_max=70, tm_delta_max=5, gc_min=0.4, gc_max=0.6)
    c = _make_candidate(arm5_tm=65.0, arm3_tm=65.0, arm5_gc=0.50, arm3_gc=0.50)
    score = compute_score(c, r)
    assert isinstance(score, ProbeScore)
    assert 0.0 <= score.total <= 1.0


def test_rank_candidates_orders_by_score():
    r = RestraintsProfile(tm_min=60, tm_max=70, tm_delta_max=10, gc_min=0.4, gc_max=0.6)
    c1 = _make_candidate(arm5_tm=65.0, arm3_tm=65.0, arm5_gc=0.50, arm3_gc=0.50)
    c2 = _make_candidate(arm5_tm=60.0, arm3_tm=70.0, arm5_gc=0.40, arm3_gc=0.60)
    ranked = rank_candidates([c2, c1], r)
    # c1 should score higher (better balance)
    assert ranked[0].score.total >= ranked[1].score.total


def test_rank_candidates_top_n():
    r = RestraintsProfile(tm_min=60, tm_max=70, tm_delta_max=10, gc_min=0.4, gc_max=0.6)
    candidates = [_make_candidate(arm5_tm=65.0 + i * 0.1, arm3_tm=65.0) for i in range(10)]
    ranked = rank_candidates(candidates, r, top_n=3)
    assert len(ranked) == 3
