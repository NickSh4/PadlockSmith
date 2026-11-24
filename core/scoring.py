"""Composite scoring engine for probe candidates (Phase 2).

Replaces first-valid selection with weighted multi-criteria scoring.
Each sub-score is normalized to [0, 1] and multiplied by user-editable weights.
"""

from __future__ import annotations

from core.protocols import get_strategy
from data.models import ProbeCandidate, ProbeScore, RestraintsProfile

# tm_delta_max is the hard filter bound, and the KOD and T4RNL2 presets set it to 100 to
# switch that filter off; dividing by 100 left this term flat. 3 C is the arm-to-arm match
# all three protocols ask for. min(): a preset tighter than 3 C keeps its own scale.
_TM_DELTA_SCALE = 3.0


def score_tm_balance(c: ProbeCandidate, r: RestraintsProfile) -> float:
    """Score Tm balance: 1.0 = perfect match, 0.0 at _TM_DELTA_SCALE or a tighter filter."""
    delta = abs(c.arm5_tm - c.arm3_tm)
    scale = min(r.tm_delta_max, _TM_DELTA_SCALE)
    if scale <= 0:
        return 1.0 if delta == 0 else 0.0
    score = max(0.0, 1.0 - delta / scale)
    # Also score how centered the Tms are within the range
    mid_tm = (r.tm_min + r.tm_max) / 2.0
    tm_range = (r.tm_max - r.tm_min) / 2.0
    if tm_range > 0:
        avg_tm = (c.arm5_tm + c.arm3_tm) / 2.0
        center_score = max(0.0, 1.0 - abs(avg_tm - mid_tm) / tm_range)
        score = 0.7 * score + 0.3 * center_score
    return score


def score_gc_content(c: ProbeCandidate, r: RestraintsProfile) -> float:
    """Score GC content: 1.0 = ideal center of range, 0.0 = at boundary."""
    mid_gc = (r.gc_min + r.gc_max) / 2.0
    gc_range = (r.gc_max - r.gc_min) / 2.0
    if gc_range <= 0:
        return 1.0
    avg_gc = (c.arm5_gc + c.arm3_gc) / 2.0
    return max(0.0, 1.0 - abs(avg_gc - mid_gc) / gc_range)


def score_junction_quality(c: ProbeCandidate, r: RestraintsProfile) -> float:
    """Score junction using protocol strategy. 1.0=preferred, 0.5=neutral, 0.0=nonpreferred."""
    strategy = get_strategy(c.protocol)
    if not c.arm3 or not c.arm5:
        return 0.0
    # arm5[-1] = base before rN (probe 3' end), arm3[0] = base after 5'-P
    raw = strategy.score_junction(c.arm5[-1], c.arm3[0], r)
    return raw / 2.0  # 2=preferred -> 1.0, 1=neutral -> 0.5, 0=nonpreferred -> 0.0


def score_specificity(c: ProbeCandidate, r: RestraintsProfile) -> float:
    """Score specificity from QC report. 1.0=no off-targets, 0.0=many off-targets."""
    qc = c.qc_report
    if qc.kmer_pass is None and qc.blast_pass is None:
        return 0.5  # Unknown, neutral score
    score = 1.0
    # k-mer penalty
    if qc.kmer_pass is False:
        total_hits = qc.kmer_hits_arm5 + qc.kmer_hits_arm3
        max_tolerable = r.kmer_max_hits * 2
        score *= max(0.0, 1.0 - total_hits / max(max_tolerable * 3, 1))
    # BLAST penalty
    if qc.blast_pass is False:
        total_hits = qc.blast_hits_arm5 + qc.blast_hits_arm3
        score *= max(0.0, 1.0 - total_hits / 10.0)
    if qc.blast_pass is True:
        score = max(score, 0.8)
    return score


def score_structure(c: ProbeCandidate, r: RestraintsProfile) -> float:
    """Score secondary structure. 1.0=no hairpin, 0.0=strong hairpin."""
    qc = c.qc_report
    if qc.hairpin_pass is None:
        return 0.5  # Unknown
    if qc.hairpin_pass:
        return 1.0
    # Scale by how far below threshold
    if r.hairpin_dg_threshold != 0:
        ratio = qc.hairpin_dg / r.hairpin_dg_threshold
        return max(0.0, min(1.0, 2.0 - ratio))  # dg worse than threshold -> low score
    return 0.0


def compute_score(c: ProbeCandidate, r: RestraintsProfile) -> ProbeScore:
    """Compute composite score for a candidate using restraints weights."""
    w = r.weights
    s_tm = score_tm_balance(c, r)
    s_gc = score_gc_content(c, r)
    s_jq = score_junction_quality(c, r)
    s_sp = score_specificity(c, r)
    s_st = score_structure(c, r)

    total = (
        w.tm_balance * s_tm
        + w.gc_content * s_gc
        + w.junction_quality * s_jq
        + w.specificity * s_sp
        + w.structure * s_st
    )

    return ProbeScore(
        tm_balance=round(s_tm, 4),
        gc_content=round(s_gc, 4),
        junction_quality=round(s_jq, 4),
        specificity=round(s_sp, 4),
        structure=round(s_st, 4),
        total=round(total, 4),
    )


def rank_candidates(
    candidates: list[ProbeCandidate],
    r: RestraintsProfile,
    top_n: int | None = None,
) -> list[ProbeCandidate]:
    """Score, sort (best first), and optionally truncate candidates."""
    for c in candidates:
        c.score = compute_score(c, r)

    candidates.sort(
        key=lambda c: (
            len(c.qc_errors),  # errors first
            -c.score.total,  # then by composite score desc
            abs(c.arm5_tm - c.arm3_tm),  # tiebreak by Tm balance
        )
    )

    if top_n and top_n > 0:
        return candidates[:top_n]
    return candidates
