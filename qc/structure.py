"""Secondary structure QC (hairpin/self-complementarity check).

Uses a simple heuristic when external tools (Mfold/RNAfold) are not available.
"""

from __future__ import annotations

from core.sequence import reverse_complement


def estimate_hairpin_dg(seq: str) -> float:
    """Estimate hairpin ΔG using a simple sliding-window self-complement check.

    This is a rough heuristic. For production, integrate with OligoAnalyzer or RNAfold.
    Returns approximate ΔG in kcal/mol (more negative = stronger hairpin).
    """
    seq = seq.upper()
    n = len(seq)
    min_loop = 3
    max_stem = 0

    # Find longest self-complementary stem
    for i in range(n):
        for j in range(i + min_loop + 2, n):
            stem_len = 0
            ii, jj = i, j
            while ii < jj - min_loop and jj < n:
                rc = reverse_complement(seq[ii])
                if seq[jj] == rc:
                    stem_len += 1
                    ii += 1
                    jj -= 1
                else:
                    break
            max_stem = max(max_stem, stem_len)

    # Rough ΔG estimate: ~-1.5 kcal/mol per base pair in stem
    if max_stem < 3:
        return 0.0
    # +4.0: closing a hairpin loop costs ~3.5-4.5 kcal/mol, which offsets short stems.
    return -1.5 * max_stem + 4.0


def check_hairpin(seq: str, threshold: float = -5.0) -> tuple[bool, float, str]:
    """Check probe for problematic hairpins.

    Returns (pass, dG, message).
    """
    dg = estimate_hairpin_dg(seq)
    # Inclusive: -1.5 * stem + 4.0 lands bit-exactly on -5.0 for a 6-bp stem, which is
    # the default threshold, so a strict < let every 6-bp hairpin through. Reachable dG
    # values are 0.0, -0.5, -2.0, -3.5, -5.0, -6.5..., so ties are the norm here.
    if dg <= threshold:
        return False, dg, f"Hairpin ΔG={dg:.1f} kcal/mol (threshold {threshold})"
    return True, dg, f"Hairpin OK (ΔG={dg:.1f} kcal/mol)"


def check_target_structure(target_seq: str, threshold: float = -30.0) -> tuple[bool, str]:
    """Rough check of mRNA target accessibility.

    TODO: Integrate RNAfold for proper mRNA structure prediction.
    """
    # Simple heuristic based on GC content and length
    gc = sum(1 for c in target_seq.upper() if c in "GC") / max(len(target_seq), 1)
    estimated_dg = -len(target_seq) * gc * 1.2  # very rough
    if estimated_dg < threshold:
        return False, f"Target region may have strong structure (est. ΔG={estimated_dg:.1f})"
    return True, f"Target structure OK (est. ΔG={estimated_dg:.1f})"
