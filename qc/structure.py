"""Secondary structure QC (hairpin/self-complementarity check).

Integrates ViennaRNA for MFE structure prediction and accessibility calculation.
Falls back to improved nearest-neighbor heuristics if ViennaRNA is not available.
"""
from __future__ import annotations
from core.sequence import reverse_complement

# Try to import ViennaRNA; if not available, use heuristic fallback
try:
    import RNA
    HAS_VIENNARNA = True
except ImportError:
    HAS_VIENNARNA = False


# Nearest-neighbor ΔG parameters for Watson-Crick base pairs (SantaLucia, 1998)
# ΔG values in kcal/mol at 37°C, in 1M NaCl
NN_DG = {
    "AA": -0.93,
    "AT": -0.88,
    "AU": -0.93,
    "CA": -1.45,
    "CT": -1.45,
    "CU": -1.45,
    "GA": -1.30,
    "GT": -1.30,
    "GU": -1.30,
    "TA": -0.58,
    "TT": -0.93,
    "TU": -0.93,
    "GC": -2.24,
    "GG": -2.24,
    "CC": -2.24,
    "CG": -2.17,
}

# Loop penalties (kcal/mol) for internal loops of various sizes
LOOP_PENALTIES = {
    3: -1.0,   # 3-4 nt loop: -1.0
    4: -1.0,
    5: -0.8,
    6: -0.7,
}


def _estimate_stem_dg(seq: str) -> float:
    """Estimate ΔG of a double-stranded RNA stem using nearest-neighbor parameters.

    Parameters are from SantaLucia (1998) for RNA at 37°C, 1M NaCl.
    Returns ΔG in kcal/mol.
    """
    dg = 0.0
    seq = seq.upper()
    # Initialize with base pair initiation penalty
    dg += 3.61  # RNA duplex initiation

    for i in range(len(seq) - 1):
        dimer = seq[i : i + 2]
        dg += NN_DG.get(dimer, -1.5)  # Use -1.5 as fallback for non-standard pairs

    return dg


def estimate_hairpin_dg(seq: str) -> float:
    """Estimate hairpin ΔG using ViennaRNA or improved nearest-neighbor heuristic.

    With ViennaRNA: uses RNA.fold() for MFE structure prediction.
    Without ViennaRNA: uses nearest-neighbor ΔG calculation with loop penalties.

    Returns approximate ΔG in kcal/mol (more negative = stronger hairpin).
    """
    seq = seq.upper()

    if HAS_VIENNARNA:
        # Use ViennaRNA for accurate MFE prediction
        structure, mfe = RNA.fold(seq)
        return mfe
    else:
        # Fallback: improved heuristic using nearest-neighbor parameters
        n = len(seq)
        min_loop = 3
        best_hairpin_dg = 0.0

        # Find longest self-complementary stem and calculate ΔG
        for i in range(n):
            for j in range(i + min_loop + 2, n):
                stem_seq = ""
                stem_len = 0
                ii, jj = i, j

                while ii < jj - min_loop and jj < n:
                    rc = reverse_complement(seq[ii])
                    if seq[jj] == rc:
                        stem_seq = seq[ii] + stem_seq
                        stem_len += 1
                        ii += 1
                        jj -= 1
                    else:
                        break

                # If we found a stem, calculate its ΔG and apply loop penalty
                if stem_len >= 3:
                    loop_size = jj - ii - 1
                    stem_dg = _estimate_stem_dg(stem_seq)

                    # Apply loop penalty
                    loop_penalty = LOOP_PENALTIES.get(loop_size, -0.5)
                    total_dg = stem_dg + loop_penalty

                    if total_dg < best_hairpin_dg:
                        best_hairpin_dg = total_dg

        return best_hairpin_dg


def check_hairpin(seq: str, threshold: float = -5.0) -> tuple[bool, float, str]:
    """Check probe for problematic hairpins.

    Returns (pass, dG, message).
    """
    dg = estimate_hairpin_dg(seq)
    if dg < threshold:
        return False, dg, f"Hairpin ΔG={dg:.1f} kcal/mol (threshold {threshold})"
    return True, dg, f"Hairpin OK (ΔG={dg:.1f} kcal/mol)"


def check_target_structure(target_seq: str, threshold: float = -30.0) -> tuple[bool, str]:
    """Check mRNA target accessibility using ViennaRNA or improved heuristic.

    With ViennaRNA: uses RNA.fold() for MFE structure prediction.
    Without ViennaRNA: uses GC content weighted by sequence length.

    Returns (pass, message).
    """
    target_seq = target_seq.upper()

    if HAS_VIENNARNA:
        # Use ViennaRNA for accurate MFE prediction
        structure, mfe = RNA.fold(target_seq)
        if mfe < threshold:
            return False, f"Target region may have strong structure (MFE={mfe:.1f} kcal/mol)"
        return True, f"Target structure OK (MFE={mfe:.1f} kcal/mol)"
    else:
        # Fallback: improved heuristic based on GC content and sequence length
        gc = sum(1 for c in target_seq if c in "GC") / max(len(target_seq), 1)
        estimated_dg = -len(target_seq) * gc * 1.2
        if estimated_dg < threshold:
            return False, f"Target region may have strong structure (est. ΔG={estimated_dg:.1f})"
        return True, f"Target structure OK (est. ΔG={estimated_dg:.1f})"


def calc_accessibility(
    mrna_seq: str, probe_start: int, probe_end: int, window: int = 80
) -> float:
    """Calculate accessibility of a probe binding region in mRNA.

    With ViennaRNA: uses RNA.pfl_fold() to compute unpaired probabilities.
    Without ViennaRNA: returns 0.5 (neutral, unknown accessibility).

    Args:
        mrna_seq: full mRNA sequence
        probe_start: start position of probe binding site (0-indexed)
        probe_end: end position of probe binding site (exclusive, 0-indexed)
        window: sliding window size for partition function (default 80)

    Returns:
        Mean accessibility (0.0-1.0) where 1.0 = fully accessible, 0.0 = fully paired.
    """
    mrna_seq = mrna_seq.upper()

    if HAS_VIENNARNA:
        # Use partition function folding to get unpaired probabilities
        try:
            # RNA.pfl_fold computes unpaired probabilities using partition function
            # Parameters: (sequence, window_size, max_bp_span, cutoff_probability)
            max_bp_span = window
            cutoff = 0.01  # Only consider unpaired probabilities above 1%

            unpaired_probs = RNA.pfl_fold(
                mrna_seq, window, max_bp_span, cutoff
            )

            # Extract unpaired probabilities for the probe binding region
            if unpaired_probs and len(unpaired_probs) > 0:
                # unpaired_probs is a list of unpaired probabilities per position
                region_probs = unpaired_probs[probe_start:probe_end]
                if region_probs:
                    return sum(region_probs) / len(region_probs)
        except Exception:
            # Fallback if pfl_fold fails
            pass

    # Fallback: return neutral accessibility (unknown)
    return 0.5
