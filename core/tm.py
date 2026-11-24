"""Nearest-neighbor Tm calculation (SantaLucia 1998).

calc_tm: SantaLucia 1998 at 50 mM Na+, 200 nM oligo (quick, buffer-free estimate).
arm_tm: what probe design uses; Biopython Tm_NN at the buffer of the restraints profile.
"""

from __future__ import annotations

import math

from core.sequence import reverse_complement

# SantaLucia 1998 unified NN parameters (DNA/DNA)
# dH in cal/mol, dS in cal/(mol·K)
NN_PARAMS: dict[str, tuple[float, float]] = {
    "AA": (-7900, -22.2),
    "TT": (-7900, -22.2),
    "AT": (-7200, -20.4),
    "TA": (-7200, -21.3),
    "CA": (-8500, -22.7),
    "TG": (-8500, -22.7),
    "GT": (-8400, -22.4),
    "AC": (-8400, -22.4),
    "CT": (-7800, -21.0),
    "AG": (-7800, -21.0),
    "GA": (-8200, -22.2),
    "TC": (-8200, -22.2),
    "CG": (-10600, -27.2),
    "GC": (-9800, -24.4),
    "GG": (-8000, -19.9),
    "CC": (-8000, -19.9),
}

# Initiation parameters
INIT_PARAMS = {
    "init_AT": (2300, 4.1),  # terminal A-T
    "init_GC": (100, -2.8),  # terminal G-C
}

R = 1.987  # gas constant cal/(mol·K)


def calc_tm(seq: str, na_conc: float = 0.05, oligo_conc: float = 200e-9) -> float:
    """Calculate Tm using nearest-neighbor method (SantaLucia 1998).

    Args:
        seq: DNA sequence (5'->3'), uppercase letters
        na_conc: Na+ concentration in M (default 0.05 = 50mM)
        oligo_conc: total strand concentration in M (default 200nM)

    Returns:
        Tm in degrees Celsius
    """
    seq = seq.upper().replace("U", "T")
    n = len(seq)
    if n < 2:
        return 0.0

    # Sum NN enthalpies and entropies
    dH = 0.0
    dS = 0.0

    for i in range(n - 1):
        dinuc = seq[i : i + 2]
        if dinuc in NN_PARAMS:
            h, s = NN_PARAMS[dinuc]
            dH += h
            dS += s

    # Initiation
    first, last = seq[0], seq[-1]
    for base in [first, last]:
        if base in "AT":
            h, s = INIT_PARAMS["init_AT"]
        else:
            h, s = INIT_PARAMS["init_GC"]
        dH += h
        dS += s

    # Self-complementary correction
    # For probes, assume non-self-complementary (Ct = oligo_conc / 4)
    Ct = oligo_conc

    # Salt correction (SantaLucia 1998)
    dS_salt = dS + 0.368 * (n - 1) * math.log(na_conc)

    # Tm = dH / (dS + R * ln(Ct/4)) - 273.15
    denominator = dS_salt + R * math.log(Ct / 4.0)
    if abs(denominator) < 1e-10:
        return 0.0

    tm = dH / denominator - 273.15
    return round(tm, 1)


def arm_tm(seq: str, r) -> float:
    """Arm Tm at the buffer of restraints profile r.

    Tm_NN with Owczarzy 2008 salt correction (saltcorr=7), then formamide (0.65 C/%) and
    DMSO (0.75 C/%). KOD and T4RNL2 arms bind the mRNA itself, so they use Sugimoto 1995
    RNA/DNA parameters, which Biopython takes as the RNA strand. SCRINSHOT keeps DNA_NN3:
    its Tm window is copied from Oligo Designer Toolsuite, which computes with that table.
    """
    from Bio.SeqUtils import MeltingTemp as mt

    seq = seq.upper().replace("U", "T")
    rna_target = getattr(getattr(r, "protocol", None), "value", "") in ("KOD", "T4RNL2")
    tm = mt.Tm_NN(
        reverse_complement(seq) if rna_target else seq,
        nn_table=mt.R_DNA_NN1 if rna_target else mt.DNA_NN3,
        dnac1=r.oligo_conc * 1e9,
        dnac2=0,
        saltcorr=7,
        Na=r.na_conc * 1000,
        K=r.k_conc * 1000,
        Tris=r.tris_conc * 1000,
        Mg=r.mg_conc * 1000,
        dNTPs=0,
    )
    corrected = mt.chem_correction(tm, DMSO=r.dmso_pct, fmd=r.formamide_pct, fmdmethod=1)
    return round(float(corrected), 1)


def basic_tm(seq: str) -> float:
    """Simple Wallace rule Tm (for quick estimates only)."""
    seq = seq.upper()
    at = sum(1 for c in seq if c in "AT")
    gc = sum(1 for c in seq if c in "GC")
    return 2 * at + 4 * gc
