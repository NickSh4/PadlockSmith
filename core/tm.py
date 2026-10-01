"""Nearest-neighbor Tm calculation with DNA/DNA, RNA/DNA hybrid, and MgCl2 support.

Supports SantaLucia 1998 (DNA/DNA), Sugimoto 1995 (RNA/DNA), and Owczarzy 2008 (Mg correction).
Default conditions: 50 mM NaCl, 200 nM oligo (per SOP).
"""
from __future__ import annotations
import math

# SantaLucia 1998 unified NN parameters (DNA/DNA)
# dH in cal/mol, dS in cal/(mol·K)
NN_PARAMS: dict[str, tuple[float, float]] = {
    "AA": (-7900, -22.2), "TT": (-7900, -22.2),
    "AT": (-7200, -20.4),
    "TA": (-7200, -21.3),
    "CA": (-8500, -22.7), "TG": (-8500, -22.7),
    "GT": (-8400, -22.4), "AC": (-8400, -22.4),
    "CT": (-7800, -21.0), "AG": (-7800, -21.0),
    "GA": (-8200, -22.2), "TC": (-8200, -22.2),
    "CG": (-10600, -27.2),
    "GC": (-9800, -24.4),
    "GG": (-8000, -19.9), "CC": (-8000, -19.9),
}

# Sugimoto 1995 RNA/DNA hybrid nearest-neighbor parameters
# Format: "rX·dY" -> (dH in kcal/mol, dS in cal/mol·K)
# Multiply kcal to cal: kcal * 1000
HYBRID_NN_PARAMS: dict[str, tuple[float, float]] = {
    # rA/dT
    "AD": (-7800, -21.9),
    # rC/dG
    "CG": (-10400, -26.0),
    # rG/dC
    "GC": (-12800, -31.9),
    # rU/dA
    "UA": (-8300, -23.0),
    # rA/dA
    "AA": (-8000, -22.5),
    # rC/dC
    "CC": (-11100, -28.4),
    # rG/dG
    "GG": (-12400, -31.5),
    # rU/dU
    "UU": (-9000, -24.7),
    # rA/dG
    "AG": (-10500, -27.8),
    # rC/dA
    "CA": (-9300, -23.2),
    # rG/dA
    "GA": (-11200, -29.7),
    # rG/dT
    "GT": (-11500, -29.2),
    # rA/dC
    "AC": (-7600, -20.0),
    # rC/dT
    "CT": (-8600, -22.6),
    # rU/dG
    "UG": (-11300, -28.8),
    # rU/dC
    "UC": (-8400, -21.3),
}

# Initiation parameters (DNA ends)
INIT_PARAMS = {
    "init_AT": (2300, 4.1),   # terminal A-T
    "init_GC": (100, -2.8),   # terminal G-C
}

# Owczarzy 2008 Mg2+ correction constants (for low Na+, high Mg2+ conditions)
OWCZARZY_CONSTANTS = {
    "a": 3.92e-5,
    "b": -9.11e-6,
    "c": 6.26e-5,
    "d": 1.42e-5,
    "e": -4.82e-4,
    "f": 5.25e-4,
    "g": 8.31e-5,
}

R = 1.987  # gas constant cal/(mol·K)


def _apply_mg_correction(tm_kelvin: float, seq: str, na_conc: float, mg_conc: float,
                         oligo_conc: float) -> float:
    """Apply Owczarzy 2008 Mg2+ correction to Tm.

    When Mg2+ is present, especially with low Na+, this correction accounts for the
    higher stability of duplexes due to Mg2+ shielding.

    Args:
        tm_kelvin: Tm in Kelvin (before Mg correction)
        seq: DNA/hybrid sequence (for GC content calculation)
        na_conc: Na+ concentration in M
        mg_conc: Mg2+ concentration in M
        oligo_conc: oligonucleotide concentration in M

    Returns:
        Tm in Kelvin with Mg2+ correction applied
    """
    if mg_conc <= 0:
        return tm_kelvin

    # Only apply correction if Mg is significant relative to Na
    if na_conc > 0:
        ratio = math.sqrt(mg_conc) / na_conc
        if ratio <= 0.22:
            return tm_kelvin

    # GC content
    n = len(seq)
    gc_count = sum(1 for c in seq if c.upper() in "GC")
    gc_fraction = gc_count / n if n > 0 else 0.0

    # Owczarzy constants
    a = OWCZARZY_CONSTANTS["a"]
    b = OWCZARZY_CONSTANTS["b"]
    c = OWCZARZY_CONSTANTS["c"]
    d = OWCZARZY_CONSTANTS["d"]
    e = OWCZARZY_CONSTANTS["e"]
    f = OWCZARZY_CONSTANTS["f"]
    g = OWCZARZY_CONSTANTS["g"]

    ln_mg = math.log(mg_conc) if mg_conc > 0 else 0.0
    ln_mg_sq = ln_mg * ln_mg

    # Correction formula (1/Tm_corrected = 1/Tm_original + delta)
    delta = (a + b * ln_mg +
             gc_fraction * (c + d * ln_mg) +
             1 / (2 * (n - 1)) * (e + f * ln_mg + g * ln_mg_sq))

    if tm_kelvin > 0:
        tm_corrected = 1.0 / (1.0 / tm_kelvin + delta)
        return tm_corrected
    return tm_kelvin


def calc_tm(seq: str, na_conc: float = 0.05, oligo_conc: float = 200e-9,
            mg_conc: float = 0.0) -> float:
    """Calculate Tm using nearest-neighbor method (SantaLucia 1998) with optional Mg correction.

    For pure DNA/DNA duplexes. Includes MgCl2 salt correction (Owczarzy 2008) when Mg is present.

    Args:
        seq: DNA sequence (5'->3'), uppercase letters (U converted to T)
        na_conc: Na+ concentration in M (default 0.05 = 50mM)
        oligo_conc: total strand concentration in M (default 200nM)
        mg_conc: Mg2+ concentration in M (default 0.0, no correction)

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
        dinuc = seq[i:i + 2]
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

    # Salt correction (SantaLucia 1998)
    dS_salt = dS + 0.368 * (n - 1) * math.log(na_conc) if na_conc > 0 else dS

    # Tm = dH / (dS + R * ln(Ct/4)) - 273.15
    Ct = oligo_conc
    denominator = dS_salt + R * math.log(Ct / 4.0) if Ct > 0 else dS_salt
    if abs(denominator) < 1e-10:
        return 0.0

    tm_kelvin = dH / denominator

    # Apply Mg correction if needed
    tm_kelvin = _apply_mg_correction(tm_kelvin, seq, na_conc, mg_conc, oligo_conc)

    tm_celsius = tm_kelvin - 273.15
    return round(tm_celsius, 1)


def calc_hybrid_tm(seq: str, target_seq: str, na_conc: float = 0.05,
                   mg_conc: float = 0.0, oligo_conc: float = 200e-9) -> float:
    """Calculate Tm for RNA/DNA hybrid using Sugimoto 1995 parameters.

    For RNA probes hybridizing to DNA targets. Uses nearest-neighbor parameters
    determined experimentally for RNA/DNA duplexes.

    Args:
        seq: RNA sequence (5'->3'), uppercase with U for uracil
        target_seq: Complementary DNA sequence (5'->3')
        na_conc: Na+ concentration in M (default 0.05 = 50mM)
        mg_conc: Mg2+ concentration in M (default 0.0, no correction)
        oligo_conc: total strand concentration in M (default 200nM)

    Returns:
        Tm in degrees Celsius
    """
    seq = seq.upper()
    target_seq = target_seq.upper().replace("U", "T")
    n = len(seq)
    if n < 2:
        return 0.0

    # Sum NN enthalpies and entropies using RNA/DNA hybrid parameters
    dH = 0.0
    dS = 0.0

    for i in range(n - 1):
        rna_base = seq[i]
        dna_base = target_seq[i + 1]  # Offset for complementarity
        dinuc = rna_base + dna_base

        # Try to find hybrid NN parameter
        if dinuc in HYBRID_NN_PARAMS:
            h, s = HYBRID_NN_PARAMS[dinuc]
            dH += h
            dS += s
        # Fallback to approximation if not found
        else:
            # Use DNA/DNA for missing pairs as conservative estimate
            dna_dinuc = rna_base + dna_base
            if dna_dinuc.replace("U", "T") in NN_PARAMS:
                h, s = NN_PARAMS[dna_dinuc.replace("U", "T")]
                dH += h
                dS += s

    # Initiation (terminal stability)
    first_rna, last_rna = seq[0], seq[-1]
    for base in [first_rna, last_rna]:
        base_upper = base.upper()
        if base_upper in "AU":
            h, s = INIT_PARAMS["init_AT"]
        else:
            h, s = INIT_PARAMS["init_GC"]
        dH += h
        dS += s

    # Salt correction (use SantaLucia approximation for Na+)
    dS_salt = dS + 0.368 * (n - 1) * math.log(na_conc) if na_conc > 0 else dS

    # Tm calculation
    Ct = oligo_conc
    denominator = dS_salt + R * math.log(Ct / 4.0) if Ct > 0 else dS_salt
    if abs(denominator) < 1e-10:
        return 0.0

    tm_kelvin = dH / denominator

    # Apply Mg correction if needed (use DNA sequence for GC content)
    tm_kelvin = _apply_mg_correction(tm_kelvin, target_seq, na_conc, mg_conc, oligo_conc)

    tm_celsius = tm_kelvin - 273.15
    return round(tm_celsius, 1)


def calc_tm_with_rn(arm_seq: str, rn_bases: str, na_conc: float = 0.05,
                    mg_conc: float = 0.0, oligo_conc: float = 200e-9) -> float:
    """Calculate Tm for a probe arm with chimeric rN suffix (DNA + RNA junction).

    For padlock probes with RNA bases at the ligation junction. Combines DNA/DNA
    nearest-neighbor parameters for the DNA arm portion and RNA/DNA parameters
    for the rN suffix junction.

    Args:
        arm_seq: DNA arm sequence (5'->3'), uppercase
        rn_bases: RNA bases at junction (e.g., "rArG"), or "" for no RNA
        na_conc: Na+ concentration in M (default 0.05 = 50mM)
        mg_conc: Mg2+ concentration in M (default 0.0, no correction)
        oligo_conc: total strand concentration in M (default 200nM)

    Returns:
        Tm in degrees Celsius
    """
    arm_seq = arm_seq.upper().replace("U", "T")
    rn_bases = rn_bases.upper()

    # If no rN suffix, just calculate DNA Tm
    if not rn_bases:
        return calc_tm(arm_seq, na_conc=na_conc, mg_conc=mg_conc, oligo_conc=oligo_conc)

    # Extract actual bases from rN notation (e.g., "rArG" -> "AG")
    rna_suffix = ""
    for char in rn_bases:
        if char in "ACGU":
            rna_suffix += char

    combined_seq = arm_seq + rna_suffix

    # Calculate as if it were DNA for most params, but account for RNA at junction
    n = len(combined_seq)
    if n < 2:
        return 0.0

    dH = 0.0
    dS = 0.0

    # DNA portion: use DNA/DNA NN parameters
    dna_portion_len = len(arm_seq)
    for i in range(dna_portion_len - 1):
        dinuc = combined_seq[i:i + 2]
        if dinuc in NN_PARAMS:
            h, s = NN_PARAMS[dinuc]
            dH += h
            dS += s

    # RNA/DNA junction: use hybrid parameters (assume target is complement)
    # For the junction between DNA and RNA, we use RNA/DNA hybrid params
    if len(arm_seq) > 0 and len(rna_suffix) > 0:
        # Transition from last DNA to first RNA
        last_dna = arm_seq[-1]
        first_rna = rna_suffix[0]
        # This represents the junction where RNA starts hybridizing
        junction_pair = first_rna + last_dna
        if junction_pair in HYBRID_NN_PARAMS:
            h, s = HYBRID_NN_PARAMS[junction_pair]
            dH += h
            dS += s

    # RNA/RNA internal pairs (if >1 RNA base)
    for i in range(len(rna_suffix) - 1):
        # For RNA/RNA we approximate with DNA/DNA parameters (conservative)
        dinuc = rna_suffix[i:i + 2]
        dinuc_as_dna = dinuc.replace("U", "T")
        if dinuc_as_dna in NN_PARAMS:
            h, s = NN_PARAMS[dinuc_as_dna]
            dH += h
            dS += s

    # Initiation (terminal stability)
    first, last = combined_seq[0], combined_seq[-1]
    for base in [first, last]:
        base_upper = base.upper()
        if base_upper in "ATU":
            h, s = INIT_PARAMS["init_AT"]
        else:
            h, s = INIT_PARAMS["init_GC"]
        dH += h
        dS += s

    # Salt correction
    dS_salt = dS + 0.368 * (n - 1) * math.log(na_conc) if na_conc > 0 else dS

    # Tm calculation
    Ct = oligo_conc
    denominator = dS_salt + R * math.log(Ct / 4.0) if Ct > 0 else dS_salt
    if abs(denominator) < 1e-10:
        return 0.0

    tm_kelvin = dH / denominator

    # Apply Mg correction (use combined sequence for GC content)
    tm_kelvin = _apply_mg_correction(tm_kelvin, combined_seq, na_conc, mg_conc, oligo_conc)

    tm_celsius = tm_kelvin - 273.15
    return round(tm_celsius, 1)


def basic_tm(seq: str) -> float:
    """Simple Wallace rule Tm (for quick estimates only).

    Quick estimate based on GC content. Does not account for sequence composition,
    salt concentration, or oligonucleotide concentration.

    Args:
        seq: DNA/RNA sequence

    Returns:
        Approximate Tm in degrees Celsius
    """
    seq = seq.upper()
    at = sum(1 for c in seq if c in "ATU")
    gc = sum(1 for c in seq if c in "GC")
    return 2 * at + 4 * gc
