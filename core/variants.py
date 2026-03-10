"""Variant parsing and CDS→mRNA position mapping for allele-specific padlock probes.

Supports HGVS coding DNA notation (c.35G>A) and structured input.
For KOD protocol, the variant base sits at the junction gap (rN position).
For T4RNL2, the variant is at the chimeric rN position.
For SCRINSHOT, the variant is at the arm terminal base.
"""
from __future__ import annotations
import re
from dataclasses import dataclass, field
from typing import Optional


@dataclass
class VariantSpec:
    """A single nucleotide variant specification."""
    gene: str
    cds_pos: int              # 1-based CDS position (c. number)
    ref_base: str             # Reference base on coding DNA strand
    alt_base: str             # Alternate base on coding DNA strand
    protein_change: str = ""  # e.g. "p.G12D" (informational)
    codon: int = 0            # Codon number (informational)
    generate_wt: bool = True  # Also generate wildtype probe

    @property
    def hgvs(self) -> str:
        """Return HGVS-style string."""
        s = f"{self.gene} c.{self.cds_pos}{self.ref_base}>{self.alt_base}"
        if self.protein_change:
            s += f" ({self.protein_change})"
        return s

    @property
    def probe_name_wt(self) -> str:
        return f"{self.gene}_WT_c{self.cds_pos}"

    @property
    def probe_name_mut(self) -> str:
        if self.protein_change:
            aa_change = self.protein_change.replace("p.", "")
            return f"{self.gene}_{aa_change}_c{self.cds_pos}"
        return f"{self.gene}_c{self.cds_pos}{self.ref_base}>{self.alt_base}"


# ── HGVS parser ─────────────────────────────────────────────────

# Pattern: GENE c.POSref>alt  optional ; p.XXX
_HGVS_PATTERN = re.compile(
    r"""
    ^\s*
    (?P<gene>[A-Za-z0-9_.-]+)     # Gene symbol
    \s+
    (?:kodon\s+\d+\s*)?            # Optional "kodon N" (Swedish/English)
    (?:codon\s+\d+\s*)?            # Optional "codon N"
    \(?                             # Optional opening paren
    \s*c\.(?P<pos>\d+)             # CDS position
    (?P<ref>[ACGT])                # Reference base
    \s*>\s*                        # Arrow
    (?P<alt>[ACGT])                # Alternate base
    \s*;?\s*                       # Optional semicolon
    (?:p\.(?P<protein>[A-Za-z0-9.]+))? # Optional protein change
    \)?                             # Optional closing paren
    \s*\.?\s*$                      # Optional trailing period
    """,
    re.VERBOSE | re.IGNORECASE,
)

# Simpler pattern: GENE c.POSref>alt
_SIMPLE_PATTERN = re.compile(
    r"""
    ^\s*
    (?P<gene>[A-Za-z0-9_.-]+)
    \s+c\.(?P<pos>\d+)
    (?P<ref>[ACGT])
    \s*>\s*
    (?P<alt>[ACGT])
    \s*$
    """,
    re.VERBOSE | re.IGNORECASE,
)


def parse_hgvs_line(line: str) -> Optional[VariantSpec]:
    """Parse a single HGVS-style line into a VariantSpec.

    Accepts formats:
        KRAS c.35G>A
        KRAS c.35G>A; p.G12D
        KRAS kodon 12 (c.35G>A; p.G12D).
        KRAS codon 12 (c.34G>T; p.G12C)
    """
    line = line.strip()
    if not line or line.startswith("#"):
        return None

    m = _HGVS_PATTERN.match(line)
    if not m:
        m = _SIMPLE_PATTERN.match(line)
    if not m:
        return None

    gene = m.group("gene").upper()
    cds_pos = int(m.group("pos"))
    ref = m.group("ref").upper()
    alt = m.group("alt").upper()
    protein = m.group("protein") if "protein" in m.groupdict() and m.group("protein") else ""

    # Infer codon number from CDS position (1-indexed, 3 bases per codon)
    codon = (cds_pos - 1) // 3 + 1

    return VariantSpec(
        gene=gene,
        cds_pos=cds_pos,
        ref_base=ref,
        alt_base=alt,
        protein_change=f"p.{protein}" if protein and not protein.startswith("p.") else protein,
        codon=codon,
    )


def parse_hgvs_batch(text: str) -> tuple[list[VariantSpec], list[str]]:
    """Parse multiple HGVS lines. Returns (variants, error_lines)."""
    variants = []
    errors = []
    for line in text.strip().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        v = parse_hgvs_line(line)
        if v:
            variants.append(v)
        else:
            errors.append(line)
    return variants, errors


# ── CDS → mRNA position mapping ──────────────────────────────────

def find_cds_start_with_context(mrna_seq: str, gene: str = "") -> tuple[Optional[int], str]:
    """Find CDS start with additional context/confidence info.

    Returns (cds_start_index, method_description).
    """
    seq = mrna_seq.upper()

    # Strategy 1: Look for Kozak-like context around ATG
    # Kozak consensus: [A/G]ccATGG
    best_pos = None
    best_score = -1

    for i in range(len(seq) - 2):
        if seq[i:i + 3] != "ATG":
            continue

        score = 0
        # Position -3 from A: strong Kozak has A or G
        if i >= 3 and seq[i - 3] in "AG":
            score += 3
        # Position +4 from A (= +1 from G): strong Kozak has G
        if i + 3 < len(seq) and seq[i + 3] == "G":
            score += 2
        # Earlier ATG = more likely to be real start
        score += max(0, 10 - i // 100)

        if score > best_score:
            best_score = score
            best_pos = i

    if best_pos is not None:
        return best_pos, f"ATG at pos {best_pos} (Kozak score {best_score})"

    # Fallback: first ATG
    idx = seq.find("ATG")
    if idx >= 0:
        return idx, f"First ATG at pos {idx} (no Kozak context)"

    return None, "No ATG found in sequence"


def cds_pos_to_mrna_pos(cds_pos: int, cds_start: int) -> int:
    """Convert 1-based CDS position to 0-based mRNA position.

    Args:
        cds_pos: 1-based CDS position (from HGVS c. notation)
        cds_start: 0-based mRNA index of the CDS start codon 'A'

    Returns:
        0-based mRNA position
    """
    return cds_start + (cds_pos - 1)


def map_variant_to_mrna(
    variant: VariantSpec,
    mrna_seq: str,
) -> tuple[int, str, bool]:
    """Map a variant's CDS position to an mRNA position.

    Returns:
        (mrna_pos, info_message, success)
        mrna_pos is 0-based index into the mRNA sequence.
    """
    cds_start, method = find_cds_start_with_context(mrna_seq, variant.gene)

    if cds_start is None:
        return -1, f"Cannot find CDS start for {variant.gene}: no ATG in sequence", False

    mrna_pos = cds_pos_to_mrna_pos(variant.cds_pos, cds_start)

    if mrna_pos < 0 or mrna_pos >= len(mrna_seq):
        return -1, (
            f"CDS position c.{variant.cds_pos} maps to mRNA pos {mrna_pos}, "
            f"outside sequence length {len(mrna_seq)}"
        ), False

    # Verify the reference base matches
    actual_base = mrna_seq[mrna_pos].upper()
    expected_base = variant.ref_base.upper()

    # CDS uses coding strand (same as mRNA for protein-coding genes)
    if actual_base != expected_base:
        return mrna_pos, (
            f"WARNING: mRNA base at pos {mrna_pos} is '{actual_base}', "
            f"expected '{expected_base}' from c.{variant.cds_pos}{variant.ref_base}>{variant.alt_base}. "
            f"CDS start detected at {cds_start} ({method}). "
            f"Verify transcript or CDS annotation."
        ), False

    return mrna_pos, (
        f"c.{variant.cds_pos} → mRNA pos {mrna_pos} "
        f"(CDS start at {cds_start}, {method}). "
        f"Ref base verified: {actual_base}"
    ), True
