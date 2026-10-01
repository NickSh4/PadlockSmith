"""Sequence utilities: complement, RC, GC, homopolymer checks."""
from __future__ import annotations

COMPLEMENT = str.maketrans("ATCGatcgUu", "TAGCtagcAa")


def complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)


def reverse_complement(seq: str) -> str:
    return complement(seq)[::-1]


def gc_content(seq: str) -> float:
    s = seq.upper()
    if len(s) == 0:
        return 0.0
    gc = sum(1 for c in s if c in "GC")
    return gc / len(s)


def max_homopolymer(seq: str) -> int:
    """Return length of longest homopolymer run."""
    if not seq:
        return 0
    s = seq.upper()
    maxr = 1
    cur = 1
    for i in range(1, len(s)):
        if s[i] == s[i - 1]:
            cur += 1
            maxr = max(maxr, cur)
        else:
            cur = 1
    return maxr


def is_purine(base: str) -> bool:
    return base.upper() in ("A", "G")


def is_pyrimidine(base: str) -> bool:
    return base.upper() in ("C", "T", "U")


def dna_to_rna_notation(seq: str, num_rna_bases: int) -> str:
    """Convert last num_rna_bases of a DNA sequence to IDT rN notation.
    E.g. dna_to_rna_notation("ACGT", 2) -> "ACrGrT"
    """
    if num_rna_bases <= 0:
        return seq
    prefix = seq[:-num_rna_bases]
    rna_part = seq[-num_rna_bases:]
    rna_idt = "".join(f"r{b}" for b in rna_part)
    return prefix + rna_idt


def mRNA_base_to_rN(mrna_base: str) -> str:
    """Return complement rN for mRNA base (for discriminatory nucleotide)."""
    comp = {"A": "rU", "U": "rA", "G": "rC", "C": "rG",
            "T": "rA"}  # T treated as U in mRNA context
    return comp.get(mrna_base.upper(), "rN")


_VALID_DNA = set("ACGTacgt")
_VALID_RNA = _VALID_DNA | set("Uu")


def validate_dna(seq: str) -> bool:
    """Return True if sequence contains only valid DNA bases."""
    return all(c in _VALID_DNA for c in seq)


def validate_sequence(seq: str, alphabet: str = "dna") -> str:
    """Validate and normalize a nucleotide sequence.

    Args:
        seq: Input sequence string.
        alphabet: "dna" for ACGT or "rna" for ACGTU.

    Returns:
        Uppercased, validated sequence.

    Raises:
        InvalidSequenceError: If invalid bases are found, listing the
            offending characters. Subclasses ValueError, so existing
            ``except ValueError`` handlers continue to work.
    """
    from core.errors import InvalidSequenceError

    valid = _VALID_DNA if alphabet == "dna" else _VALID_RNA
    invalid = set(seq) - valid
    if invalid:
        raise InvalidSequenceError(
            f"Invalid {alphabet.upper()} base(s): {sorted(invalid)} "
            f"in sequence of length {len(seq)}",
            invalid_bases=invalid,
        )
    return seq.upper()
