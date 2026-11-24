"""Tests for sequence utilities."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.sequence import (
    complement,
    dna_to_rna_notation,
    gc_content,
    is_purine,
    max_homopolymer,
    mRNA_base_to_rN,
    reverse_complement,
)


def test_complement():
    assert complement("ATCG") == "TAGC"
    assert complement("atcg") == "tagc"


def test_reverse_complement():
    assert reverse_complement("ATCG") == "CGAT"
    assert reverse_complement("AAAA") == "TTTT"
    assert reverse_complement("TGGCGTAGGCAAGAGTGCCT") == "AGGCACTCTTGCCTACGCCA"


def test_gc_content():
    assert gc_content("AATT") == 0.0
    assert gc_content("GGCC") == 1.0
    assert abs(gc_content("ATGC") - 0.5) < 0.001
    assert gc_content("") == 0.0


def test_max_homopolymer():
    assert max_homopolymer("AATTCCGG") == 2
    assert max_homopolymer("AAAATCG") == 4
    assert max_homopolymer("ATCG") == 1
    assert max_homopolymer("") == 0


def test_is_purine():
    assert is_purine("A")
    assert is_purine("G")
    assert not is_purine("C")
    assert not is_purine("T")


def test_dna_to_rna_notation():
    assert dna_to_rna_notation("ACGT", 2) == "ACrGrT"
    assert dna_to_rna_notation("ACGT", 0) == "ACGT"
    assert dna_to_rna_notation("AG", 2) == "rArG"


def test_mRNA_base_to_rN():
    assert mRNA_base_to_rN("A") == "rU"
    assert mRNA_base_to_rN("G") == "rC"
    assert mRNA_base_to_rN("C") == "rG"
    assert mRNA_base_to_rN("U") == "rA"
    assert mRNA_base_to_rN("T") == "rA"
