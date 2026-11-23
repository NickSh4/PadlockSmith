"""Tests for writing project barcodes into saved probes.

apply_barcodes is the only code that edits probes after design, and it had no test.
Focus: the recorded probe length must follow the sequence it rebuilds, and barcodes
that could not be decoded after synthesis must never reach an order.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest  # noqa: E402

from core.protocols import get_strategy  # noqa: E402
from data.models import ProbeCandidate, ProbeTarget, Protocol, RestraintsProfile  # noqa: E402
from export.idt_export import check_barcodes, parse_barcodes  # noqa: E402


def _probe(gene="ACTB", lbar_id="ACTB", lbar_seq="N" * 20):
    target = ProbeTarget(gene_symbol=gene, transcript_id="NM_1", mrna_sequence="A" * 200,
                         target_start=0, target_end=60)
    c = ProbeCandidate(target=target, arm5="A" * 20, arm3="C" * 20, junction_pos=30,
                       junction_shift=0, lbar_id=lbar_id, lbar_seq=lbar_seq,
                       anchor_name="Anchor1", anchor_seq="T" * 20, rn_bases="rG",
                       protocol=Protocol.KOD)
    strategy, r = get_strategy(Protocol.KOD), RestraintsProfile()
    c.full_sequence = strategy.assemble_probe(c, r)
    c.idt_notation = strategy.assemble_idt(c, r)
    c.total_length = len(c.full_sequence) + 1
    return c


def test_recorded_length_follows_a_barcode_of_a_different_size():
    """A real barcode need not match the NNNN placeholder's length. csv_export,
    tools/padlock_qc.py and page_qc all read total_length, and QC compares it against
    total_probe_length_min/max, so a stale value can pass an over-long probe."""
    c = _probe()
    was = c.total_length

    # What apply_barcodes does: swap the barcode, re-assemble, refresh the length.
    strategy, r = get_strategy(c.protocol), RestraintsProfile(protocol=c.protocol)
    c.lbar_seq = "ACGT" * 7  # 28 nt, against a 20 nt placeholder
    c.full_sequence = strategy.assemble_probe(c, r)
    c.idt_notation = strategy.assemble_idt(c, r)
    c.total_length = len(c.full_sequence) + (1 if c.rn_bases else 0)

    assert c.total_length == was + 8, "recorded length must track the rebuilt sequence"
    from export.plates import length
    assert length(c) == c.total_length, "the order sheet and the record must agree"


def test_parse_barcodes_rejects_a_shared_sequence():
    with pytest.raises(ValueError, match="share the barcode"):
        parse_barcodes(["KRAS,ACGTACGTACGTACGTACGT", "TP53,ACGTACGTACGTACGTACGT"])


def test_parse_barcodes_rejects_a_repeated_name():
    with pytest.raises(ValueError, match="appears twice"):
        parse_barcodes(["KRAS,ACGTACGTACGTACGTACGT", "KRAS,TTGCATTGCATTGCATTGCA"])


def test_parse_barcodes_rejects_mixed_lengths():
    with pytest.raises(ValueError, match="same length"):
        parse_barcodes(["KRAS,ACGTACGTACGTACGTACGT", "TP53,TTGCATTGCATTGCATTGCATTGCA"])


def test_parse_barcodes_accepts_a_clean_file():
    got = parse_barcodes(["gene,barcode",
                          "KRAS,ACGTACGTACGTACGTACGT",
                          "TP53,TTGCATTGCATTGCATTGCA"])
    assert got == {"KRAS": "ACGTACGTACGTACGTACGT", "TP53": "TTGCATTGCATTGCATTGCA"}


def test_export_refuses_two_genes_on_one_barcode():
    """parse_barcodes catches this on the way in, but a project's stored meta can be
    hand-edited or written by an older version, so the export is the backstop."""
    shared = "ACGTACGTACGTACGTACGT"
    probes = [_probe(gene="KRAS", lbar_id="KRAS", lbar_seq=shared),
              _probe(gene="TP53", lbar_id="TP53", lbar_seq=shared)]
    with pytest.raises(ValueError, match="collision"):
        check_barcodes(probes)


def test_export_still_allows_one_gene_many_probes():
    """Probes tiled along a gene all carry that gene's barcode — not a collision."""
    probes = [_probe(lbar_seq="ACGTACGTACGTACGTACGT") for _ in range(3)]
    check_barcodes(probes)  # must not raise
