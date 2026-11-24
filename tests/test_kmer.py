"""Tests for k-mer uniqueness prefilter (Phase 2)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from qc.kmer import KmerIndex, kmer_prefilter


def test_kmer_index_build():
    idx = KmerIndex(k=5)
    idx.add_sequence("TX1", "ATCGATCGATCG")
    assert idx.num_kmers > 0


def test_kmer_index_build_from_sequences():
    idx = KmerIndex(k=5)
    idx.build_from_sequences({"TX1": "ATCGATCGATCG", "TX2": "GGGGGGGGGGGGG"})
    assert idx.is_built
    assert idx.num_kmers > 0


def test_kmer_query():
    idx = KmerIndex(k=5)
    idx.build_from_sequences({"TX1": "ATCGATCGATCG"})
    results = idx.query("ATCGA")
    assert len(results) > 0


def test_kmer_off_target_hits():
    idx = KmerIndex(k=5)
    idx.build_from_sequences(
        {
            "TX1": "ATCGATCGATCG",
            "TX2": "ATCGATCGATCG",  # same sequence = shared k-mers
        }
    )
    hits = idx.count_off_target_hits("ATCGA", "TX1")
    assert hits > 0  # TX2 shares k-mers


def test_kmer_unique_sequence():
    idx = KmerIndex(k=5)
    idx.build_from_sequences(
        {
            "TX1": "ATCGATCGATCG",
            "TX2": "TTTTTTTTTTTTT",  # completely different
        }
    )
    hits = idx.count_off_target_hits("ATCGA", "TX1")
    assert hits == 0  # no shared k-mers


def test_check_arm_pass():
    idx = KmerIndex(k=5)
    idx.build_from_sequences(
        {
            "TX1": "ATCGATCGATCG",
            "TX2": "TTTTTTTTTTTTT",
        }
    )
    passed, hits = idx.check_arm("ATCGA", "TX1", max_hits=3)
    assert passed
    assert hits == 0


def test_check_arm_fail():
    # Use a longer sequence with more k-mers to ensure off-target detection
    idx = KmerIndex(k=5)
    shared_seq = "ATCGATCGATCGATCGATCG"
    idx.build_from_sequences(
        {
            "TX1": shared_seq,
            "TX2": shared_seq,
            "TX3": shared_seq,
            "TX4": shared_seq,
        }
    )
    # Query with a longer arm that has multiple k-mers
    passed, hits = idx.check_arm(shared_seq[:10], "TX1", max_hits=0)
    assert not passed
    assert hits > 0


def test_kmer_prefilter_no_index():
    """Without index, should pass through."""
    passed, h5, h3 = kmer_prefilter("ATCGA", "TTTTT", "TX1", None)
    assert passed
    assert h5 == 0
    assert h3 == 0


def test_kmer_prefilter_with_index():
    idx = KmerIndex(k=5)
    idx.build_from_sequences(
        {
            "TX1": "ATCGATCGATCG",
            "TX2": "TTTTTTTTTTTTT",
        }
    )
    passed, h5, h3 = kmer_prefilter("ATCGA", "TTTTT", "TX1", idx, max_hits=3)
    assert passed  # unique enough
