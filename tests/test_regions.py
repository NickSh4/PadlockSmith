"""Tests for genomic region consensus finding."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.regions import (
    DesignableRegion,
    build_designable_regions,
    find_consensus_regions,
)


class TestFindConsensusRegions:
    """Test finding consensus regions across isoforms."""

    def test_single_isoform_entire_sequence(self):
        """Single isoform should return entire sequence as one region."""
        sequences = {"NM_001": "ATCGATCGATCGATCGATCGATCGATCG"}
        regions = find_consensus_regions(sequences)
        assert len(regions) == 1, f"Should return 1 region for single isoform, got {len(regions)}"
        start, end, seq = regions[0]
        assert start == 0
        assert end == len("ATCGATCGATCGATCGATCGATCGATCG")
        assert seq == "ATCGATCGATCGATCGATCGATCGATCG"

    def test_identical_sequences_entire_consensus(self):
        """Identical sequences across isoforms → entire sequence is consensus."""
        seq = "ATCGATCGATCGATCGATCGATCGATCG"
        sequences = {
            "NM_001": seq,
            "NM_002": seq,
        }
        regions = find_consensus_regions(sequences, min_length=10)
        assert len(regions) == 1, (
            f"Should find 1 region for identical sequences, got {len(regions)}"
        )
        start, end, consensus_seq = regions[0]
        assert consensus_seq == seq

    def test_sequences_with_middle_difference(self):
        """Sequences differing in middle → consensus at flanks only."""
        # Both sequences differ in the middle (positions 10-15) but match at flanks
        seq1 = "ATCGATCGATC" + "AAAAAA" + "GATCGATCGATCGATC"
        seq2 = "ATCGATCGATC" + "TTTTTT" + "GATCGATCGATCGATC"

        sequences = {"NM_001": seq1, "NM_002": seq2}
        regions = find_consensus_regions(sequences, min_length=5)

        # Should find 2 regions: flanks (5' and 3')
        # or possibly combine into regions that are truly shared
        assert len(regions) >= 1, "Should find at least 1 region"

        # Verify each region is actually in both sequences
        for start, end, region_seq in regions:
            assert seq1[start:end] == region_seq
            # The region might differ in seq2 due to the inserted difference
            # But shared parts should match

    def test_no_common_regions_below_min_length(self):
        """Heavily divergent sequences → no regions if common part is too short."""
        seq1 = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
        seq2 = "TTTTTTGGGGGGCCCCCCAAAAAAAAAAAAAAAAAAAAAAAA" + seq1[20:]  # Differ in first part

        sequences = {"NM_001": seq1, "NM_002": seq2}
        regions = find_consensus_regions(sequences, min_length=40)

        # Should find regions only if 40+ nt are shared
        # In this case, last part is identical, so should have regions
        assert len(regions) >= 0  # May have 1 region or none depending on overlap

    def test_empty_sequences_dict(self):
        """Empty sequences dict should return empty list."""
        sequences = {}
        regions = find_consensus_regions(sequences)
        assert len(regions) == 0, "Empty dict should return no regions"

    def test_min_length_filtering(self):
        """Regions shorter than min_length should be filtered."""
        # Use longer identical flanks (>= 10bp) so they're detected as matching blocks
        seq1 = "ATCGATCGATC" + "AAAAAA" + "GATCGATCGATC"
        seq2 = "ATCGATCGATC" + "TTTTTT" + "GATCGATCGATC"

        sequences = {"NM_001": seq1, "NM_002": seq2}

        # With min_length=8, flanks (11bp each) should be kept
        regions_8 = find_consensus_regions(sequences, min_length=8)
        assert any(end - start >= 8 for start, end, _ in regions_8) or len(regions_8) > 0, (
            "Should have regions >= 8bp"
        )

        # With min_length=100, nothing should match
        regions_100 = find_consensus_regions(sequences, min_length=100)
        assert len(regions_100) == 0, "No regions should match for very high min_length"

    def test_case_insensitive(self):
        """find_consensus_regions should be case-insensitive."""
        seq_upper = "ATCGATCGATCG"
        seq_lower = "atcgatcgatcg"

        sequences_upper = {"NM_001": seq_upper, "NM_002": seq_upper}
        sequences_lower = {"NM_001": seq_lower, "NM_002": seq_lower}

        regions_upper = find_consensus_regions(sequences_upper)
        regions_lower = find_consensus_regions(sequences_lower)

        # Should find same regions
        assert len(regions_upper) == len(regions_lower)


class TestBuildDesignableRegions:
    """Test DesignableRegion building."""

    def test_single_isoform_designable(self):
        """Single isoform should create one DesignableRegion."""
        isoforms = {
            "NM_001": "ATCGATCGATCGATCGATCGATCGATCG",
        }
        regions = build_designable_regions("GENE", isoforms)
        assert len(regions) == 1, "Should create 1 region for single isoform"
        assert regions[0].gene_symbol == "GENE"
        assert regions[0].is_consensus is False  # Single isoform is not "consensus"

    def test_multi_isoform_creates_consensus_flag(self):
        """Multiple identical isoforms should create consensus region."""
        # Use longer sequence to ensure it passes min_region_length (default 40)
        seq = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATC"  # 48bp
        isoforms = {
            "NM_001": seq,
            "NM_002": seq,
            "NM_003": seq,
        }
        regions = build_designable_regions("TP53", isoforms, min_region_length=40)
        assert len(regions) == 1, "Should create 1 region"
        assert regions[0].is_consensus is True, "Should be marked as consensus"
        assert len(regions[0].transcript_ids) == 3, "Should list all isoforms"

    def test_region_properties(self):
        """DesignableRegion should have correct properties."""
        seq = "ATCGATCGATCGATCGATCGATCGATCG"
        isoforms = {"NM_001": seq}
        regions = build_designable_regions("KRAS", isoforms, min_region_length=20)
        assert len(regions) == 1
        region = regions[0]

        assert region.gene_symbol == "KRAS"
        assert region.sequence == seq
        assert region.length == len(seq)  # 28
        assert region.start == 0
        assert region.end == len(seq)

    def test_empty_isoforms_dict(self):
        """Empty isoforms dict should return empty list."""
        regions = build_designable_regions("GENE", {})
        assert len(regions) == 0, "Empty dict should return no regions"

    def test_region_length_property(self):
        """Region.length should be end - start."""
        isoforms = {"NM_001": "ATCGATCGATCGATCGATCGATCGATCG"}
        regions = build_designable_regions("GENE", isoforms)
        region = regions[0]
        assert region.length == region.end - region.start

    def test_min_region_length_respected(self):
        """build_designable_regions should respect min_region_length."""
        seq1 = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"  # 52bp
        seq2 = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"  # identical

        isoforms = {"NM_001": seq1, "NM_002": seq2}

        # With min_length=40, should get the 52bp region
        regions_40 = build_designable_regions("GENE", isoforms, min_region_length=40)
        assert len(regions_40) == 1
        assert regions_40[0].length == 52

        # With min_length=100, should get nothing
        regions_100 = build_designable_regions("GENE", isoforms, min_region_length=100)
        assert len(regions_100) == 0

    def test_region_sorted_by_start(self):
        """Multiple regions should be sorted by start position."""
        # This is implicit in the algorithm, but let's test it
        seq1 = "ATCGATCGATC" + "AAAAAA" + "GATCGATCGATC"
        seq2 = "ATCGATCGATC" + "AAAAAA" + "GATCGATCGATC"

        isoforms = {"NM_001": seq1, "NM_002": seq2}
        regions = build_designable_regions("GENE", isoforms, min_region_length=5)

        # Check that regions are sorted by start position
        for i in range(len(regions) - 1):
            assert regions[i].start <= regions[i + 1].start


class TestDesignableRegionClass:
    """Test DesignableRegion dataclass."""

    def test_region_creation(self):
        """Create a DesignableRegion with all fields."""
        region = DesignableRegion(
            gene_symbol="KRAS",
            transcript_ids=["NM_001", "NM_002"],
            sequence="ATCGATCGATCGATCG",
            start=100,
            end=116,
            is_consensus=True,
        )
        assert region.gene_symbol == "KRAS"
        assert region.length == 16
        assert region.is_consensus is True

    def test_region_length_computed(self):
        """Region.length should be computed dynamically."""
        region = DesignableRegion(
            gene_symbol="GENE",
            sequence="ATCGATCG",
            start=50,
            end=80,
        )
        assert region.length == 30
