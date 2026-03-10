"""Genomic region generator — find designable consensus regions across isoforms.

This module identifies contiguous mRNA regions that are shared across multiple
transcript isoforms of a gene. For multi-isoform genes, ensures probes target
consensus regions rather than isoform-specific sequences.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional
import difflib


@dataclass
class DesignableRegion:
    """A contiguous region of mRNA suitable for probe design.

    Attributes:
        gene_symbol: The gene name
        transcript_ids: List of isoforms that contain this region
        sequence: The actual mRNA sequence (5' to 3')
        start: Position in canonical/reference transcript
        end: End position (exclusive)
        is_consensus: True if this region is shared across multiple isoforms
    """
    gene_symbol: str
    transcript_ids: list[str] = field(default_factory=list)
    sequence: str = ""
    start: int = 0
    end: int = 0
    is_consensus: bool = False

    @property
    def length(self) -> int:
        """Return the length of this region."""
        return self.end - self.start


def find_consensus_regions(
    sequences: dict[str, str],
    min_length: int = 40
) -> list[tuple[int, int, str]]:
    """Find regions shared across all provided transcript sequences.

    Uses longest common substring approach between pairs of sequences,
    then intersects results. Returns list of (start, end, sequence) tuples
    relative to the first sequence (canonical/reference).

    The algorithm:
    1. Use Python's difflib.SequenceMatcher to find matching blocks
    2. For each comparison sequence, build a mask of shared positions
    3. Intersect masks across all comparisons
    4. Extract contiguous regions from final mask

    Args:
        sequences: Dictionary mapping transcript_id -> mRNA_sequence
        min_length: Minimum region length to keep (default 40 nt)

    Returns:
        List of (start, end, subsequence) tuples in the reference sequence.
        If only one sequence provided, returns entire sequence as one region.
        If no sequences, returns empty list.
    """
    if not sequences:
        return []

    ids = list(sequences.keys())
    seqs = list(sequences.values())

    if len(seqs) == 1:
        # Single isoform — entire sequence is designable
        s = seqs[0]
        return [(0, len(s), s)]

    # Find common regions between first sequence and each other
    ref_seq = seqs[0]
    common_mask = [True] * len(ref_seq)  # positions in ref that are shared

    for other_seq in seqs[1:]:
        # Use SequenceMatcher to find matching blocks between sequences
        matcher = difflib.SequenceMatcher(None, ref_seq, other_seq, autojunk=False)
        other_mask = [False] * len(ref_seq)

        for block in matcher.get_matching_blocks():
            a_start, b_start, size = block
            # Only mark blocks of substantial length (10+ nt) as shared
            if size >= 10:
                for i in range(a_start, a_start + size):
                    other_mask[i] = True

        # Intersect: position is shared only if True in BOTH masks
        for i in range(len(ref_seq)):
            common_mask[i] = common_mask[i] and other_mask[i]

    # Extract contiguous regions from the binary mask
    regions = []
    start = None

    for i, is_shared in enumerate(common_mask):
        if is_shared and start is None:
            # Beginning of a shared region
            start = i
        elif not is_shared and start is not None:
            # End of a shared region
            if i - start >= min_length:
                regions.append((start, i, ref_seq[start:i]))
            start = None

    # Handle region that extends to end of sequence
    if start is not None and len(ref_seq) - start >= min_length:
        regions.append((start, len(ref_seq), ref_seq[start:len(ref_seq)]))

    return regions


def build_designable_regions(
    gene_symbol: str,
    isoform_sequences: dict[str, str],
    min_region_length: int = 40,
) -> list[DesignableRegion]:
    """Build designable regions for a gene from its isoform sequences.

    If multiple isoforms exist, finds consensus regions shared across all of them.
    If only one isoform, the entire transcript is one designable region.

    Args:
        gene_symbol: Gene symbol (e.g., "TP53")
        isoform_sequences: Dictionary mapping transcript_id -> mRNA_sequence.
                          Typically from adapter.fetch_by_gene()
        min_region_length: Minimum region length to keep (default 40 nt)

    Returns:
        List of DesignableRegion objects, sorted by start position.
        Empty list if no sequences provided.
    """
    if not isoform_sequences:
        return []

    ids = list(isoform_sequences.keys())
    is_multi = len(ids) > 1

    # Find all consensus regions
    consensus = find_consensus_regions(isoform_sequences, min_region_length)

    # Wrap as DesignableRegion objects
    regions = []
    for start, end, seq in consensus:
        regions.append(DesignableRegion(
            gene_symbol=gene_symbol,
            transcript_ids=ids,
            sequence=seq,
            start=start,
            end=end,
            is_consensus=is_multi,
        ))

    return regions
