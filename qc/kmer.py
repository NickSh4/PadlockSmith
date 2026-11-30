"""K-mer uniqueness prefilter (Phase 2).

Builds a k-mer index from the transcriptome and checks each arm for uniqueness.
Acts as a fast pre-screen before expensive BLAST.
"""

from __future__ import annotations

from collections import defaultdict

from core.sequence import reverse_complement
from data.models import QCReport


class KmerIndex:
    """In-memory k-mer frequency index built from transcript sequences."""

    def __init__(self, k: int = 15):
        self.k = k
        self._index: dict[str, set[str]] = defaultdict(set)  # kmer -> set of transcript_ids
        self._built = False

    @property
    def is_built(self) -> bool:
        return self._built

    @property
    def num_kmers(self) -> int:
        return len(self._index)

    def add_sequence(self, transcript_id: str, sequence: str):
        """Add all k-mers from a sequence to the index."""
        seq = sequence.upper()
        for i in range(len(seq) - self.k + 1):
            kmer = seq[i : i + self.k]
            if all(c in "ATCG" for c in kmer):
                self._index[kmer].add(transcript_id)
        self._built = True  # the pipeline fills the index this way; without it the filter never ran

    def build_from_sequences(self, sequences: dict[str, str]):
        """Build index from {transcript_id: sequence} dict."""
        self._index.clear()
        for tid, seq in sequences.items():
            self.add_sequence(tid, seq)
        self._built = True

    def shared_only(self) -> KmerIndex:
        """Copy keeping only k-mers held under two or more labels. For a query taken from one
        label's own sequence these are the only k-mers that can count as off-target, so
        off-target counts are unchanged while the index shrinks to the overlap."""
        out = KmerIndex(k=self.k)
        out._index.update((kmer, ids) for kmer, ids in self._index.items() if len(ids) > 1)
        out._built = True
        return out

    def query(self, sequence: str) -> list[tuple[str, int]]:
        """Return list of (kmer, hit_count) for k-mers in the query sequence.
        hit_count = number of distinct transcripts containing that k-mer.
        """
        seq = sequence.upper()
        results = []
        for i in range(len(seq) - self.k + 1):
            kmer = seq[i : i + self.k]
            if kmer in self._index:
                results.append((kmer, len(self._index[kmer])))
        return results

    def count_off_target_hits(self, sequence: str, self_transcript_id: str) -> int:
        """Count k-mers that hit transcripts other than the target."""
        seq = sequence.upper()
        off_target = 0
        for i in range(len(seq) - self.k + 1):
            kmer = seq[i : i + self.k]
            if kmer in self._index:
                others = self._index[kmer] - {self_transcript_id}
                if others:
                    off_target += 1
        return off_target

    def check_arm(self, arm_seq: str, transcript_id: str, max_hits: int = 3) -> tuple[bool, int]:
        """Check arm uniqueness. Returns (pass, num_off_target_kmers)."""
        hits = self.count_off_target_hits(arm_seq, transcript_id)
        return (hits <= max_hits), hits


def kmer_prefilter(
    arm5: str,
    arm3: str,
    transcript_id: str,
    index: KmerIndex | None,
    max_hits: int = 3,
) -> tuple[bool, int, int]:
    """Run k-mer prefilter on both arms.

    Returns (overall_pass, arm5_hits, arm3_hits).
    If no index is available, returns (True, 0, 0) [pass-through].
    """
    if index is None or not index.is_built:
        return True, 0, 0

    # Arms are antisense; the index holds mRNA sense k-mers, so query the binding site.
    pass5, hits5 = index.check_arm(reverse_complement(arm5), transcript_id, max_hits)
    pass3, hits3 = index.check_arm(reverse_complement(arm3), transcript_id, max_hits)
    overall = pass5 and pass3
    return overall, hits5, hits3


def update_qc_report_kmer(
    qc: QCReport,
    arm5: str,
    arm3: str,
    transcript_id: str,
    index: KmerIndex | None,
    max_hits: int = 3,
) -> QCReport:
    """Update QCReport with k-mer results."""
    passed, hits5, hits3 = kmer_prefilter(arm5, arm3, transcript_id, index, max_hits)
    qc.kmer_pass = passed
    qc.kmer_hits_arm5 = hits5
    qc.kmer_hits_arm3 = hits3
    return qc
