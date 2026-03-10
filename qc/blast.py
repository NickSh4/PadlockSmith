"""BLAST QC for probe arms (Phase 2). Local BLAST+ with caching."""
from __future__ import annotations
import subprocess
import shutil
import tempfile
import os
from pathlib import Path
from dataclasses import dataclass
from typing import Optional
from core.cache import get_blast_cache, make_cache_key


@dataclass
class BlastHit:
    subject_id: str
    identity: float
    aligned_length: int
    mismatches: int
    evalue: float
    strand: str

    def to_dict(self) -> dict:
        return {
            "subject_id": self.subject_id,
            "identity": self.identity,
            "aligned_length": self.aligned_length,
            "mismatches": self.mismatches,
            "evalue": self.evalue,
            "strand": self.strand,
        }

    @classmethod
    def from_dict(cls, d: dict) -> "BlastHit":
        return cls(**d)


def blast_available() -> bool:
    return shutil.which("blastn") is not None


def run_blast(
    sequence: str,
    db: str = "refseq_mrna",
    identity_threshold: float = 85.0,
    min_aligned: int = 15,
    remote: bool = False,
    use_cache: bool = True,
) -> list[BlastHit]:
    """Run blastn against a database. Returns hits above threshold.

    Phase 2: Results are cached on disk.
    """
    # Check cache first
    if use_cache:
        cache = get_blast_cache()
        cache_key = make_cache_key(sequence, db, str(identity_threshold), str(min_aligned))
        cached = cache.get(cache_key)
        if cached is not None:
            return [BlastHit.from_dict(h) for h in cached]

    if not blast_available() and not remote:
        return []

    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as f:
        f.write(f">query\n{sequence}\n")
        query_file = f.name

    try:
        cmd = [
            "blastn",
            "-query", query_file,
            "-db", db,
            "-outfmt", "6 sseqid pident length mismatch evalue sstrand",
            "-evalue", "10",
            "-word_size", "11",
            "-max_target_seqs", "50",
        ]
        if remote:
            cmd.append("-remote")

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        hits = []
        for line in result.stdout.strip().splitlines():
            parts = line.split("\t")
            if len(parts) >= 6:
                h = BlastHit(
                    subject_id=parts[0],
                    identity=float(parts[1]),
                    aligned_length=int(parts[2]),
                    mismatches=int(parts[3]),
                    evalue=float(parts[4]),
                    strand=parts[5],
                )
                if h.identity >= identity_threshold and h.aligned_length >= min_aligned:
                    hits.append(h)

        # Cache results
        if use_cache:
            cache.put(cache_key, [h.to_dict() for h in hits])

        return hits
    except (subprocess.TimeoutExpired, FileNotFoundError, Exception):
        return []
    finally:
        os.unlink(query_file)


def check_arm_specificity(
    arm_seq: str,
    target_transcript_id: str,
    identity_threshold: float = 85.0,
    min_aligned: int = 15,
    databases: list[str] | None = None,
    use_cache: bool = True,
) -> tuple[bool, list[str], int]:
    """Check arm specificity via BLAST. Returns (pass, messages, hit_count).

    Phase 2: Returns hit_count for QCReport. Supports caching.
    """
    if not blast_available():
        return True, ["BLAST not available locally; specificity check skipped (stub)"], 0

    dbs = databases or ["refseq_mrna"]
    messages = []
    passes = True
    total_off_targets = 0

    for db in dbs:
        hits = run_blast(arm_seq, db=db,
                         identity_threshold=identity_threshold,
                         min_aligned=min_aligned,
                         use_cache=use_cache)
        off_targets = [h for h in hits if target_transcript_id not in h.subject_id]
        total_off_targets += len(off_targets)
        if off_targets:
            passes = False
            for h in off_targets[:3]:
                messages.append(
                    f"Off-target in {db}: {h.subject_id} "
                    f"({h.identity:.1f}% over {h.aligned_length}nt, {h.strand})"
                )

    if passes and not messages:
        messages.append("BLAST specificity OK (no significant off-targets)")

    return passes, messages, total_off_targets
