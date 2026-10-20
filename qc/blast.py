"""BLAST QC for probe arms (Phase 2). Local BLAST+ with caching.

Failure semantics
-----------------
A specificity check has three possible outcomes, and conflating them is
dangerous: if BLAST times out and we report "no hits", a probe with real
off-targets gets ordered as if it were clean. So:

    True  -> BLAST ran and found no off-targets
    False -> BLAST ran and found off-targets
    None  -> BLAST could not run (missing binary, timeout, crash)

``None`` propagates to ``QCReport.blast_pass``, which is already Optional,
and exports render it as blank rather than as a pass.
"""
from __future__ import annotations
import logging
import subprocess
import shutil
import tempfile
import os
from dataclasses import dataclass
from core.cache import get_blast_cache, make_cache_key
from core.errors import BlastUnavailable, ExternalToolError

log = logging.getLogger(__name__)
_BLAST_TIMEOUT = 120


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
        raise BlastUnavailable()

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

        try:
            result = subprocess.run(cmd, capture_output=True, text=True,
                                    timeout=_BLAST_TIMEOUT)
        except subprocess.TimeoutExpired as e:
            raise ExternalToolError(
                f"blastn timed out after {_BLAST_TIMEOUT}s on db={db}",
                tool="blastn") from e
        except FileNotFoundError as e:
            raise BlastUnavailable() from e
        except OSError as e:
            raise ExternalToolError(f"could not launch blastn: {e}",
                                    tool="blastn") from e

        if result.returncode != 0:
            stderr = (result.stderr or "").strip().splitlines()
            detail = stderr[-1] if stderr else f"exit code {result.returncode}"
            raise ExternalToolError(f"blastn failed on db={db}: {detail}",
                                    tool="blastn")

        hits = []
        for line in result.stdout.strip().splitlines():
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            try:
                h = BlastHit(
                    subject_id=parts[0],
                    identity=float(parts[1]),
                    aligned_length=int(parts[2]),
                    mismatches=int(parts[3]),
                    evalue=float(parts[4]),
                    strand=parts[5],
                )
            except ValueError:
                # A single malformed row shouldn't sink the whole result set,
                # but we must not silently treat it as "no hit" either.
                log.warning("Skipping unparseable blastn row: %r", line)
                continue
            if h.identity >= identity_threshold and h.aligned_length >= min_aligned:
                hits.append(h)

        if use_cache:
            cache.put(cache_key, [h.to_dict() for h in hits])

        return hits
    finally:
        try:
            os.unlink(query_file)
        except OSError:
            pass


def check_arm_specificity(
    arm_seq: str,
    target_transcript_id,
    identity_threshold: float = 85.0,
    min_aligned: int = 15,
    databases: list[str] | None = None,
    use_cache: bool = True,
) -> tuple[bool | None, list[str], int]:
    """Check arm specificity via BLAST.

    Returns:
        (passes, messages, off_target_count) where ``passes`` is:
            True  - BLAST ran, no off-targets above threshold
            False - BLAST ran, off-targets found
            None  - BLAST could not run; specificity is UNKNOWN

        Never returns True when BLAST failed to execute. An unknown
        result must not be mistaken for a clean one.

    target_transcript_id may be one ID or a collection (all isoforms of the
    target gene); hits on any of them are on-target.
    """
    own_ids = ([target_transcript_id] if isinstance(target_transcript_id, str)
               else list(target_transcript_id))
    if not blast_available():
        return None, ["BLAST not available locally; specificity UNKNOWN "
                      "(install BLAST+ or use the k-mer prefilter)"], 0

    dbs = databases or ["refseq_mrna"]
    messages: list[str] = []
    passes: bool | None = True
    total_off_targets = 0

    for db in dbs:
        try:
            hits = run_blast(arm_seq, db=db,
                             identity_threshold=identity_threshold,
                             min_aligned=min_aligned,
                             use_cache=use_cache)
        except (BlastUnavailable, ExternalToolError) as e:
            # Could not determine specificity against this database.
            log.warning("BLAST failed on db=%s: %s", db, e)
            messages.append(f"BLAST FAILED on {db}: {e} — specificity UNKNOWN")
            passes = None
            continue

        off_targets = [h for h in hits
                       if not any(tid in h.subject_id for tid in own_ids)]
        total_off_targets += len(off_targets)
        if off_targets:
            if passes is not None:
                passes = False
            for h in off_targets[:3]:
                messages.append(
                    f"Off-target in {db}: {h.subject_id} "
                    f"({h.identity:.1f}% over {h.aligned_length}nt, {h.strand})"
                )

    if passes is True and not messages:
        messages.append("BLAST specificity OK (no significant off-targets)")

    return passes, messages, total_off_targets


def build_db(fasta: str, out_dir=None) -> str:
    """makeblastdb a local transcriptome FASTA; returns the DB path to pass as -db.

    Off-target calls compare subject IDs with the design's transcript IDs, so build the
    DB from the same source (NCBI RefSeq vs Ensembl) the probes are designed from.
    """
    from pathlib import Path
    from core.cache import CACHE_DIR
    src = Path(fasta)
    if not src.is_file():
        raise ExternalToolError(f"FASTA not found: {fasta}", tool="makeblastdb")
    if shutil.which("makeblastdb") is None:
        raise BlastUnavailable("makeblastdb not found on PATH: install NCBI BLAST+")
    out = Path(out_dir or CACHE_DIR / "blastdb") / src.stem
    out.parent.mkdir(parents=True, exist_ok=True)
    try:
        result = subprocess.run(["makeblastdb", "-in", str(src), "-dbtype", "nucl", "-parse_seqids",
                                 "-out", str(out)], capture_output=True, text=True, timeout=3600)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise ExternalToolError(f"could not run makeblastdb: {e}", tool="makeblastdb") from e
    if result.returncode != 0:
        lines = (result.stderr or result.stdout or "").strip().splitlines()
        raise ExternalToolError(f"makeblastdb failed: {lines[-1] if lines else result.returncode}",
                                tool="makeblastdb")
    return str(out)
