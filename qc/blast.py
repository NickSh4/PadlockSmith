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
import os
import re
import shutil
import subprocess
import tempfile
from collections.abc import Iterable, Sequence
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
    title: str = ""  # stitle: carries the gene symbol, e.g. "... (GAPDH), mRNA"
    qstart: int = 0  # 1-based span of the query the hit covers
    qend: int = 0

    def to_dict(self) -> dict:
        return {
            "subject_id": self.subject_id,
            "identity": self.identity,
            "aligned_length": self.aligned_length,
            "mismatches": self.mismatches,
            "evalue": self.evalue,
            "strand": self.strand,
            "title": self.title,
            "qstart": self.qstart,
            "qend": self.qend,
        }

    @classmethod
    def from_dict(cls, d: dict) -> BlastHit:
        return cls(**d)


def blast_available() -> bool:
    return shutil.which("blastn") is not None


def _db_stamp(db: str) -> str:
    """Newest mtime of the DB's files, so a rebuild at the same path invalidates the cache."""
    import glob

    times = [os.path.getmtime(f) for f in glob.glob(glob.escape(db) + ".*")]
    return str(max(times)) if times else ""


def run_blast_many(
    sequences: list[str],
    db: str = "refseq_mrna",
    identity_threshold: float = 85.0,
    min_aligned: int = 15,
    remote: bool = False,
    use_cache: bool = True,
) -> dict[str, list[BlastHit]]:
    """One blastn run for many arms; returns {sequence: hits above threshold}.

    Arms are antisense to the mRNA, so only minus-strand hits are sites an arm can bind;
    plus-strand hits are the arm's own sequence and are not searched. Results are cached
    per sequence on disk.
    """
    seqs = list(dict.fromkeys(sequences))
    out: dict[str, list[BlastHit]] = {}
    cache = get_blast_cache() if use_cache else None
    stamp = _db_stamp(db)
    keys = {
        q: make_cache_key(
            q, db, stamp, "minus", "stitle", "qpos", str(identity_threshold), str(min_aligned)
        )
        for q in seqs
    }
    for q in seqs:
        cached = cache.get(keys[q]) if cache else None
        if cached is not None:
            out[q] = [BlastHit.from_dict(h) for h in cached]
    todo = [q for q in seqs if q not in out]
    if not todo:
        return out

    if not blast_available() and not remote:
        raise BlastUnavailable()

    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as f:
        f.write("".join(f">q{i}\n{q}\n" for i, q in enumerate(todo)))
        query_file = f.name

    try:
        # -max_target_seqs 50 truncated the off-target count: measured against RefSeq
        # RNA, an AT-rich 20-mer reported 195 hits at 50, 1763 at 500 and 8071 at 5000
        # (saturating there), so a thoroughly non-specific arm looked mildly suspect
        # instead of disqualifying. A well-behaved arm reports 29 at every setting, so
        # the extra work is paid only by arms that should fail.
        # blastn-short and -dust no are the right task and filtering for a 15-25 nt
        # query and add a further ~5%; -evalue 100 because blastn-short gives short
        # alignments higher E-values, and the identity/length filter below is the real
        # gate, not the E-value.
        cmd = [
            "blastn",
            "-task",
            "blastn-short",
            "-query",
            query_file,
            "-db",
            db,
            "-outfmt",
            "6 qseqid sseqid pident length mismatch evalue sstrand stitle qstart qend",
            "-strand",
            "minus",
            "-dust",
            "no",
            "-evalue",
            "100",
            "-max_target_seqs",
            "5000",
        ]
        if remote:
            cmd.append("-remote")
        # shortcut: timeout grows 2 s per arm, upgrade if very large panels time out on slow disks
        timeout = _BLAST_TIMEOUT + 2 * len(todo)

        try:
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired as e:
            raise ExternalToolError(
                f"blastn timed out after {timeout}s on db={db}", tool="blastn"
            ) from e
        except FileNotFoundError as e:
            raise BlastUnavailable() from e
        except OSError as e:
            raise ExternalToolError(f"could not launch blastn: {e}", tool="blastn") from e

        if result.returncode != 0:
            stderr = (result.stderr or "").strip().splitlines()
            detail = stderr[-1] if stderr else f"exit code {result.returncode}"
            raise ExternalToolError(f"blastn failed on db={db}: {detail}", tool="blastn")

        found: dict[str, list[BlastHit]] = {q: [] for q in todo}
        for line in result.stdout.strip().splitlines():
            parts = line.split("\t")
            try:
                q = todo[int(parts[0][1:])]
                h = BlastHit(
                    subject_id=parts[1],
                    identity=float(parts[2]),
                    aligned_length=int(parts[3]),
                    mismatches=int(parts[4]),
                    evalue=float(parts[5]),
                    strand=parts[6],
                    title=parts[7] if len(parts) > 7 else "",
                    qstart=int(parts[8]) if len(parts) > 9 else 0,
                    qend=int(parts[9]) if len(parts) > 9 else 0,
                )
            except (ValueError, IndexError):
                # A single malformed row shouldn't sink the whole result set,
                # but we must not silently treat it as "no hit" either.
                log.warning("Skipping unparseable blastn row: %r", line)
                continue
            if h.identity >= identity_threshold and h.aligned_length >= min_aligned:
                found[q].append(h)

        for q, hits in found.items():
            if cache:
                cache.put(keys[q], [h.to_dict() for h in hits])
            out[q] = hits
        return out
    finally:
        try:
            os.unlink(query_file)
        except OSError:
            pass


def run_blast(
    sequence: str,
    db: str = "refseq_mrna",
    identity_threshold: float = 85.0,
    min_aligned: int = 15,
    remote: bool = False,
    use_cache: bool = True,
) -> list[BlastHit]:
    """blastn for one arm (see run_blast_many)."""
    return run_blast_many([sequence], db, identity_threshold, min_aligned, remote, use_cache)[
        sequence
    ]


def _accession(seq_id: str) -> str:
    """'NM_005228.5' or 'ref|NM_005228.5|' -> 'NM_005228': a DB from another RefSeq release
    carries other version numbers for the same transcript."""
    return [p for p in seq_id.split("|") if p][-1].split(".")[0]


def _names_gene(title: str, gene: str) -> bool:
    """RefSeq '... (GAPDH), transcript variant 1' or Ensembl '... gene_symbol:GAPDH ...'."""
    t, g = title.lower(), re.escape(gene.lower())
    return re.search(rf"\({g}\)|gene_symbol:{g}(\s|$)", t) is not None


def _covers_both_arms(h: BlastHit, span: tuple[int, int], need: int) -> bool:
    """True when the hit covers `need` nt of the query on each side of the junction.
    span = (end of the first arm, start of the second), 0-based, so an rN between them
    counts for neither arm."""
    first = min(h.qend, span[0]) - h.qstart + 1
    second = h.qend - max(h.qstart, span[1] + 1) + 1
    return min(first, second) >= need


def check_arms_specificity(
    arms: Sequence[tuple[str, str | Iterable[str]]],
    identity_threshold: float = 85.0,
    min_aligned: int = 15,
    databases: list[str] | None = None,
    use_cache: bool = True,
    genes: Sequence[str] | None = None,
    spans: Sequence[tuple[int, int]] | None = None,
    min_arm_overlap: int = 0,
) -> list[tuple[bool | None, list[str], int]]:
    """check_arm_specificity for many (query, own transcript IDs) pairs, one blastn run per DB.

    `genes` (one per query) also counts hits whose title names that gene as on-target: the
    design fetches mRNA only, so the gene's own non-coding records (NR_) are not in its IDs.

    `spans` (one per query) marks a whole padlock site, arm + rN + arm: a hit is then an
    off-target only if it covers `min_arm_overlap` nt of both arms, since a padlock only
    circularises where both arms bind.
    """
    if not blast_available():
        return [
            (
                None,
                [
                    "BLAST not available locally; specificity UNKNOWN "
                    "(install BLAST+ or use the k-mer prefilter)"
                ],
                0,
            )
            for _ in arms
        ]
    own = [{_accession(i) for i in ([ids] if isinstance(ids, str) else ids)} for _, ids in arms]
    arm_genes = list(genes) if genes else [""] * len(arms)
    arm_spans = list(spans) if spans else [None] * len(arms)
    results: list[list] = [[True, [], 0] for _ in arms]
    for db in databases or ["refseq_mrna"]:
        try:
            hits = run_blast_many(
                [a for a, _ in arms],
                db=db,
                identity_threshold=identity_threshold,
                min_aligned=min_aligned,
                use_cache=use_cache,
            )
        except (BlastUnavailable, ExternalToolError) as e:
            # Could not determine specificity against this database.
            log.warning("BLAST failed on db=%s: %s", db, e)
            for r in results:
                r[1].append(f"BLAST FAILED on {db}: {e}; specificity UNKNOWN")
                r[0] = None
            continue
        for (arm, _), ids, gene, span, r in zip(arms, own, arm_genes, arm_spans, results):
            off = [
                h
                for h in hits[arm]
                if _accession(h.subject_id) not in ids
                and not (gene and _names_gene(h.title, gene))
                and (span is None or _covers_both_arms(h, span, min_arm_overlap))
            ]
            r[2] += len(off)
            if off and r[0] is not None:
                r[0] = False
            r[1] += [
                f"Off-target in {db}: {h.subject_id} ({h.identity:.1f}% over {h.aligned_length}nt, "
                f"{h.strand})"
                for h in off[:3]
            ]
    for r in results:
        if r[0] is True and not r[1]:
            r[1].append("BLAST specificity OK (no significant off-targets)")
    return [tuple(r) for r in results]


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
    return check_arms_specificity(
        [(arm_seq, target_transcript_id)], identity_threshold, min_aligned, databases, use_cache
    )[0]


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
        result = subprocess.run(
            ["makeblastdb", "-in", str(src), "-dbtype", "nucl", "-parse_seqids", "-out", str(out)],
            capture_output=True,
            text=True,
            timeout=3600,
        )
    except (OSError, subprocess.TimeoutExpired) as e:
        raise ExternalToolError(f"could not run makeblastdb: {e}", tool="makeblastdb") from e
    if result.returncode != 0:
        lines = (result.stderr or result.stdout or "").strip().splitlines()
        raise ExternalToolError(
            f"makeblastdb failed: {lines[-1] if lines else result.returncode}", tool="makeblastdb"
        )
    with open(src, encoding="utf-8", errors="replace") as f:
        first = next((line for line in f if line.startswith(">")), ">")
    Path(str(out) + ".source").write_text(_id_source(first[1:]), encoding="utf-8")
    return str(out)


def _id_source(seq_id: str) -> str:
    """'NCBI_RefSeq' for NM_/XM_/NR_/XR_ IDs, 'Ensembl' for ENS…T IDs, else ''."""
    import re

    if re.match(r"[NX][MR]_", seq_id):
        return "NCBI_RefSeq"
    return "Ensembl" if re.match(r"ENS[A-Z]*T\d", seq_id) else ""


def source_mismatch(db: str, design_source: str) -> str:
    """A warning when a DB built here holds IDs from another source than the design, else ''."""
    from pathlib import Path

    try:
        built = Path(db + ".source").read_text(encoding="utf-8").strip()
    except OSError:
        return ""  # built elsewhere: unknown, so no warning
    if built and design_source in ("NCBI_RefSeq", "Ensembl") and built != design_source:
        return (
            f"This BLAST database has {built} IDs but the project designs from {design_source}: "
            "every probe would show off-targets on its own gene. Build the DB from a "
            f"{design_source} transcript FASTA."
        )
    return ""
