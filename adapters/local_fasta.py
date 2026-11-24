"""Local FASTA file adapter.

Gene matching is token-exact, not substring. The previous substring
implementation silently matched ``VIM`` inside ``VIMENTIN`` and ``ACT``
inside ``ACTA2``, which would hand the designer the wrong transcript and
produce probes against an unintended gene.
"""
from __future__ import annotations
import logging
import re
from pathlib import Path

from adapters.base import TranscriptAdapter, TranscriptRecord
from core.errors import AdapterUnavailable, TranscriptNotFound

log = logging.getLogger(__name__)

_SOURCE = "Local_FASTA"

# Split FASTA headers into word tokens: "NM_001101.5 Homo sapiens actin
# beta (ACTB), mRNA" -> [NM_001101, 5, Homo, sapiens, actin, beta, ACTB, mRNA]
_TOKEN_RE = re.compile(r"[^A-Za-z0-9_-]+")
# Only the symbol field of the description: RefSeq "(MAX)", Ensembl "gene_symbol:MAX". Its other
# words name other genes ("MYC associated factor X (MAX)" is not a MYC transcript).
_SYMBOL_RE = re.compile(r"\(([A-Za-z0-9_.-]+)\)|gene_symbol:([A-Za-z0-9_.-]+)")


def _tokens(text: str) -> set[str]:
    """Return the uppercase word tokens of a FASTA header."""
    return {t.upper() for t in _TOKEN_RE.split(text) if t}


def _symbols(desc: str) -> set[str]:
    return {(a or b).upper() for a, b in _SYMBOL_RE.findall(desc)}


class LocalFastaAdapter(TranscriptAdapter):
    def __init__(self, fasta_path: str = ""):
        self.fasta_path = fasta_path
        self._records: dict[str, TranscriptRecord] | None = None
        self._tokens_by_id: dict[str, set[str]] = {}

    # ── Parsing ──────────────────────────────────────────────

    def _load(self) -> None:
        """Parse the FASTA file once and index header tokens.

        Raises:
            AdapterUnavailable: path is unset, missing, or unreadable.
        """
        if self._records is not None:
            return

        if not self.fasta_path:
            raise AdapterUnavailable("no FASTA path configured", source=_SOURCE)
        path = Path(self.fasta_path)
        if not path.exists():
            raise AdapterUnavailable(f"FASTA file not found: {path}", source=_SOURCE)

        try:
            text = path.read_text()
        except OSError as e:
            raise AdapterUnavailable(f"cannot read {path}: {e}", source=_SOURCE) from e

        self._records = {}
        current_id = ""
        current_desc = ""
        current_seq: list[str] = []

        def flush() -> None:
            if not current_id or not current_seq:
                return
            gene = current_id.split("|")[0] if "|" in current_id else current_id
            rec = TranscriptRecord(
                transcript_id=current_id,
                gene_symbol=gene,
                species="",
                sequence="".join(current_seq),
                source=_SOURCE,
                description=current_desc,
            )
            self._records[current_id] = rec
            # Index the id's tokens (accession, "Actb|NM_…" prefix) and the description's symbol
            self._tokens_by_id[current_id] = (
                _tokens(current_id) | _symbols(current_desc))

        for line in text.splitlines():
            line = line.strip()
            if line.startswith(">"):
                flush()
                parts = line[1:].split(None, 1)
                current_id = parts[0] if parts else ""
                current_desc = parts[1] if len(parts) > 1 else ""
                current_seq = []
            elif line:
                current_seq.append(line.upper())
        flush()

        if not self._records:
            raise AdapterUnavailable(
                f"no sequences parsed from {path}. Is it valid FASTA?",
                source=_SOURCE)

        log.info("Loaded %d sequences from %s", len(self._records), path)

    # ── Lookup ───────────────────────────────────────────────

    def fetch_by_gene(self, gene_symbol: str,
                      species: str = "") -> list[TranscriptRecord]:
        """Return records whose id or description symbol field is ``gene_symbol``.

        Matching is exact on whole tokens (case-insensitive), so ``VIM``
        will not match ``VIMENTIN``, and ``MYC`` will not match MAX's
        "MYC associated factor X (MAX)".

        Raises:
            TranscriptNotFound: no record carries that token.
            AdapterUnavailable: the FASTA file is missing or unreadable.
        """
        self._load()
        needle = gene_symbol.strip().upper()
        if not needle:
            raise TranscriptNotFound("empty gene symbol", source=_SOURCE)

        matches = [
            rec for tid, rec in self._records.items()
            if needle in self._tokens_by_id.get(tid, ())
        ]

        if not matches:
            raise TranscriptNotFound(
                f"no sequence in {Path(self.fasta_path).name} carries the token",
                source=_SOURCE, identifier=gene_symbol)
        return matches

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        """Exact transcript-id lookup."""
        self._load()
        rec = self._records.get(transcript_id)
        if rec is None:
            raise TranscriptNotFound("no such transcript id in FASTA",
                                     source=_SOURCE, identifier=transcript_id)
        return rec

    def is_available(self) -> bool:
        return bool(self.fasta_path) and Path(self.fasta_path).exists()
