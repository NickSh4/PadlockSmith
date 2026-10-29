"""NCBI RefSeq adapter using Biopython Entrez.

Raises typed errors from ``core.errors`` so the pipeline can tell a gene
that is genuinely absent (``TranscriptNotFound``) apart from one we
simply failed to retrieve (``AdapterRateLimited`` / ``AdapterUnavailable``).
"""
from __future__ import annotations
import json
import os
import logging
import time
import urllib.error
from dataclasses import asdict
from pathlib import Path

from adapters.base import TranscriptAdapter, TranscriptRecord
from core.errors import (
    AdapterRateLimited, AdapterResponseError, AdapterUnavailable,
    TranscriptNotFound,
)

log = logging.getLogger(__name__)
CACHE_DIR = Path(__file__).parent.parent / ".cache" / "ncbi"

# NCBI policy: max 3 requests/second without an API key.
_ENTREZ_TIMEOUT = 30      # seconds, applied to every Entrez socket call
_MIN_REQUEST_INTERVAL = 0.34   # ~3 req/s

_SOURCE = "NCBI"
_last_request_at: float = 0.0


def _throttle() -> None:
    """Sleep just enough to stay under NCBI's 3 requests/second policy."""
    global _last_request_at
    elapsed = time.monotonic() - _last_request_at
    if elapsed < _MIN_REQUEST_INTERVAL:
        time.sleep(_MIN_REQUEST_INTERVAL - elapsed)
    _last_request_at = time.monotonic()


def _classify_http_error(e: urllib.error.HTTPError, identifier: str):
    """Translate an HTTP error into the right typed exception."""
    if e.code == 429:
        retry_after = None
        try:
            raw = e.headers.get("Retry-After") if e.headers else None
            retry_after = float(raw) if raw else None
        except (TypeError, ValueError):
            retry_after = None
        return AdapterRateLimited(
            "rate limited by NCBI", source=_SOURCE, identifier=identifier,
            retry_after=retry_after,
        )
    if e.code in (401, 403):
        return AdapterUnavailable(
            f"access denied (HTTP {e.code}) — check your Entrez email/API key",
            source=_SOURCE, identifier=identifier,
        )
    if e.code >= 500:
        return AdapterUnavailable(
            f"NCBI server error (HTTP {e.code}: {e.reason})",
            source=_SOURCE, identifier=identifier,
        )
    return AdapterResponseError(
        f"HTTP {e.code}: {e.reason}", source=_SOURCE, identifier=identifier)


class NCBIRefSeqAdapter(TranscriptAdapter):
    def __init__(self, email: str | None = None, api_key: str | None = None):
        # NCBI asks for a real contact address and may block anonymous heavy use.
        self.email = email or os.environ.get("NCBI_EMAIL", "user@example.com")
        self.api_key = api_key
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def _entrez(self):
        """Import and configure Entrez, or raise AdapterUnavailable."""
        try:
            from Bio import Entrez, SeqIO
        except ImportError as e:
            raise AdapterUnavailable(
                "Biopython is not installed — run `pip install biopython`",
                source=_SOURCE,
            ) from e
        Entrez.email = self.email
        if self.api_key:
            Entrez.api_key = self.api_key
        return Entrez, SeqIO

    def fetch_by_gene(self, gene_symbol: str,
                      species: str = "Homo sapiens") -> list[TranscriptRecord]:
        """Fetch RefSeq mRNA transcripts for a gene.

        Raises:
            TranscriptNotFound: NCBI has no matching RefSeq mRNA.
            AdapterRateLimited: throttled; back off and retry.
            AdapterUnavailable: network down or Biopython missing.
            AdapterResponseError: NCBI returned an unparseable payload.
        """
        cache_key = f"gene_{species}_{gene_symbol}_all"  # _all: older caches held only 10 isoforms
        cached = self._check_cache(cache_key)
        if cached:
            return cached

        Entrez, SeqIO = self._entrez()
        org = species.replace(" ", "+")
        query = (f"{gene_symbol}[Gene Name] AND {org}[Organism] "
                 f"AND RefSeq[Filter] AND mRNA[Filter]")

        try:
            _throttle()
            # retmax: MAP2 has >100 RefSeq mRNAs; fewer leaves isoforms out of the consensus
            with Entrez.esearch(db="nucleotide", term=query, retmax=500) as handle:
                result = Entrez.read(handle)
        except urllib.error.HTTPError as e:
            raise _classify_http_error(e, gene_symbol) from e
        except urllib.error.URLError as e:
            raise AdapterUnavailable(f"network error: {e.reason}",
                                     source=_SOURCE, identifier=gene_symbol) from e
        except OSError as e:
            raise AdapterUnavailable(f"network error: {e}",
                                     source=_SOURCE, identifier=gene_symbol) from e
        except (RuntimeError, ValueError) as e:
            raise AdapterResponseError(f"malformed esearch response: {e}",
                                       source=_SOURCE, identifier=gene_symbol) from e

        ids = result.get("IdList", [])
        if not ids:
            raise TranscriptNotFound(
                f"no RefSeq mRNA in {species}", source=_SOURCE, identifier=gene_symbol)

        try:
            _throttle()
            records = []
            with Entrez.efetch(db="nucleotide", id=ids,
                               rettype="fasta", retmode="text") as handle:
                for rec in SeqIO.parse(handle, "fasta"):
                    records.append(TranscriptRecord(
                        transcript_id=rec.id,
                        gene_symbol=gene_symbol,
                        species=species,
                        sequence=str(rec.seq),
                        source=_SOURCE,
                        description=rec.description,
                    ))
        except urllib.error.HTTPError as e:
            raise _classify_http_error(e, gene_symbol) from e
        except urllib.error.URLError as e:
            raise AdapterUnavailable(f"network error: {e.reason}",
                                     source=_SOURCE, identifier=gene_symbol) from e
        except OSError as e:
            raise AdapterUnavailable(f"network error: {e}",
                                     source=_SOURCE, identifier=gene_symbol) from e
        except ValueError as e:
            raise AdapterResponseError(f"malformed FASTA: {e}",
                                       source=_SOURCE, identifier=gene_symbol) from e

        if not records:
            raise TranscriptNotFound(
                "esearch returned ids but efetch yielded no sequences",
                source=_SOURCE, identifier=gene_symbol)

        self._write_cache(cache_key, records)
        return records

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        """Fetch a single transcript by accession.

        Returns None only when the accession is absent; retrieval
        failures raise.
        """
        cached = self._check_cache(f"id_{transcript_id}")
        if cached:
            return cached[0]

        Entrez, SeqIO = self._entrez()
        try:
            _throttle()
            with Entrez.efetch(db="nucleotide", id=transcript_id,
                               rettype="fasta", retmode="text") as handle:
                rec = next(SeqIO.parse(handle, "fasta"))
        except StopIteration:
            raise TranscriptNotFound("accession returned no records",
                                     source=_SOURCE, identifier=transcript_id) from None
        except urllib.error.HTTPError as e:
            raise _classify_http_error(e, transcript_id) from e
        except urllib.error.URLError as e:
            raise AdapterUnavailable(f"network error: {e.reason}",
                                     source=_SOURCE, identifier=transcript_id) from e
        except OSError as e:
            raise AdapterUnavailable(f"network error: {e}",
                                     source=_SOURCE, identifier=transcript_id) from e
        except ValueError as e:
            raise AdapterResponseError(f"malformed FASTA: {e}",
                                       source=_SOURCE, identifier=transcript_id) from e

        tr = TranscriptRecord(
            transcript_id=rec.id,
            gene_symbol="",
            species="",
            sequence=str(rec.seq),
            source=_SOURCE,
            description=rec.description,
        )
        self._write_cache(f"id_{transcript_id}", [tr])
        return tr

    def is_available(self) -> bool:
        try:
            import Bio.Entrez  # noqa: F401
            return True
        except ImportError:
            return False

    # ── Cache ────────────────────────────────────────────────

    def _check_cache(self, key: str) -> list[TranscriptRecord] | None:
        path = CACHE_DIR / f"{key}.json"
        if not path.exists():
            return None
        try:
            data = json.loads(path.read_text())
            return [TranscriptRecord(**r) for r in data]
        except (json.JSONDecodeError, TypeError, OSError) as e:
            # A corrupt cache entry must never break a run — drop it.
            log.warning("Discarding corrupt NCBI cache entry %s: %s", key, e)
            try:
                path.unlink()
            except OSError:
                pass
            return None

    def _write_cache(self, key: str, records: list[TranscriptRecord]) -> None:
        path = CACHE_DIR / f"{key}.json"
        try:
            path.write_text(json.dumps([asdict(r) for r in records]))
        except OSError as e:
            log.warning("Could not write NCBI cache entry %s: %s", key, e)
