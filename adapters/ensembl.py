"""Ensembl REST API adapter.

Raises typed errors from ``core.errors`` so the pipeline can distinguish
"this gene does not exist" from "we could not reach Ensembl".
"""
from __future__ import annotations
import json
import logging
import urllib.error
import urllib.request
from dataclasses import asdict
from pathlib import Path

from adapters.base import TranscriptAdapter, TranscriptRecord
from core.errors import (
    AdapterRateLimited, AdapterResponseError, AdapterUnavailable,
    TranscriptNotFound,
)

log = logging.getLogger(__name__)
CACHE_DIR = Path(__file__).parent.parent / ".cache" / "ensembl"

_SOURCE = "Ensembl"
_TIMEOUT = 15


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
            "rate limited by Ensembl", source=_SOURCE, identifier=identifier,
            retry_after=retry_after,
        )
    if e.code == 404:
        return TranscriptNotFound(
            "no such gene/transcript in Ensembl",
            source=_SOURCE, identifier=identifier)
    if e.code in (401, 403):
        return AdapterUnavailable(f"access denied (HTTP {e.code})",
                                  source=_SOURCE, identifier=identifier)
    if e.code >= 500:
        return AdapterUnavailable(f"Ensembl server error (HTTP {e.code}: {e.reason})",
                                  source=_SOURCE, identifier=identifier)
    return AdapterResponseError(f"HTTP {e.code}: {e.reason}",
                                source=_SOURCE, identifier=identifier)


class EnsemblAdapter(TranscriptAdapter):
    BASE_URL = "https://rest.ensembl.org"

    def __init__(self):
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def _get_json(self, url: str, identifier: str) -> dict:
        """GET a JSON payload, translating failures into typed errors."""
        req = urllib.request.Request(
            url, headers={"Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=_TIMEOUT) as resp:
                return json.loads(resp.read())
        except urllib.error.HTTPError as e:
            raise _classify_http_error(e, identifier) from e
        except urllib.error.URLError as e:
            raise AdapterUnavailable(f"network error: {e.reason}",
                                     source=_SOURCE, identifier=identifier) from e
        except TimeoutError as e:
            raise AdapterUnavailable(f"request timed out after {_TIMEOUT}s",
                                     source=_SOURCE, identifier=identifier) from e
        except OSError as e:
            raise AdapterUnavailable(f"network error: {e}",
                                     source=_SOURCE, identifier=identifier) from e
        except json.JSONDecodeError as e:
            raise AdapterResponseError(f"invalid JSON: {e}",
                                       source=_SOURCE, identifier=identifier) from e

    def fetch_by_gene(self, gene_symbol: str,
                      species: str = "Homo sapiens") -> list[TranscriptRecord]:
        """Fetch cDNA for every transcript of a gene.

        Raises:
            TranscriptNotFound: Ensembl has no such symbol in this species.
            AdapterRateLimited: throttled; back off and retry.
            AdapterUnavailable: network down or host unreachable.
            AdapterResponseError: unparseable payload.
        """
        cache_key = f"gene_{species}_{gene_symbol}"
        cached = self._check_cache(cache_key)
        if cached:
            return cached

        sp = species.lower().replace(" ", "_")
        url = (f"{self.BASE_URL}/lookup/symbol/{sp}/{gene_symbol}"
               f"?expand=1;content-type=application/json")
        data = self._get_json(url, gene_symbol)

        transcripts = data.get("Transcript", [])
        if not transcripts:
            raise TranscriptNotFound(f"no transcripts listed in {species}",
                                     source=_SOURCE, identifier=gene_symbol)

        records = []
        for t in transcripts:
            tid = t.get("id", "")
            if not tid:
                continue
            seq_url = (f"{self.BASE_URL}/sequence/id/{tid}"
                       f"?type=cdna;content-type=application/json")
            seq_data = self._get_json(seq_url, tid)
            seq = seq_data.get("seq", "")
            if not seq:
                log.warning("Ensembl returned empty sequence for %s", tid)
                continue
            records.append(TranscriptRecord(
                transcript_id=tid,
                gene_symbol=gene_symbol,
                species=species,
                sequence=seq,
                source=_SOURCE,
                description=t.get("display_name", ""),
            ))

        if not records:
            raise TranscriptNotFound("all transcripts had empty sequences",
                                     source=_SOURCE, identifier=gene_symbol)

        self._write_cache(cache_key, records)
        return records

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        cached = self._check_cache(f"id_{transcript_id}")
        if cached:
            return cached[0]

        url = (f"{self.BASE_URL}/sequence/id/{transcript_id}"
               f"?type=cdna;content-type=application/json")
        data = self._get_json(url, transcript_id)
        seq = data.get("seq", "")
        if not seq:
            raise TranscriptNotFound("empty sequence returned",
                                     source=_SOURCE, identifier=transcript_id)

        tr = TranscriptRecord(
            transcript_id=transcript_id,
            gene_symbol="",
            species="",
            sequence=seq,
            source=_SOURCE,
        )
        self._write_cache(f"id_{transcript_id}", [tr])
        return tr

    def is_available(self) -> bool:
        return True  # REST API, no local dependencies

    # ── Cache ────────────────────────────────────────────────

    def _check_cache(self, key: str) -> list[TranscriptRecord] | None:
        path = CACHE_DIR / f"{key}.json"
        if not path.exists():
            return None
        try:
            data = json.loads(path.read_text())
            return [TranscriptRecord(**r) for r in data]
        except (json.JSONDecodeError, TypeError, OSError) as e:
            log.warning("Discarding corrupt Ensembl cache entry %s: %s", key, e)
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
            log.warning("Could not write Ensembl cache entry %s: %s", key, e)
