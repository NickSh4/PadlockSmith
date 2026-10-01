"""SeqRef adapter (pluggable placeholder with disk cache).

The live API is not implemented yet. Rather than silently returning no
results — which the pipeline would report as "gene not found" — every
uncached lookup raises ``AdapterUnavailable`` so the user is told the
source isn't wired up instead of concluding their genes don't exist.
"""
from __future__ import annotations
import json
import logging
from dataclasses import asdict
from pathlib import Path

from adapters.base import TranscriptAdapter, TranscriptRecord
from core.errors import AdapterUnavailable

log = logging.getLogger(__name__)
CACHE_DIR = Path(__file__).parent.parent / ".cache" / "seqref"

_SOURCE = "SeqRef"
_NOT_IMPLEMENTED = (
    "SeqRef API is not implemented yet — configure `base_url` and "
    "implement the client, or choose NCBI/Ensembl/Local FASTA instead"
)


class SeqRefAdapter(TranscriptAdapter):
    """Pluggable SeqRef adapter. Uses config for endpoint; caches to disk."""

    def __init__(self, config: dict | None = None):
        self.config = config or {}
        self.base_url = self.config.get("base_url", "")
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def fetch_by_gene(self, gene_symbol: str,
                      species: str = "Homo sapiens") -> list[TranscriptRecord]:
        cached = self._check_cache(f"gene_{gene_symbol}_{species}")
        if cached:
            return cached
        raise AdapterUnavailable(_NOT_IMPLEMENTED, source=_SOURCE,
                                 identifier=gene_symbol)

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        cached = self._check_cache(f"id_{transcript_id}")
        if cached:
            return cached[0]
        raise AdapterUnavailable(_NOT_IMPLEMENTED, source=_SOURCE,
                                 identifier=transcript_id)

    def is_available(self) -> bool:
        return bool(self.base_url)

    def _check_cache(self, key: str) -> list[TranscriptRecord] | None:
        path = CACHE_DIR / f"{key}.json"
        if not path.exists():
            return None
        try:
            data = json.loads(path.read_text())
            return [TranscriptRecord(**r) for r in data]
        except (json.JSONDecodeError, TypeError, OSError) as e:
            log.warning("Discarding corrupt SeqRef cache entry %s: %s", key, e)
            return None

    def _write_cache(self, key: str, records: list[TranscriptRecord]) -> None:
        path = CACHE_DIR / f"{key}.json"
        try:
            path.write_text(json.dumps([asdict(r) for r in records]))
        except OSError as e:
            log.warning("Could not write SeqRef cache entry %s: %s", key, e)
