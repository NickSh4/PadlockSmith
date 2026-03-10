"""SeqRef adapter (pluggable placeholder with disk cache)."""
from __future__ import annotations
import json
from pathlib import Path
from adapters.base import TranscriptAdapter, TranscriptRecord

CACHE_DIR = Path(__file__).parent.parent / ".cache" / "seqref"


class SeqRefAdapter(TranscriptAdapter):
    """Pluggable SeqRef adapter. Uses config for endpoint; caches to disk.
    TODO: Implement actual SeqRef API calls when endpoint is provided.
    """

    def __init__(self, config: dict | None = None):
        self.config = config or {}
        self.base_url = self.config.get("base_url", "")
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def fetch_by_gene(self, gene_symbol: str, species: str = "Homo sapiens") -> list[TranscriptRecord]:
        cached = self._check_cache(f"gene_{gene_symbol}_{species}")
        if cached:
            return cached
        # TODO: API call to SeqRef
        return []

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        cached = self._check_cache(f"id_{transcript_id}")
        if cached:
            return cached[0] if cached else None
        # TODO: API call to SeqRef
        return None

    def is_available(self) -> bool:
        return bool(self.base_url)

    def _check_cache(self, key: str) -> list[TranscriptRecord] | None:
        path = CACHE_DIR / f"{key}.json"
        if path.exists():
            data = json.loads(path.read_text())
            return [TranscriptRecord(**r) for r in data]
        return None

    def _write_cache(self, key: str, records: list[TranscriptRecord]):
        path = CACHE_DIR / f"{key}.json"
        from dataclasses import asdict
        path.write_text(json.dumps([asdict(r) for r in records]))
