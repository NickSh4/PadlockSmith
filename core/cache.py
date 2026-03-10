"""Persistent caching layer (Phase 2).

Caches: transcript sequences, BLAST results, k-mer indices.
Storage: JSON files in .cache/ directory, keyed by content hash.
"""
from __future__ import annotations
import json
import hashlib
import threading
import time
from pathlib import Path
from typing import Optional, Any

CACHE_DIR = Path(__file__).parent.parent / ".cache"


class DiskCache:
    """Simple disk-backed cache with TTL support."""

    def __init__(self, namespace: str, base_dir: Path | None = None, ttl_seconds: int = 86400 * 7):
        self.namespace = namespace
        self.base_dir = (base_dir or CACHE_DIR) / namespace
        self.ttl_seconds = ttl_seconds
        self._lock = threading.Lock()
        self.base_dir.mkdir(parents=True, exist_ok=True)

    def _key_to_path(self, key: str) -> Path:
        h = hashlib.sha256(key.encode()).hexdigest()[:32]
        return self.base_dir / f"{h}.json"

    def get(self, key: str) -> Optional[Any]:
        """Get cached value, or None if expired/missing."""
        with self._lock:
            path = self._key_to_path(key)
            if not path.exists():
                return None
            try:
                data = json.loads(path.read_text())
                if time.time() - data.get("timestamp", 0) > self.ttl_seconds:
                    path.unlink(missing_ok=True)
                    return None
                return data.get("value")
            except (json.JSONDecodeError, KeyError):
                path.unlink(missing_ok=True)
                return None

    def put(self, key: str, value: Any):
        """Store value with current timestamp."""
        with self._lock:
            path = self._key_to_path(key)
            data = {
                "key": key,
                "timestamp": time.time(),
                "value": value,
            }
            path.write_text(json.dumps(data, default=str))

    def has(self, key: str) -> bool:
        return self.get(key) is not None

    def invalidate(self, key: str):
        with self._lock:
            path = self._key_to_path(key)
            path.unlink(missing_ok=True)

    def clear(self):
        """Clear all entries in this namespace."""
        with self._lock:
            for f in self.base_dir.glob("*.json"):
                f.unlink(missing_ok=True)

    def size(self) -> int:
        with self._lock:
            return sum(1 for _ in self.base_dir.glob("*.json"))


# Singleton caches for common use
_transcript_cache: Optional[DiskCache] = None
_blast_cache: Optional[DiskCache] = None
_kmer_cache: Optional[DiskCache] = None


def get_transcript_cache() -> DiskCache:
    global _transcript_cache
    if _transcript_cache is None:
        _transcript_cache = DiskCache("transcripts", ttl_seconds=86400 * 30)
    return _transcript_cache


def get_blast_cache() -> DiskCache:
    global _blast_cache
    if _blast_cache is None:
        _blast_cache = DiskCache("blast", ttl_seconds=86400 * 7)
    return _blast_cache


def get_kmer_cache() -> DiskCache:
    global _kmer_cache
    if _kmer_cache is None:
        _kmer_cache = DiskCache("kmer_indices", ttl_seconds=86400 * 7)
    return _kmer_cache


def make_cache_key(*parts: str) -> str:
    """Create a deterministic cache key from parts."""
    combined = "|".join(str(p) for p in parts)
    return hashlib.sha256(combined.encode()).hexdigest()
