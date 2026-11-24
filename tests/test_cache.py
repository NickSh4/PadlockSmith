"""Tests for persistent caching layer (Phase 2)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import tempfile
from pathlib import Path

from core.cache import DiskCache, make_cache_key


def test_cache_put_get():
    with tempfile.TemporaryDirectory() as tmp:
        cache = DiskCache("test", base_dir=Path(tmp) / "test")
        cache.put("key1", {"data": 42})
        result = cache.get("key1")
        assert result == {"data": 42}


def test_cache_miss():
    with tempfile.TemporaryDirectory() as tmp:
        cache = DiskCache("test", base_dir=Path(tmp) / "test")
        result = cache.get("nonexistent")
        assert result is None


def test_cache_has():
    with tempfile.TemporaryDirectory() as tmp:
        cache = DiskCache("test", base_dir=Path(tmp) / "test")
        cache.put("key1", "value1")
        assert cache.has("key1")
        assert not cache.has("key2")


def test_cache_invalidate():
    with tempfile.TemporaryDirectory() as tmp:
        cache = DiskCache("test", base_dir=Path(tmp) / "test")
        cache.put("key1", "value1")
        assert cache.has("key1")
        cache.invalidate("key1")
        assert not cache.has("key1")


def test_cache_clear():
    with tempfile.TemporaryDirectory() as tmp:
        cache = DiskCache("test", base_dir=Path(tmp) / "test")
        cache.put("a", 1)
        cache.put("b", 2)
        assert cache.size() == 2
        cache.clear()
        assert cache.size() == 0


def test_cache_ttl_expired():
    with tempfile.TemporaryDirectory() as tmp:
        cache = DiskCache("test", base_dir=Path(tmp) / "test", ttl_seconds=0)
        cache.put("key1", "value1")
        # TTL=0 means immediately expired
        import time

        time.sleep(0.01)
        result = cache.get("key1")
        assert result is None


def test_make_cache_key():
    k1 = make_cache_key("a", "b", "c")
    k2 = make_cache_key("a", "b", "c")
    k3 = make_cache_key("a", "b", "d")
    assert k1 == k2
    assert k1 != k3
