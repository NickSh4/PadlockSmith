"""Tests for NCBI rate-limit handling.

Focus: the API key must be reachable, and the throttle must hold the rate when
more than one thread is fetching. A second browser tab, or a second press of
Fetch while the first is running, shares this process — unlocked, each thread
read the same timestamp and all of them concluded they could fire now.

No test here touches the internet.
"""
import importlib
import os
import sys
import threading
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import adapters.ncbi as ncbi  # noqa: E402


def _reload_with_key(key: str | None):
    """Reimport the adapter module with NCBI_API_KEY set or absent."""
    before = os.environ.get("NCBI_API_KEY")
    if key is None:
        os.environ.pop("NCBI_API_KEY", None)
    else:
        os.environ["NCBI_API_KEY"] = key
    try:
        importlib.reload(ncbi)
        return ncbi.NCBIRefSeqAdapter()
    finally:
        if before is None:
            os.environ.pop("NCBI_API_KEY", None)
        else:
            os.environ["NCBI_API_KEY"] = before
        importlib.reload(ncbi)


def test_api_key_is_read_from_the_environment():
    """core/pipeline.py builds the adapter with no arguments, so a constructor-only
    key could never be supplied in practice."""
    adapter = _reload_with_key("test-key-123")
    assert adapter.api_key == "test-key-123"


def test_no_api_key_leaves_the_anonymous_interval():
    adapter = _reload_with_key(None)
    assert adapter.api_key == ""
    assert adapter.min_interval == ncbi._MIN_REQUEST_INTERVAL


def test_api_key_raises_the_request_rate():
    """Without this the key bought nothing: the interval was a module constant, so a
    keyed run still paced itself at NCBI's anonymous 3 requests/second."""
    keyed = _reload_with_key("test-key-123")
    assert keyed.min_interval == ncbi._KEYED_REQUEST_INTERVAL
    assert keyed.min_interval < ncbi._MIN_REQUEST_INTERVAL


def test_throttle_holds_the_rate_across_threads():
    interval, total = 0.05, 8

    def smallest_gap(n_threads):
        ncbi._last_request_at = 0.0
        stamps, guard = [], threading.Lock()

        def worker(count):
            for _ in range(count):
                ncbi._throttle(interval)
                with guard:
                    stamps.append(time.monotonic())

        threads = [
            threading.Thread(target=worker, args=(total // n_threads,))
            for _ in range(n_threads)
        ]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        stamps.sort()
        return min(b - a for a, b in zip(stamps, stamps[1:]))

    one = smallest_gap(1)
    four = smallest_gap(4)
    # Scheduler slack allowed, but four threads must not outpace one.
    assert four >= interval * 0.8, f"4 threads fired {four:.3f} s apart, interval {interval}"
    assert four >= one * 0.8, f"4 threads ({four:.3f} s) outpaced 1 thread ({one:.3f} s)"
