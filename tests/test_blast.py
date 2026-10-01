"""Tests for the BLAST specificity wrapper.

The property that matters most: a BLAST run that FAILED must never be
reported as a probe that PASSED specificity. Previously every exception
was swallowed into an empty hit list, so a timeout looked exactly like
"no off-targets found" and the probe was ordered as clean.
"""
import subprocess
import sys
import os

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.errors import BlastUnavailable, ExternalToolError  # noqa: E402
from qc.blast import (  # noqa: E402
    BlastHit, blast_available, check_arm_specificity, run_blast,
)


ARM = "AGGCACTCTTGCCTACGCCA"

# blastn -outfmt 6: sseqid pident length mismatch evalue sstrand
CLEAN_ROW = "NM_004985.5\t100.0\t20\t0\t1e-05\tplus"
OFFTARGET_ROW = "NM_999999.1\t95.0\t20\t1\t1e-04\tplus"


class _Completed:
    def __init__(self, stdout="", stderr="", returncode=0):
        self.stdout = stdout
        self.stderr = stderr
        self.returncode = returncode


@pytest.fixture
def no_cache(monkeypatch):
    """Disable the disk cache so tests never bleed into each other."""
    class NullCache:
        def get(self, k):
            return None

        def put(self, k, v):
            return None
    monkeypatch.setattr("qc.blast.get_blast_cache", lambda: NullCache())


@pytest.fixture
def blast_present(monkeypatch):
    monkeypatch.setattr("qc.blast.blast_available", lambda: True)
    monkeypatch.setattr("shutil.which", lambda n: "/usr/bin/blastn")


def _mock_run(monkeypatch, result=None, exc=None):
    def fake(*a, **k):
        if exc is not None:
            raise exc
        return result
    monkeypatch.setattr("subprocess.run", fake)


# ═══════════════════════════════════════════════════════════
# run_blast
# ═══════════════════════════════════════════════════════════

class TestRunBlast:

    def test_parses_hits_above_threshold(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(stdout=CLEAN_ROW))
        hits = run_blast(ARM, identity_threshold=85.0, min_aligned=15)
        assert len(hits) == 1
        assert isinstance(hits[0], BlastHit)
        assert hits[0].subject_id == "NM_004985.5"
        assert hits[0].identity == 100.0

    def test_filters_hits_below_identity_threshold(self, monkeypatch, no_cache, blast_present):
        low = "NM_1\t70.0\t20\t6\t1e-02\tplus"
        _mock_run(monkeypatch, _Completed(stdout=low))
        assert run_blast(ARM, identity_threshold=85.0) == []

    def test_filters_hits_below_min_aligned(self, monkeypatch, no_cache, blast_present):
        short = "NM_1\t100.0\t8\t0\t1e-02\tplus"
        _mock_run(monkeypatch, _Completed(stdout=short))
        assert run_blast(ARM, min_aligned=15) == []

    def test_empty_output_is_no_hits(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(stdout=""))
        assert run_blast(ARM) == []

    def test_malformed_row_is_skipped_not_fatal(self, monkeypatch, no_cache, blast_present):
        mixed = f"garbage\tnot\tnumbers\tat\tall\there\n{CLEAN_ROW}"
        _mock_run(monkeypatch, _Completed(stdout=mixed))
        hits = run_blast(ARM)
        assert len(hits) == 1

    def test_missing_binary_raises_unavailable(self, monkeypatch, no_cache):
        monkeypatch.setattr("qc.blast.blast_available", lambda: False)
        with pytest.raises(BlastUnavailable):
            run_blast(ARM, remote=False)

    def test_timeout_raises_not_empty_list(self, monkeypatch, no_cache, blast_present):
        """REGRESSION: a timeout must not look like 'no off-targets'."""
        _mock_run(monkeypatch, exc=subprocess.TimeoutExpired("blastn", 120))
        with pytest.raises(ExternalToolError) as ei:
            run_blast(ARM)
        assert "timed out" in str(ei.value)

    def test_nonzero_exit_raises(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(
            stdout="", stderr="BLAST Database error: no alias file", returncode=2))
        with pytest.raises(ExternalToolError) as ei:
            run_blast(ARM, db="missing_db")
        assert "missing_db" in str(ei.value)

    def test_filenotfound_raises_unavailable(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, exc=FileNotFoundError("blastn"))
        with pytest.raises(BlastUnavailable):
            run_blast(ARM)

    def test_tempfile_cleaned_up_on_failure(self, monkeypatch, no_cache, blast_present, tmp_path):
        created: list[str] = []
        real_unlink = os.unlink

        def track_unlink(p):
            created.append(p)
            return real_unlink(p)

        monkeypatch.setattr("os.unlink", track_unlink)
        _mock_run(monkeypatch, exc=subprocess.TimeoutExpired("blastn", 120))
        with pytest.raises(ExternalToolError):
            run_blast(ARM)
        assert created, "query temp file must be unlinked even when blastn fails"

    def test_cache_hit_skips_subprocess(self, monkeypatch, blast_present):
        class HitCache:
            def get(self, k):
                return [BlastHit("NM_1", 99.0, 20, 0, 1e-9, "plus").to_dict()]

            def put(self, k, v):
                raise AssertionError("should not write on cache hit")

        monkeypatch.setattr("qc.blast.get_blast_cache", lambda: HitCache())

        def explode(*a, **k):
            raise AssertionError("subprocess must not run on cache hit")
        monkeypatch.setattr("subprocess.run", explode)

        hits = run_blast(ARM, use_cache=True)
        assert len(hits) == 1 and hits[0].subject_id == "NM_1"


# ═══════════════════════════════════════════════════════════
# check_arm_specificity — tri-state contract
# ═══════════════════════════════════════════════════════════

class TestCheckArmSpecificity:
    """True = clean, False = off-targets, None = could not determine."""

    def test_clean_run_returns_true(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(stdout=CLEAN_ROW))
        passes, msgs, n = check_arm_specificity(ARM, "NM_004985.5")
        assert passes is True
        assert n == 0
        assert any("OK" in m for m in msgs)

    def test_off_target_returns_false(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(stdout=OFFTARGET_ROW))
        passes, msgs, n = check_arm_specificity(ARM, "NM_004985.5")
        assert passes is False
        assert n == 1
        assert any("Off-target" in m for m in msgs)

    def test_blast_missing_returns_none_not_true(self, monkeypatch, no_cache):
        """REGRESSION: unknown specificity must not read as passing."""
        monkeypatch.setattr("qc.blast.blast_available", lambda: False)
        passes, msgs, n = check_arm_specificity(ARM, "NM_004985.5")
        assert passes is None, "must be UNKNOWN, never True"
        assert any("UNKNOWN" in m for m in msgs)

    def test_blast_crash_returns_none_not_true(self, monkeypatch, no_cache, blast_present):
        """REGRESSION: a crashed BLAST must not read as passing."""
        _mock_run(monkeypatch, exc=subprocess.TimeoutExpired("blastn", 120))
        passes, msgs, n = check_arm_specificity(ARM, "NM_004985.5")
        assert passes is None, "timeout must be UNKNOWN, never True"
        assert any("UNKNOWN" in m for m in msgs)

    def test_target_transcript_hit_is_not_off_target(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(stdout=CLEAN_ROW))
        passes, _msgs, n = check_arm_specificity(ARM, "NM_004985.5")
        assert passes is True and n == 0

    def test_multiple_databases_aggregate(self, monkeypatch, no_cache, blast_present):
        _mock_run(monkeypatch, _Completed(stdout=OFFTARGET_ROW))
        passes, _msgs, n = check_arm_specificity(
            ARM, "NM_004985.5", databases=["refseq_mrna", "genome"])
        assert passes is False
        assert n == 2, "off-targets from both databases should be counted"

    def test_one_db_failing_makes_result_unknown(self, monkeypatch, no_cache, blast_present):
        """If any database could not be searched, the answer is UNKNOWN."""
        calls = {"n": 0}

        def flaky(*a, **k):
            calls["n"] += 1
            if calls["n"] == 1:
                return _Completed(stdout=CLEAN_ROW)
            raise subprocess.TimeoutExpired("blastn", 120)

        monkeypatch.setattr("subprocess.run", flaky)
        passes, msgs, _n = check_arm_specificity(
            ARM, "NM_004985.5", databases=["refseq_mrna", "genome"])
        assert passes is None
        assert any("FAILED" in m for m in msgs)


class TestBlastAvailable:

    def test_reports_true_when_on_path(self, monkeypatch):
        monkeypatch.setattr("shutil.which", lambda n: "/usr/bin/blastn")
        assert blast_available() is True

    def test_reports_false_when_absent(self, monkeypatch):
        monkeypatch.setattr("shutil.which", lambda n: None)
        assert blast_available() is False


class TestBlastHit:

    def test_roundtrips_through_dict(self):
        h = BlastHit("NM_1", 98.5, 20, 1, 1e-7, "plus")
        assert BlastHit.from_dict(h.to_dict()) == h
