"""Tests for the BLAST specificity wrapper.

The property that matters most: a BLAST run that FAILED must never be
reported as a probe that PASSED specificity. Previously every exception
was swallowed into an empty hit list, so a timeout looked exactly like
"no off-targets found" and the probe was ordered as clean.
"""

import os
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.errors import BlastUnavailable, ExternalToolError  # noqa: E402
from qc.blast import (  # noqa: E402
    BlastHit,
    _db_stamp,
    blast_available,
    check_arm_specificity,
    check_arms_specificity,
    run_blast,
)

ARM = "AGGCACTCTTGCCTACGCCA"

# blastn -outfmt 6: qseqid sseqid pident length mismatch evalue sstrand
CLEAN_ROW = "q0\tNM_004985.5\t100.0\t20\t0\t1e-05\tminus"
OFFTARGET_ROW = "q0\tNM_999999.1\t95.0\t20\t1\t1e-04\tminus"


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
        low = "q0\tNM_1\t70.0\t20\t6\t1e-02\tminus"
        _mock_run(monkeypatch, _Completed(stdout=low))
        assert run_blast(ARM, identity_threshold=85.0) == []

    def test_filters_hits_below_min_aligned(self, monkeypatch, no_cache, blast_present):
        short = "q0\tNM_1\t100.0\t8\t0\t1e-02\tminus"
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
        _mock_run(
            monkeypatch,
            _Completed(stdout="", stderr="BLAST Database error: no alias file", returncode=2),
        )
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
            ARM, "NM_004985.5", databases=["refseq_mrna", "genome"]
        )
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
            ARM, "NM_004985.5", databases=["refseq_mrna", "genome"]
        )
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


class TestBatch:
    def test_own_gene_records_are_not_off_target(self, monkeypatch, no_cache, blast_present):
        """REGRESSION: a GAPDH arm hit GAPDH's own NR_152150.2 (never fetched, since the design
        takes mRNA only) and a newer version of its own NM_, and both counted as off-targets."""
        rows = [
            "q0\tNR_152150.2\t100.0\t18\t0\t1e-03\tminus\tHomo sapiens glyceraldehyde-3-phosphate "
            "dehydrogenase (GAPDH), transcript variant 7, non-coding RNA",
            "q0\tNM_002046.8\t100.0\t18\t0\t1e-03\tminus\tHomo sapiens GAPDH, transcript variant 1",
            "q0\tNM_014364.5\t100.0\t18\t0\t1e-03\tminus\tHomo sapiens glyceraldehyde-3-phosphate "
            "dehydrogenase, spermatogenic (GAPDHS), mRNA",
        ]
        _mock_run(monkeypatch, _Completed(stdout="\n".join(rows)))
        ((passes, msgs, n),) = check_arms_specificity([(ARM, ["NM_002046.7"])], genes=["GAPDH"])
        assert passes is False and n == 1 and "NM_014364.5" in msgs[0]  # only GAPDHS is off-target

    def test_one_minus_strand_run_for_many_arms(self, monkeypatch, no_cache, blast_present):
        """Arms are antisense: only minus-strand hits can bind. All arms go in one blastn call."""
        calls = []

        def fake(cmd, **k):
            calls.append(cmd)
            return _Completed(stdout="q1\tNM_999999.1\t100.0\t20\t0\t1e-05\tminus")

        monkeypatch.setattr("subprocess.run", fake)
        other = "TTTTCCCCGGGGAAAATTTT"
        res = check_arms_specificity([(ARM, "NM_004985.5"), (other, ["NM_004985.5"])])
        assert len(calls) == 1 and calls[0][calls[0].index("-strand") + 1] == "minus"
        assert res[0][0] is True and res[1][0] is False and res[1][2] == 1

    def test_site_hit_counts_only_when_it_covers_both_arms(
        self, monkeypatch, no_cache, blast_present
    ):
        """A 31-nt site (15 + rN + 15): one arm alone can't circularise a padlock, so a hit
        is an off-target only with >= 10 nt on each side of the junction."""
        rows = [  # qseqid sseqid pident length mismatch evalue sstrand stitle qstart qend
            "q0\tNM_1.1\t100.0\t16\t0\t1e-03\tminus\tone arm + rN\t1\t16",
            "q0\tNM_2.1\t100.0\t21\t0\t1e-03\tminus\t10 nt each side\t6\t26",
            "q0\tNM_3.1\t100.0\t25\t0\t1e-03\tminus\t9 nt on the first arm\t7\t31",
        ]
        _mock_run(monkeypatch, _Completed(stdout="\n".join(rows)))
        site = ARM[:15] + "A" + ARM[:15]
        ((passes, msgs, n),) = check_arms_specificity(
            [(site, ["NM_9"])], spans=[(15, 16)], min_arm_overlap=10
        )
        assert passes is False and n == 1 and "NM_2.1" in msgs[0]

    def test_pipeline_blasts_the_site_the_probe_binds(self, monkeypatch):
        """The query must be the antisense of the mRNA under arm + rN + arm, with the junction
        between the arms; a wrong order would BLAST a sequence that exists nowhere."""
        import random

        from core import pipeline
        from core.restraints import build_active
        from core.sequence import reverse_complement
        from data.models import Protocol, RestraintsProfile

        seen = {}

        def fake(sites, **k):
            seen.update(sites=sites, spans=k["spans"], need=k["min_arm_overlap"])
            return [(True, [], 0)] * len(sites)

        monkeypatch.setattr(pipeline, "blast_available", lambda: True)
        monkeypatch.setattr(pipeline, "check_arms_specificity", fake)
        rng = random.Random(5)
        seq = "".join(rng.choice("ACGT") for _ in range(600))
        active = build_active(RestraintsProfile(protocol=Protocol.KOD))
        c = pipeline.run_pipeline(
            ["G"], active, Protocol.KOD, run_blast=True, isoform_sequences={"G": {"T1": seq}}
        ).candidates[0]
        j, n5, n3 = c.junction_pos, len(c.arm5), len(c.arm3)
        assert seen["sites"][0][0] == reverse_complement(seq[j - n3 : j + 1 + n5])
        assert seen["spans"][0] == (n5, n5 + 1) and seen["need"] == 10

    def test_cache_key_changes_when_db_is_rebuilt(self, tmp_path):
        db = tmp_path / "tx"
        assert _db_stamp(str(db)) == ""
        (tmp_path / "tx.nsq").write_text("x")
        first = _db_stamp(str(db))
        os.utime(tmp_path / "tx.nsq", (1, 1e9))
        assert first and _db_stamp(str(db)) != first


@pytest.mark.skipif(not blast_available(), reason="BLAST+ not installed")
def test_real_blast_finds_binding_site_not_own_sequence(tmp_path):
    import random

    from core.sequence import reverse_complement
    from qc.blast import build_db

    rng = random.Random(1)
    mrna = "".join(rng.choice("ACGT") for _ in range(600))
    arm = reverse_complement(mrna[100:122])  # antisense, as the designer stores arms
    other = "".join(rng.choice("ACGT") for _ in range(600))
    binder = other[:200] + mrna[100:122] + other[222:]  # sense site: the arm binds here
    copy = other[:200] + arm + other[222:]  # the arm's own sequence: no binding
    (tmp_path / "tx.fa").write_text(f">NM_1.1\n{mrna}\n>NM_2.1\n{binder}\n>NM_3.1\n{copy}\n")
    db = build_db(str(tmp_path / "tx.fa"), tmp_path / "db")
    passes, msgs, n = check_arm_specificity(arm, "NM_1.1", databases=[db], use_cache=False)
    assert passes is False and n == 1 and "NM_2.1" in msgs[0]


@pytest.mark.skipif(not blast_available(), reason="BLAST+ not installed")
def test_real_blast_site_flags_a_paralog_not_a_single_arm_match(tmp_path):
    """A 2-mismatch copy of the whole site is a real off-target; an exact copy of one arm
    is not, because the padlock can't circularise there."""
    import random

    from core.sequence import reverse_complement
    from qc.blast import build_db

    rng = random.Random(2)
    mrna = "".join(rng.choice("ACGT") for _ in range(600))
    site = mrna[100:131]  # 15 nt + junction base + 15 nt
    flank = "".join(rng.choice("ACGT") for _ in range(400))
    paralog = site[:4] + ("A" if site[4] != "A" else "C") + site[5:25]
    paralog += ("A" if site[25] != "A" else "C") + site[26:]
    one_arm = mrna[100:116]
    (tmp_path / "tx.fa").write_text(
        f">NM_1.1\n{mrna}\n>NM_2.1\n{flank[:200]}{one_arm}{flank[200:]}\n"
        f">NM_3.1\n{flank[:200]}{paralog}{flank[200:]}\n"
    )
    db = build_db(str(tmp_path / "tx.fa"), tmp_path / "db")
    ((passes, msgs, n),) = check_arms_specificity(
        [(reverse_complement(site), "NM_1.1")],
        databases=[db],
        use_cache=False,
        spans=[(15, 16)],
        min_arm_overlap=10,
    )
    assert passes is False and n == 1 and "NM_3.1" in msgs[0]


def test_source_mismatch_warns_only_for_a_known_other_source(tmp_path):
    from qc.blast import _id_source, source_mismatch

    assert (
        _id_source("NM_001101.5 actin") == "NCBI_RefSeq"
        and _id_source("ENSMUST00000100497.11") == "Ensembl"
    )
    db = str(tmp_path / "tx")
    assert source_mismatch(db, "Ensembl") == ""  # no sidecar: built elsewhere, unknown
    (tmp_path / "tx.source").write_text("NCBI_RefSeq")
    assert "Ensembl" in source_mismatch(db, "Ensembl")
    assert source_mismatch(db, "NCBI_RefSeq") == "" and source_mismatch(db, "Local_FASTA") == ""
