"""Tests for transcript adapters.

Focus: every adapter must distinguish "the gene is absent" from "we could
not find out". Returning an empty list for both is what previously let a
rate-limit or a dropped connection masquerade as a missing gene.

Network adapters are exercised through mocked transports; no test here
touches the internet.
"""

import io
import json
import os
import sys
import urllib.error

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from adapters.ensembl import EnsemblAdapter  # noqa: E402
from adapters.local_fasta import LocalFastaAdapter  # noqa: E402
from adapters.seqref import SeqRefAdapter  # noqa: E402
from core.errors import (  # noqa: E402
    AdapterRateLimited,
    AdapterResponseError,
    AdapterUnavailable,
    TranscriptNotFound,
)


def _http_error(code: int, headers: dict | None = None) -> urllib.error.HTTPError:
    return urllib.error.HTTPError(
        url="https://example.test",
        code=code,
        msg="err",
        hdrs=headers or {},
        fp=io.BytesIO(b""),
    )


# ═══════════════════════════════════════════════════════════
# LocalFastaAdapter
# ═══════════════════════════════════════════════════════════

FASTA = """>NM_001101.5 Homo sapiens actin beta (ACTB), mRNA
ATGGATGATGATATCGCCGCGCTCGTCGTCGACAACGGCTCCGGCATGTGC
>NM_003380.5 Homo sapiens vimentin (VIM), mRNA
ATGTCCACCAGGTCCGTGTCCTCGTCCTCCTACCGCAGGATGTTCGGCGGC
>NM_170707.4 Homo sapiens lamin A/C (LMNA), mRNA
ATGGAGACCCCGTCCCAGCGGCGCGCCACCCGCAGCGGGGCGCAGGCCAGC
"""


@pytest.fixture
def fasta_file(tmp_path):
    p = tmp_path / "panel.fa"
    p.write_text(FASTA)
    return str(p)


class TestLocalFasta:
    def test_finds_gene_by_symbol_token(self, fasta_file):
        recs = LocalFastaAdapter(fasta_file).fetch_by_gene("ACTB")
        assert len(recs) == 1
        assert recs[0].transcript_id == "NM_001101.5"

    def test_finds_gene_by_accession(self, fasta_file):
        recs = LocalFastaAdapter(fasta_file).fetch_by_gene("NM_003380")
        assert len(recs) == 1

    def test_matching_is_case_insensitive(self, fasta_file):
        assert LocalFastaAdapter(fasta_file).fetch_by_gene("actb")

    def test_substring_does_not_match_longer_token(self, fasta_file):
        """REGRESSION: 'VIM' must not match the word 'vimentin'.

        The previous substring implementation returned VIMENTIN for a
        'VIM' query, which would design probes against the wrong target.
        Here VIM appears only as the parenthesised symbol, so it matches
        exactly once — and a partial symbol must match nothing.
        """
        adapter = LocalFastaAdapter(fasta_file)
        recs = adapter.fetch_by_gene("VIM")
        assert len(recs) == 1
        assert recs[0].transcript_id == "NM_003380.5"

        # A prefix of a real symbol must NOT match.
        with pytest.raises(TranscriptNotFound):
            adapter.fetch_by_gene("ACT")
        with pytest.raises(TranscriptNotFound):
            adapter.fetch_by_gene("LMN")

    def test_absent_gene_raises_not_found(self, fasta_file):
        with pytest.raises(TranscriptNotFound):
            LocalFastaAdapter(fasta_file).fetch_by_gene("NOSUCHGENE")

    def test_other_genes_named_in_a_description_do_not_match(self, tmp_path):
        """REGRESSION: MYC pulled in MAX ('MYC associated factor X'), TP53 pulled in TIGAR."""
        p = tmp_path / "refseq.fa"
        p.write_text(
            ">NM_002467.6 Homo sapiens MYC proto-oncogene, bHLH transcription factor (MYC), mRNA\nACGT\n"
            ">NM_002382.5 Homo sapiens MYC associated factor X (MAX), transcript variant 1, mRNA\nACGT\n"
            ">NM_020375.3 Homo sapiens TP53 induced glycolysis regulatory phosphatase (TIGAR), mRNA\nACGT\n"
            ">ENST00000646664.1 cdna chromosome:GRCh38:7:1 gene:ENSG00000075624.17 "
            "gene_symbol:ACTB description:actin beta\nACGT\n"
        )
        adapter = LocalFastaAdapter(str(p))
        assert [r.transcript_id for r in adapter.fetch_by_gene("MYC")] == ["NM_002467.6"]
        assert [r.transcript_id for r in adapter.fetch_by_gene("ACTB")] == ["ENST00000646664.1"]
        with pytest.raises(TranscriptNotFound):
            adapter.fetch_by_gene("TP53")

    def test_missing_file_raises_unavailable_not_not_found(self, tmp_path):
        """A bad path is a config error, not evidence the gene is absent."""
        adapter = LocalFastaAdapter(str(tmp_path / "does_not_exist.fa"))
        with pytest.raises(AdapterUnavailable):
            adapter.fetch_by_gene("ACTB")

    def test_empty_path_raises_unavailable(self):
        with pytest.raises(AdapterUnavailable):
            LocalFastaAdapter("").fetch_by_gene("ACTB")

    def test_non_fasta_file_raises_unavailable(self, tmp_path):
        p = tmp_path / "notes.txt"
        p.write_text("this is not fasta at all\n")
        with pytest.raises(AdapterUnavailable):
            LocalFastaAdapter(str(p)).fetch_by_gene("ACTB")

    def test_sequence_is_uppercased_and_joined(self, tmp_path):
        p = tmp_path / "multi.fa"
        p.write_text(">GENE1 test\nacgt\nacgt\n")
        recs = LocalFastaAdapter(str(p)).fetch_by_gene("GENE1")
        assert recs[0].sequence == "ACGTACGT"

    def test_fetch_by_id_exact(self, fasta_file):
        rec = LocalFastaAdapter(fasta_file).fetch_by_id("NM_001101.5")
        assert rec is not None

    def test_fetch_by_id_absent_raises(self, fasta_file):
        with pytest.raises(TranscriptNotFound):
            LocalFastaAdapter(fasta_file).fetch_by_id("NM_999999.9")

    def test_is_available_reflects_path(self, fasta_file, tmp_path):
        assert LocalFastaAdapter(fasta_file).is_available() is True
        assert LocalFastaAdapter(str(tmp_path / "nope.fa")).is_available() is False

    def test_file_parsed_once_and_cached(self, fasta_file):
        adapter = LocalFastaAdapter(fasta_file)
        adapter.fetch_by_gene("ACTB")
        records_id = id(adapter._records)
        adapter.fetch_by_gene("VIM")
        assert id(adapter._records) == records_id


# ═══════════════════════════════════════════════════════════
# EnsemblAdapter
# ═══════════════════════════════════════════════════════════


class TestEnsemblErrorClassification:
    """HTTP status codes must map to the right typed exception."""

    def _adapter_raising(self, monkeypatch, exc):
        adapter = EnsemblAdapter()
        monkeypatch.setattr(adapter, "_check_cache", lambda k: None)

        def boom(*a, **k):
            raise exc

        monkeypatch.setattr("urllib.request.urlopen", boom)
        return adapter

    def test_429_raises_rate_limited(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, _http_error(429, {"Retry-After": "42"}))
        with pytest.raises(AdapterRateLimited) as ei:
            adapter.fetch_by_gene("ACTB")
        assert ei.value.retry_after == 42.0

    def test_429_without_retry_after_still_rate_limited(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, _http_error(429))
        with pytest.raises(AdapterRateLimited) as ei:
            adapter.fetch_by_gene("ACTB")
        assert ei.value.retry_after is None

    def test_404_raises_not_found(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, _http_error(404))
        with pytest.raises(TranscriptNotFound):
            adapter.fetch_by_gene("NOSUCHGENE")

    def test_500_raises_unavailable(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, _http_error(503))
        with pytest.raises(AdapterUnavailable):
            adapter.fetch_by_gene("ACTB")

    def test_403_raises_unavailable(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, _http_error(403))
        with pytest.raises(AdapterUnavailable):
            adapter.fetch_by_gene("ACTB")

    def test_network_error_raises_unavailable(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, urllib.error.URLError("connection refused"))
        with pytest.raises(AdapterUnavailable):
            adapter.fetch_by_gene("ACTB")

    def test_timeout_raises_unavailable(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, TimeoutError("timed out"))
        with pytest.raises(AdapterUnavailable):
            adapter.fetch_by_gene("ACTB")

    def test_400_raises_response_error(self, monkeypatch):
        adapter = self._adapter_raising(monkeypatch, _http_error(400))
        with pytest.raises(AdapterResponseError):
            adapter.fetch_by_gene("ACTB")


class TestEnsemblSuccess:
    def _mock_urlopen(self, monkeypatch, payloads):
        """Serve JSON payloads in sequence from a fake urlopen."""
        seq = list(payloads)

        class FakeResp:
            def __init__(self, data):
                self._data = json.dumps(data).encode()

            def read(self):
                return self._data

            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

        def fake_urlopen(req, timeout=None):
            return FakeResp(seq.pop(0))

        monkeypatch.setattr("urllib.request.urlopen", fake_urlopen)

    def test_gene_with_transcripts_returns_records(self, monkeypatch):
        adapter = EnsemblAdapter()
        monkeypatch.setattr(adapter, "_check_cache", lambda k: None)
        monkeypatch.setattr(adapter, "_write_cache", lambda k, r: None)
        self._mock_urlopen(
            monkeypatch,
            [
                {"Transcript": [{"id": "ENST001", "display_name": "ACTB-201"}]},
                {"seq": "ACGTACGTACGT"},
            ],
        )
        recs = adapter.fetch_by_gene("ACTB")
        assert len(recs) == 1
        assert recs[0].transcript_id == "ENST001"
        assert recs[0].sequence == "ACGTACGTACGT"
        assert recs[0].source == "Ensembl"

    def test_gene_with_no_transcripts_raises_not_found(self, monkeypatch):
        adapter = EnsemblAdapter()
        monkeypatch.setattr(adapter, "_check_cache", lambda k: None)
        self._mock_urlopen(monkeypatch, [{"Transcript": []}])
        with pytest.raises(TranscriptNotFound):
            adapter.fetch_by_gene("ACTB")

    def test_all_empty_sequences_raises_not_found(self, monkeypatch):
        adapter = EnsemblAdapter()
        monkeypatch.setattr(adapter, "_check_cache", lambda k: None)
        self._mock_urlopen(
            monkeypatch,
            [
                {"Transcript": [{"id": "ENST001"}]},
                {"seq": ""},
            ],
        )
        with pytest.raises(TranscriptNotFound):
            adapter.fetch_by_gene("ACTB")

    def test_cache_hit_skips_network(self, monkeypatch):
        from adapters.base import TranscriptRecord

        adapter = EnsemblAdapter()
        cached = [TranscriptRecord("ENST9", "ACTB", "Homo sapiens", "ACGT", "Ensembl")]
        monkeypatch.setattr(adapter, "_check_cache", lambda k: cached)

        def explode(*a, **k):
            raise AssertionError("network must not be touched on cache hit")

        monkeypatch.setattr("urllib.request.urlopen", explode)
        assert adapter.fetch_by_gene("ACTB") == cached

    def test_is_available_always_true(self):
        assert EnsemblAdapter().is_available() is True


class TestEnsemblCacheResilience:
    def test_corrupt_cache_entry_is_discarded(self, monkeypatch, tmp_path):
        monkeypatch.setattr("adapters.ensembl.CACHE_DIR", tmp_path)
        (tmp_path / "gene_Homo sapiens_ACTB.json").write_text("{not json")
        adapter = EnsemblAdapter()
        assert adapter._check_cache("gene_Homo sapiens_ACTB") is None


# ═══════════════════════════════════════════════════════════
# SeqRefAdapter
# ═══════════════════════════════════════════════════════════


class TestSeqRef:
    def test_unimplemented_raises_unavailable_not_not_found(self):
        """An unwired source must not look like 'your genes don't exist'."""
        with pytest.raises(AdapterUnavailable) as ei:
            SeqRefAdapter().fetch_by_gene("ACTB")
        assert "not implemented" in str(ei.value).lower()

    def test_fetch_by_id_raises_unavailable(self):
        with pytest.raises(AdapterUnavailable):
            SeqRefAdapter().fetch_by_id("NM_001")

    def test_is_available_requires_base_url(self):
        assert SeqRefAdapter().is_available() is False
        assert SeqRefAdapter({"base_url": "https://x.test"}).is_available() is True


# ═══════════════════════════════════════════════════════════
# NCBI adapter — dependency-guard behaviour
# ═══════════════════════════════════════════════════════════


class TestNCBI:
    def test_missing_biopython_raises_unavailable(self, monkeypatch):
        """Missing optional dep is a setup problem, not a missing gene."""
        import builtins

        from adapters.ncbi import NCBIRefSeqAdapter

        real_import = builtins.__import__

        def fake_import(name, *a, **k):
            if name.startswith("Bio"):
                raise ImportError("No module named 'Bio'")
            return real_import(name, *a, **k)

        monkeypatch.setattr(builtins, "__import__", fake_import)
        adapter = NCBIRefSeqAdapter()
        monkeypatch.setattr(adapter, "_check_cache", lambda k: None)
        with pytest.raises(AdapterUnavailable) as ei:
            adapter.fetch_by_gene("ACTB")
        assert "biopython" in str(ei.value).lower()

    def test_throttle_enforces_minimum_interval(self, monkeypatch):
        """NCBI policy is 3 req/s; the throttle must actually sleep."""
        import adapters.ncbi as ncbi

        slept: list[float] = []
        monkeypatch.setattr(ncbi.time, "sleep", lambda s: slept.append(s))
        # Simulate two calls in immediate succession.
        monkeypatch.setattr(ncbi, "_last_request_at", ncbi.time.monotonic())
        ncbi._throttle()
        assert slept, "throttle should have slept between rapid requests"
        assert slept[0] <= ncbi._MIN_REQUEST_INTERVAL
