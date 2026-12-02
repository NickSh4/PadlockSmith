"""Integration tests for the pipeline orchestrator.

Covers run_pipeline and run_variant_pipeline end-to-end against mock
adapters, plus the shared stages. The critical behaviour under test is
that a gene which FAILED to download is never silently reported as a gene
that does not exist — conflating those produces an incomplete probe panel
with no warning to the user.
"""

import os
import sys
import threading

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from adapters.base import TranscriptRecord  # noqa: E402
from core.errors import (  # noqa: E402
    AdapterRateLimited,
    AdapterUnavailable,
    TranscriptNotFound,
)
from core.pipeline import (  # noqa: E402
    FetchOutcome,
    PipelineResult,
    fetch_sequences_for_genes,
    run_pipeline,
    run_variant_pipeline,
    select_non_overlapping,
)
from core.restraints import build_active  # noqa: E402
from core.variants import VariantSpec  # noqa: E402
from data.models import ProbeCandidate, ProbeTarget, Protocol, RestraintsProfile  # noqa: E402

# ── Fixtures ────────────────────────────────────────────────


def _synthetic_mrna(seed: str = "ATGCGATCGATCGATCGATCGATCGATCGATC", repeats: int = 8) -> str:
    """A long, low-complexity-free mRNA that reliably yields candidates."""
    return seed * repeats


def _permissive_profile(protocol=Protocol.KOD) -> RestraintsProfile:
    """Wide-open restraints so tests exercise plumbing, not filtering."""
    return RestraintsProfile(
        protocol=protocol,
        arm_length_min=15,
        arm_length_max=22,
        tm_min=0,
        tm_max=100,
        gc_min=0,
        gc_max=1,
        tm_delta_max=50.0,
        homopolymer_max=20,
        total_probe_length_min=10,
        total_probe_length_max=500,
        max_candidates_per_target=200,
        top_n_per_gene=20,
        target_window=30,
    )


def _active(protocol=Protocol.KOD):
    return build_active(_permissive_profile(protocol))


class MockAdapter:
    """Configurable transcript adapter for pipeline tests."""

    def __init__(self, sequences=None, raises=None):
        # sequences: {gene: {transcript_id: seq}}
        self.sequences = sequences or {}
        # raises: {gene: Exception instance}
        self.raises = raises or {}
        self.calls: list[str] = []

    def fetch_by_gene(self, gene_symbol, species="Homo sapiens"):
        self.calls.append(gene_symbol)
        if gene_symbol in self.raises:
            raise self.raises[gene_symbol]
        if gene_symbol not in self.sequences:
            raise TranscriptNotFound("absent", source="Mock", identifier=gene_symbol)
        return [
            TranscriptRecord(
                transcript_id=tid,
                gene_symbol=gene_symbol,
                species=species,
                sequence=seq,
                source="Mock",
            )
            for tid, seq in self.sequences[gene_symbol].items()
        ]

    def fetch_by_id(self, transcript_id):
        return None

    def is_available(self):
        return True


@pytest.fixture
def patch_adapter(monkeypatch):
    """Install a MockAdapter as the pipeline's adapter factory."""

    def _install(adapter):
        monkeypatch.setattr("core.pipeline._get_adapter", lambda *a, **k: adapter)
        return adapter

    return _install


# ── fetch_sequences_for_genes: failure classification ───────


class TestFetchClassification:
    """The core correctness property: absent != failed-to-retrieve."""

    def test_found_gene_populates_sequences(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_001": _synthetic_mrna()}}))
        out = fetch_sequences_for_genes(["ACTB"], "Homo sapiens", "NCBI")
        assert out.found == ["ACTB"]
        assert not out.not_found and not out.failed
        assert "NM_001" in out.sequences["ACTB"]

    def test_absent_gene_goes_to_not_found(self, patch_adapter):
        patch_adapter(MockAdapter({}))
        out = fetch_sequences_for_genes(["NOSUCHGENE"], "Homo sapiens", "NCBI")
        assert out.not_found == ["NOSUCHGENE"]
        assert not out.failed, "genuine absence must not be a failure"

    def test_rate_limited_gene_goes_to_failed_not_absent(self, patch_adapter):
        """A 429 must never be reported as 'gene does not exist'."""
        patch_adapter(
            MockAdapter(
                raises={
                    "ACTB": AdapterRateLimited(
                        "throttled", source="NCBI", identifier="ACTB", retry_after=30
                    )
                }
            )
        )
        out = fetch_sequences_for_genes(["ACTB"], "Homo sapiens", "NCBI")
        assert "ACTB" in out.failed
        assert "ACTB" not in out.not_found
        assert "retry" in out.failed["ACTB"].lower()

    def test_network_failure_goes_to_failed_not_absent(self, patch_adapter):
        patch_adapter(
            MockAdapter(
                raises={"TP53": AdapterUnavailable("network unreachable", source="Ensembl")}
            )
        )
        out = fetch_sequences_for_genes(["TP53"], "Homo sapiens", "Ensembl")
        assert "TP53" in out.failed
        assert "TP53" not in out.not_found

    def test_mixed_batch_is_partitioned_correctly(self, patch_adapter):
        patch_adapter(
            MockAdapter(
                sequences={"ACTB": {"NM_1": _synthetic_mrna()}},
                raises={"TP53": AdapterUnavailable("network down", source="NCBI")},
            )
        )
        out = fetch_sequences_for_genes(["ACTB", "TP53", "GHOST"], "Homo sapiens", "NCBI")
        assert out.found == ["ACTB"]
        assert out.not_found == ["GHOST"]
        assert list(out.failed) == ["TP53"]

    def test_invalid_bases_are_dropped_not_crashed(self, patch_adapter):
        patch_adapter(MockAdapter({"BAD": {"NM_X": "ATGCXXXZZZ"}}))
        out = fetch_sequences_for_genes(["BAD"], "Homo sapiens", "NCBI")
        assert out.not_found == ["BAD"]
        assert "BAD" not in out.sequences

    def test_preloaded_sequences_skip_the_adapter(self, patch_adapter):
        adapter = patch_adapter(MockAdapter({}))
        out = fetch_sequences_for_genes(
            ["ACTB"],
            "Homo sapiens",
            "NCBI",
            isoform_sequences={"ACTB": {"NM_1": _synthetic_mrna()}},
        )
        assert out.found == ["ACTB"]
        assert adapter.calls == [], "adapter must not be called for preloaded genes"

    def test_outcome_unpacks_as_legacy_triple(self, patch_adapter):
        """Backwards compatibility with `seqs, found, not_found = ...`."""
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        seqs, found, not_found = fetch_sequences_for_genes(["ACTB"], "Homo sapiens", "NCBI")
        assert found == ["ACTB"] and not_found == [] and "ACTB" in seqs

    def test_cancel_event_stops_fetch_early(self, patch_adapter):
        adapter = patch_adapter(
            MockAdapter({g: {"NM_1": _synthetic_mrna()} for g in ["A", "B", "C"]})
        )
        ev = threading.Event()
        ev.set()
        out = fetch_sequences_for_genes(["A", "B", "C"], "Homo sapiens", "NCBI", cancel_event=ev)
        assert adapter.calls == [], "pre-set cancel must prevent all fetches"
        assert out.found == []


# ── run_pipeline end-to-end ─────────────────────────────────


class TestRunPipeline:
    def test_happy_path_produces_candidates(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD)
        assert res.success
        assert res.genes_found == ["ACTB"]
        assert len(res.candidates) > 0

    def test_result_reports_failed_genes_separately(self, patch_adapter):
        patch_adapter(
            MockAdapter(
                sequences={"ACTB": {"NM_1": _synthetic_mrna()}},
                raises={"TP53": AdapterRateLimited("429", source="NCBI")},
            )
        )
        res = run_pipeline(["ACTB", "TP53"], _active(), Protocol.KOD)
        assert "TP53" in res.genes_failed
        assert "TP53" not in res.genes_not_found
        assert res.has_retryable_failures is True

    def test_no_retryable_failures_on_clean_run(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD)
        assert res.has_retryable_failures is False

    def test_gene_progress_is_reported_before_each_gene(self, patch_adapter):
        patch_adapter(
            MockAdapter({g: {"NM_1": _synthetic_mrna()} for g in ("ACTB", "TP53", "GAPDH")})
        )
        calls: list[tuple[int, int]] = []
        run_pipeline(
            ["ACTB", "TP53", "GAPDH"],
            _active(),
            Protocol.KOD,
            on_gene_progress=lambda i, n: calls.append((i, n)),
        )
        assert calls == [(0, 3), (1, 3), (2, 3)]

    def test_all_genes_unresolved_aborts_gracefully(self, patch_adapter):
        patch_adapter(MockAdapter({}))
        res = run_pipeline(["GHOST"], _active(), Protocol.KOD)
        assert res.success is False
        assert res.candidates == []
        assert any("No genes resolved" in m for m in res.log_messages)

    def test_cancellation_marks_result_cancelled(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        ev = threading.Event()
        ev.set()
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD, cancel_event=ev)
        assert res.cancelled is True
        assert res.success is False

    def test_provenance_attached_when_enabled(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        res = run_pipeline(
            ["ACTB"], _active(), Protocol.KOD, enable_provenance=True, genome_build="GRCh38"
        )
        assert res.candidates
        prov = res.candidates[0].provenance
        assert prov is not None
        assert prov.genome_build == "GRCh38"
        assert prov.transcript_source == "NCBI"
        assert prov.restraints_hash

    def test_anchor_applied_to_every_candidate(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD, anchor_name="Anchor1")
        assert res.candidates
        assert all(c.anchor_seq for c in res.candidates)

    def test_blast_skipped_leaves_pass_unset(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD, run_blast=False)
        assert any("BLAST QC skipped" in m for m in res.log_messages)

    def test_max_probes_per_gene_is_enforced(self, patch_adapter):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna(repeats=20)}}))
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD, max_probes_per_gene=2)
        assert len(res.candidates) <= 2

    def test_all_three_protocols_run(self, patch_adapter):
        for proto in (Protocol.KOD, Protocol.T4RNL2, Protocol.SCRINSHOT):
            patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
            res = run_pipeline(["ACTB"], _active(proto), proto)
            assert res.success, f"{proto.value} pipeline failed"

    def test_fatal_error_is_captured_not_raised(self, patch_adapter, monkeypatch):
        patch_adapter(MockAdapter({"ACTB": {"NM_1": _synthetic_mrna()}}))
        monkeypatch.setattr(
            "core.pipeline.build_designable_regions",
            lambda **kw: (_ for _ in ()).throw(RuntimeError("boom")),
        )
        res = run_pipeline(["ACTB"], _active(), Protocol.KOD)
        assert res.success is False
        assert any("FATAL" in m for m in res.log_messages)


# ── run_variant_pipeline ────────────────────────────────────


class TestRunVariantPipeline:
    def _kras_spec(self, generate_wt=True):
        # hgvs / probe_name_* are computed properties on VariantSpec.
        return VariantSpec(
            gene="KRAS",
            cds_pos=35,
            ref_base="G",
            alt_base="A",
            protein_change="p.G12D",
            codon=12,
            generate_wt=generate_wt,
        )

    def test_variant_pipeline_runs(self, patch_adapter):
        patch_adapter(MockAdapter({"KRAS": {"NM_004985": _synthetic_mrna()}}))
        res = run_variant_pipeline([self._kras_spec()], _active(), Protocol.KOD)
        assert res.success

    def test_one_probe_per_allele_even_with_a_wide_arm_range(self, patch_adapter):
        # REGRESSION: arm lengths 15-21 gave 20 MUT + 20 WT probes per variant, all with one probe id
        from data.project_store import probe_id

        patch_adapter(MockAdapter({"KRAS": {"NM_004985": _synthetic_mrna()}}))
        res = run_variant_pipeline([self._kras_spec()], _active(), Protocol.KOD)
        ids = [probe_id(c) for c in res.candidates]
        assert sorted(ids) == ["KRAS_NM_004985_34_KOD_MUT", "KRAS_NM_004985_34_KOD_WT"]
        mut, wt = sorted(res.candidates, key=lambda c: c.target.variant_alt is None)
        assert (mut.arm3, mut.arm5) == (wt.arm3, wt.arm5) and mut.rn_bases != wt.rn_bases

    def test_t4rnl2_cannot_design_mutation_probes(self):
        with pytest.raises(ValueError, match="can't detect mutations"):
            run_variant_pipeline([self._kras_spec()], _active(), Protocol.T4RNL2)

    def test_variant_maps_onto_the_transcript_whose_ref_base_matches(self, patch_adapter):
        # NCBI lists isoforms in no useful order; a short first one must not skip the variant
        patch_adapter(
            MockAdapter(
                {
                    "KRAS": {
                        "XM_1": _synthetic_mrna(),
                        "NM_short": "ATGAAA",
                        "NM_004985": _synthetic_mrna(),
                    }
                }
            )
        )
        res = run_variant_pipeline([self._kras_spec()], _active(), Protocol.KOD)
        assert res.candidates and {c.target.transcript_id for c in res.candidates} == {"NM_004985"}

    def test_variant_gene_retrieval_failure_is_reported(self, patch_adapter):
        patch_adapter(
            MockAdapter(raises={"KRAS": AdapterUnavailable("network down", source="NCBI")})
        )
        res = run_variant_pipeline([self._kras_spec()], _active(), Protocol.KOD)
        assert "KRAS" in res.genes_failed
        assert res.success is False

    def test_variant_pipeline_cancellation(self, patch_adapter):
        patch_adapter(MockAdapter({"KRAS": {"NM_1": _synthetic_mrna()}}))
        ev = threading.Event()
        ev.set()
        res = run_variant_pipeline([self._kras_spec()], _active(), Protocol.KOD, cancel_event=ev)
        assert res.cancelled is True


# ── select_non_overlapping ──────────────────────────────────


class TestSelectNonOverlapping:
    def _cand(self, junction_pos: int) -> ProbeCandidate:
        target = ProbeTarget(
            gene_symbol="G",
            transcript_id="T",
            mrna_sequence="A" * 500,
            target_start=0,
            target_end=500,
        )
        return ProbeCandidate(
            target=target,
            protocol=Protocol.KOD,
            arm5="A" * 20,
            arm3="T" * 20,
            junction_pos=junction_pos,
            junction_shift=0,
        )

    def test_empty_input(self):
        assert select_non_overlapping([], arm_length=20) == []

    def test_single_candidate_is_selected(self):
        out = select_non_overlapping([self._cand(100)], arm_length=20)
        assert len(out) == 1

    def test_overlapping_candidates_are_rejected(self):
        cands = [self._cand(100), self._cand(105), self._cand(110)]
        out = select_non_overlapping(cands, arm_length=20)
        assert len(out) == 1, "probes 5nt apart must not both be selected"

    def test_well_separated_candidates_all_selected(self):
        cands = [self._cand(0), self._cand(100), self._cand(200)]
        out = select_non_overlapping(cands, arm_length=20)
        assert len(out) == 3

    def test_min_spacing_widens_exclusion(self):
        cands = [self._cand(0), self._cand(45)]
        assert len(select_non_overlapping(cands, arm_length=20)) == 2
        assert len(select_non_overlapping(cands, arm_length=20, min_spacing=50)) == 1

    def test_output_sorted_by_position(self):
        cands = [self._cand(200), self._cand(0), self._cand(100)]
        out = select_non_overlapping(cands, arm_length=20)
        positions = [c.junction_pos for c in out]
        assert positions == sorted(positions)


# ── PipelineResult ──────────────────────────────────────────


class TestPipelineResult:
    def test_defaults_are_empty(self):
        r = PipelineResult()
        assert r.candidates == [] and r.genes_failed == {}
        assert r.success is True and r.cancelled is False

    def test_has_retryable_failures_reflects_failed_dict(self):
        r = PipelineResult()
        assert r.has_retryable_failures is False
        r.genes_failed["X"] = "rate limited"
        assert r.has_retryable_failures is True


class TestFetchOutcome:
    def test_iterates_as_triple(self):
        o = FetchOutcome(
            sequences={"A": {"t": "ACGT"}}, found=["A"], not_found=["B"], failed={"C": "boom"}
        )
        seqs, found, not_found = o
        assert found == ["A"] and not_found == ["B"] and "A" in seqs
