"""Regression tests for bugs found in the 2026-10-16 audit."""

import copy
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from cli import _default_preset, _load_barcodes
from core.pipeline import run_pipeline, select_non_overlapping
from core.restraints import build_active, load_all_presets
from core.sequence import mRNA_base_to_rN, reverse_complement
from core.variants import find_cds_start_with_context
from data.models import ProbeScore, Protocol, RestraintsProfile
from export.idt_export import export_idt_order
from qc.kmer import KmerIndex, kmer_prefilter


def _random_seq(n, seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture(scope="module")
def kod_result():
    seq = _random_seq(2000)
    active = build_active(RestraintsProfile(protocol=Protocol.KOD))
    result = run_pipeline(
        ["G"], active, Protocol.KOD, isoform_sequences={"G": {"T1": seq}}, max_probes_per_gene=100
    )
    assert result.success
    return seq, active, result.candidates


def test_long_transcript_is_tiled(kod_result):
    seq, _, cands = kod_result
    assert len(cands) >= 10, f"2 kb transcript gave only {len(cands)} probes"


def test_rn_and_arms_match_the_junction(kod_result):
    seq, _, cands = kod_result
    for c in cands:
        j = c.junction_pos
        assert c.rn_bases == mRNA_base_to_rN(seq[j])
        assert reverse_complement(c.arm3) == seq[j - len(c.arm3) : j]
        assert reverse_complement(c.arm5) == seq[j + 1 : j + 1 + len(c.arm5)]


def test_selected_probes_keep_spacing(kod_result):
    _, active, cands = kod_result
    gap = 2 * active.get("arm_length_max")
    pos = [c.junction_pos for c in cands]
    assert all(b - a >= gap for a, b in zip(pos, pos[1:]))


def test_selection_prefers_higher_score(kod_result):
    _, _, cands = kod_result
    a, b = copy.deepcopy(cands[:2])
    b.junction_pos = a.junction_pos + 1  # make them overlap
    a.score, b.score = ProbeScore(total=0.4), ProbeScore(total=0.9)
    assert select_non_overlapping([a, b], arm_length=20) == [b]


def test_kmer_flags_arm_shared_with_another_gene():
    shared = _random_seq(40, seed=2)
    idx = KmerIndex(k=15)
    idx.add_sequence("GENE_A", _random_seq(50, seed=3) + shared)
    idx.add_sequence("GENE_B", shared + _random_seq(50, seed=4))
    arm = reverse_complement(shared[:20])
    passed, hits, _ = kmer_prefilter(arm, arm, "GENE_A", idx, max_hits=0)
    assert not passed and hits > 0


def test_idt_export_refuses_placeholder_barcode(kod_result, tmp_path):
    _, _, cands = kod_result
    with pytest.raises(ValueError, match="No barcode"):
        export_idt_order(cands, tmp_path / "order.csv")
    assert not (tmp_path / "order.csv").exists()


def test_idt_names_are_unique(kod_result, tmp_path):
    cands = copy.deepcopy(kod_result[2])
    for c in cands:
        c.lbar_seq = "ACGT" * 5
    path = tmp_path / "order.csv"
    export_idt_order(cands, path)
    names = [line.split(",")[0] for line in path.read_text(encoding="utf-8").splitlines()[1:]]
    assert len(names) == len(set(names)) == len(cands)


def test_cds_start_skips_upstream_orf():
    utr = "AAAGCCATGGCTTAAGG"  # uATG at 6 opens a 3-codon uORF
    mrna = utr + "ATG" + "GCT" * 50 + "TAA" + "AAAA"
    pos, _ = find_cds_start_with_context(mrna)
    assert pos == len(utr)


def test_cli_default_preset_exists():
    presets = load_all_presets()
    for p in Protocol:
        assert _default_preset(p) in presets


def test_cli_names_genes_that_failed_to_download(tmp_path, monkeypatch, capsys):
    """REGRESSION: `design` exited 0 without naming a rate-limited gene, and `batch` left it
    out of its failed list, so a script could order a panel that silently lacked it."""
    import cli
    from core.pipeline import FetchOutcome, PipelineResult

    monkeypatch.setattr(
        cli,
        "run_pipeline",
        lambda **k: PipelineResult(genes_found=["KRAS"], genes_failed={"EGFR": "rate limited"}),
    )
    out = tmp_path / "p.csv"
    monkeypatch.setattr(
        sys, "argv", ["cli", "design", "--genes", "KRAS,EGFR", "--output", str(out)]
    )
    assert cli.main() == 1 and "EGFR" in capsys.readouterr().out

    monkeypatch.setattr(
        cli,
        "fetch_sequences_for_genes",
        lambda *a, **k: FetchOutcome(failed={"EGFR": "rate limited"}),
    )
    (tmp_path / "genes.txt").write_text("EGFR\n", encoding="utf-8")
    argv = [
        "cli",
        "batch",
        "--gene-list",
        str(tmp_path / "genes.txt"),
        "--output-dir",
        str(tmp_path),
    ]
    monkeypatch.setattr(sys, "argv", argv)
    assert cli.main() == 1 and "Failed genes: EGFR" in capsys.readouterr().out


def test_batch_worker_checks_kmers_against_the_other_genes(tmp_path, monkeypatch):
    """REGRESSION: each batch worker indexed only its own gene, so arms shared with another
    gene of the batch passed the k-mer filter that the normal design run would flag."""
    import csv

    import cli
    from core.pipeline import build_kmer_index

    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(1500))
    alone = "".join(rng.choice("ACGT") for _ in range(1500))
    full = build_kmer_index({"A": {"TA": seq}, "B": {"TB": seq}, "C": {"TC": alone}}, 15)
    shared = full.shared_only()  # B carries every arm of A; C shares nothing
    assert 0 < shared.num_kmers < full.num_kmers
    monkeypatch.setattr(cli, "_BATCH_INDEX", None)  # restored after the test
    cli._init_batch_worker(shared)
    # SCRINSHOT's 20-23 nt arms hold 6-9 15-mers, enough to exceed kmer_max_hits=3
    gene, ok = cli._design_single_gene_worker(
        "A",
        "Homo sapiens",
        Protocol.SCRINSHOT,
        "NCBI",
        "",
        False,
        build_active(load_all_presets()["scrinshot_sop_default"]),
        tmp_path,
        "csv",
        {"TA": seq},
        {},
    )
    with open(tmp_path / "A.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert ok and rows and {r["kmer_pass"] for r in rows} == {"False"}


def test_load_barcodes(tmp_path):
    f = tmp_path / "bc.csv"
    f.write_text("gene,barcode\nKRAS,acgtacgt\n", encoding="utf-8")
    assert _load_barcodes(str(f)) == {"KRAS": "ACGTACGT"}
    f.write_text("KRAS,ACGN\n", encoding="utf-8")
    with pytest.raises(ValueError):
        _load_barcodes(str(f))


def test_every_mutation_gets_a_probe():
    # The junction is locked on the variant, so rule misses must warn, not drop the mutation.
    from core.designer import design_variant_probes

    seq = _random_seq(1200, seed=11)
    preset = load_all_presets()["kod_sop_default"]
    active = build_active(preset)
    for pos in range(100, 1100, 50):
        alt = "A" if seq[pos] != "A" else "C"
        probes = design_variant_probes(seq, pos, "G", "T", seq[pos], alt, active, Protocol.KOD)
        assert any(p.target.variant_alt == alt for p in probes), pos


def test_idt_names_are_order_safe(kod_result, tmp_path):
    c = copy.deepcopy(kod_result[2][0])
    c.lbar_seq, c.lbar_id = "ACGT" * 5, "KRAS_c35G>A"
    path = tmp_path / "order.csv"
    export_idt_order([c], path)
    name = path.read_text(encoding="utf-8").splitlines()[1].split(",")[0]
    assert ">" not in name and "c35G-A" in name
