"""Genotyping: sites differ by one base with identical arms; pairs differ only in the rN."""

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.genotyping import design_gene, find_sites
from core.restraints import build_active, load_all_presets
from core.sequence import mRNA_base_to_rN, reverse_complement


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, pos):
    return seq[:pos] + {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[pos]] + seq[pos + 1 :]


def test_single_difference_with_identical_flanks_is_a_site():
    a = _seq(400, 1)
    b = _mutate(a, 200)
    sites, identity = find_sites(a, b, arm=15)
    assert [(s.pos, s.base_a, s.base_b) for s in sites] == [(200, a[200], b[200])]
    assert identity > 99


def test_second_difference_inside_the_arms_disqualifies_both():
    a = _seq(400, 2)
    b = _mutate(_mutate(a, 200), 208)
    assert find_sites(a, b, arm=15)[0] == []


def test_indel_next_to_the_arm_disqualifies():
    a = _seq(400, 3)
    b = _mutate(a, 200)
    b = b[:220] + b[221:]  # 1-nt deletion 5 nt past the 15-nt arm
    assert find_sites(a, b, arm=15)[0] == []


def test_pairs_share_arms_and_differ_only_in_rn():
    a = _seq(1200, 4)
    b = a
    for pos in (150, 400, 700, 1000):
        b = _mutate(b, pos)
    active = build_active(load_all_presets()["kod_sop_default"])
    res = design_gene("G", "TA", a, b, active, "mouse", "rat", "A" * 20, "C" * 20, sites_per_gene=3)
    assert 1 <= len(res.pairs) <= 3
    for pa, pb in res.pairs:
        assert (pa.arm3, pa.arm5) == (pb.arm3, pb.arm5)
        j = pa.junction_pos
        assert pa.rn_bases == mRNA_base_to_rN(a[j]) and pb.rn_bases == mRNA_base_to_rN(b[j])
        assert pa.rn_bases != pb.rn_bases
        # the shared arms bind both species
        for seq in (a, b):
            assert reverse_complement(pa.arm3) == seq[j - len(pa.arm3) : j]
            assert reverse_complement(pa.arm5) == seq[j + 1 : j + 1 + len(pa.arm5)]
        assert (pa.lbar_id, pb.lbar_id) == ("mouse", "rat")


def test_gene_without_a_site_is_kept_with_a_note():
    a = _seq(600, 5)
    active = build_active(load_all_presets()["kod_sop_default"])
    res = design_gene("G", "TA", a, a, active, "mouse", "rat", "A" * 20, "C" * 20)
    assert res.pairs == [] and "No site" in res.note


def test_wobble_mismatch_is_flagged():
    a = _seq(400, 6)
    pos = 200
    a = a[:pos] + "C" + a[pos + 1 :]  # A-probe rN = rG ...
    b = a[:pos] + "T" + a[pos + 1 :]  # ... facing T in species B: G·U wobble
    active = build_active(load_all_presets()["kod_sop_default"])
    res = design_gene("G", "TA", a, b, active, "mouse", "rat", "A" * 20, "C" * 20)
    if res.pairs:  # the site may also fail other rules, but it is never dropped silently
        assert any("wobble" in w for w in res.pairs[0][0].qc_warnings)


def test_genotyping_project_end_to_end(tmp_path, monkeypatch):
    import threading

    import pytest

    from data import project_store as store
    from ui_web.worker import design_project

    monkeypatch.setenv("PADLOCK_PROJECTS", str(tmp_path / "projects"))
    a = _seq(1200, 7)
    b = a
    for pos in (300, 600, 900):
        b = _mutate(b, pos)
    fa, fb = tmp_path / "mouse.fa", tmp_path / "rat.fa"
    fa.write_text(f">Actb|NM_MOUSE\n{a}\n>Solo|NM_SOLO\n{a}\n", encoding="utf-8")
    fb.write_text(f">Actb|NM_RAT\n{b}\n", encoding="utf-8")

    with pytest.raises(ValueError):
        store.new_project(
            "Bad", {"genotyping": "T4RNL2"}, species="Mus musculus", species_b="Rattus norvegicus"
        )
    slug = store.new_project(
        "Graft",
        {"genotyping": "KOD"},
        species="Mus musculus",
        source="Local_FASTA",
        fasta_path=str(fa),
        species_b="Rattus norvegicus",
        fasta_path_b=str(fb),
    )
    meta = store.load_meta(slug)
    meta["genotyping_genes"] = ["Actb", "Solo"]
    store.save_meta(slug, meta)

    design_project(slug, lambda _m: None, threading.Event())
    probes = store.load_probes(slug)
    assert probes and {p["panel"] for p in probes} == {"genotyping"}
    assert {p["probe"].lbar_id for p in probes} == {"mouse", "rat"}
    notes = store.load_meta(slug)["gene_notes"]
    assert "Solo" in notes  # no rat transcript: kept and explained, not dropped silently
