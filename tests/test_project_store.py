"""Project folders: create, design merge with locks, states, rename/duplicate/delete, history."""

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from core.pipeline import run_pipeline
from core.restraints import build_active, load_all_presets
from data import project_store as store
from data.models import Protocol


@pytest.fixture(autouse=True)
def tmp_root(tmp_path, monkeypatch):
    monkeypatch.setenv("PADLOCK_PROJECTS", str(tmp_path))


@pytest.fixture(scope="module")
def candidates():
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(1500))
    p = load_all_presets()["t4rnl2_sop_default"]
    return run_pipeline(
        ["G"], build_active(p), Protocol.T4RNL2, isoform_sequences={"G": {"T": seq}}
    ).candidates


def test_probe_round_trips_through_disk(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    back = [p["probe"] for p in store.load_probes(slug)]
    for a, b in zip(sorted(candidates, key=lambda c: c.junction_pos), back):
        assert (a.arm3, a.arm5, a.rn_bases, a.idt_notation, a.score.total) == (
            b.arm3,
            b.arm5,
            b.rn_bases,
            b.idt_notation,
            b.score.total,
        )


def test_rerun_keeps_locked_and_replaces_the_rest(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    probes = store.merge_design(slug, candidates, {"expression"})
    locked = probes[0]["id"]
    store.set_state(slug, [locked], "locked")
    merged = store.merge_design(slug, candidates[1:2], {"expression"})
    ids = {p["id"]: p["state"] for p in merged}
    assert ids[locked] == "locked"
    assert len(merged) <= 2


def test_status_and_listing(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    assert store.list_projects()[0]["status"] == "Draft"
    store.merge_design(slug, candidates, {"expression"})
    assert store.list_projects()[0]["status"] == "Designed"  # placeholder N barcodes
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    assert store.list_projects()[0]["status"] == "Barcoded"


def test_rename_duplicate_delete_and_history():
    slug = store.new_project("Cortex", {"mutation": "KOD"})
    store.rename(slug, "Cortex v2")
    copy = store.duplicate(slug)
    assert {p["name"] for p in store.list_projects()} == {"Cortex v2", "Cortex v2 (copy)"}
    store.delete(copy)
    assert [p["slug"] for p in store.list_projects()] == [slug]
    assert [h["action"] for h in store.history(slug)] == ["created", "renamed"]


def test_project_needs_a_panel():
    with pytest.raises(ValueError):
        store.new_project("Empty", {})


def test_mutation_panel_refuses_t4rnl2():
    with pytest.raises(ValueError, match="needs KOD"):
        store.new_project("LOH", {"mutation": "T4RNL2"})
    store.new_project("Expr", {"expression": "KOD"})  # KOD is fine for expression too


def test_archive_shows_in_status():
    slug = store.new_project("Old", {"expression": "T4RNL2"})
    store.set_archived(slug, True)
    assert store.list_projects()[0]["status"] == "Archived"
    store.set_archived(slug, False)
    assert store.list_projects()[0]["status"] == "Draft"


def test_order_refuses_unset_barcodes_then_freezes_the_revision(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    assert "No barcode" in store.export_project(slug, "plate")[0]  # N barcodes are refused
    lines, errors = store.export_with_errors(slug, "plate")
    assert errors == lines  # a refusal is reported as a failure, not just a line
    assert store.load_meta(slug)["ordered_revision"] is None
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    lines, errors = store.export_with_errors(slug, "plate")
    assert lines[0].startswith("Plate order:") and errors == []
    meta = store.load_meta(slug)
    assert meta["ordered_revision"] == meta["revision"]


def test_probe_qc_has_no_false_blockers(candidates):
    """Probes of one gene share a barcode; WT/MUT share arms — neither is a blocker."""
    from ui_web.page_qc import run_qc

    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    # designed without BLAST: the k-mer filter can't fail 15-nt arms, so T4RNL2 can't be ordered
    assert [f[2][:14] for f in run_qc(slug) if f[0] == "BLOCKER"] == ["BLAST not run:"]
    for p in probes:
        p["probe"].qc_report.blast_pass = True
    store.save_probes(slug, probes)
    assert not [f for f in run_qc(slug) if f[0] == "BLOCKER"]


def test_probe_qc_blocks_unbarcoded_probes(candidates):
    from ui_web.page_qc import run_qc

    slug = store.new_project("Bare", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "NNNNNNNN"
    store.save_probes(slug, probes)
    hits = [f for f in run_qc(slug) if "No barcode assigned" in f[2]]
    assert [(h[0], h[1]) for h in hits] == [
        ("BLOCKER", f"Expression panel: {len(probes)} probe(s)")
    ]


def test_probe_qc_uses_the_panels_own_arm_range():
    """REGRESSION: QC read the preset's 15-15 nt arms, so a panel designed with Arm max 20
    got a length warning on every longer arm."""
    from ui_web.page_qc import run_qc

    overrides = {"arm_length_max": 20}
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(1500))
    active = build_active(load_all_presets()["t4rnl2_sop_default"], overrides)
    cands = run_pipeline(
        ["G"], active, Protocol.T4RNL2, isoform_sequences={"G": {"T": seq}}
    ).candidates
    assert any(len(c.arm3) > 15 or len(c.arm5) > 15 for c in cands)
    slug = store.new_project("Wide", {"expression": "T4RNL2"})
    meta = store.load_meta(slug)
    meta["overrides"] = {"expression": overrides}
    store.save_meta(slug, meta)
    store.merge_design(slug, cands, {"expression"})
    assert not [f for f in run_qc(slug) if "length" in f[2] and "outside" in f[2]]


def test_pool_that_does_not_fit_still_writes_the_order_form(candidates):
    slug = store.new_project("Big", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    meta = store.load_meta(slug)
    meta["order_settings"] = {"per_probe_um": 1000.0}  # 1000 µL per probe: never fits a 100 µL pool
    store.save_meta(slug, meta)
    lines = store.export_project(slug, "plate")
    rev = store.load_meta(slug)["revision"]
    assert "no pooling sheet" in lines[1]
    assert {p.name for p in store.exports(slug)} == {
        f"r{rev}_expression_plate_order.csv",
        f"r{rev}_expression_plate_order_header.txt",
    }
    assert store.load_meta(slug)["ordered_revision"] == rev


def test_plate_export_and_diff_since_order(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    n = sum(p["probe"].passes_qc for p in probes)
    lines = store.export_project(slug, "plate")
    assert "plate(s)" in lines[0] and "enter your IDT prices" in lines[0]
    rev = store.load_meta(slug)["revision"]
    assert {p.name for p in store.exports(slug)} == {
        f"r{rev}_expression_plate_order.csv",
        f"r{rev}_expression_plate_order_header.txt",
        f"r{rev}_expression_pooling.csv",
    }
    import csv

    with open(
        store.root() / slug / "exports" / f"r{rev}_expression_plate_order.csv", encoding="utf-8-sig"
    ) as f:
        table = list(csv.reader(f))
    assert table[0][:4] == ["Plate Name(s)", "Well Position", "Sequence Name", "Sequence"]
    assert len(table) == 1 + 288 and table[-1][2:4] == ["EMPTY", "EMPTY"]
    assert (
        table[1][:2] == [f"{slug}_expression plate 1", "A1"]
        and table[1][4] == "200 picomole Ultramer DNA Plate Oligo"
    )
    assert store.order_diff(slug) == {"added": [], "removed": [], "changed": {}}

    probes = store.load_probes(slug)
    first = next(p for p in probes if p["probe"].passes_qc)
    first["probe"].lbar_seq = "TTTT" * 5
    removed = next(p for p in probes if p["probe"].passes_qc and p is not first)
    removed["state"] = "removed"
    store.save_probes(slug, probes)
    diff = store.order_diff(slug)
    assert diff["changed"] == {first["id"]: ["lbar_seq"]} and diff["removed"] == [removed["id"]]
    assert n >= 2


def test_all_panels_go_on_one_plate_order(candidates):
    """IDT's 288-oligo minimum is per order, so two panels padded apart pay for it twice."""
    slug = store.new_project("Two", {"expression": "T4RNL2", "mutation": "KOD"})
    store.merge_design(
        slug,
        [("expression", c) for c in candidates[:3]] + [("mutation", c) for c in candidates[3:5]],
        {"expression", "mutation"},
    )
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    n = {
        k: sum(p["panel"] == k and p["probe"].passes_qc for p in probes)
        for k in ("expression", "mutation")
    }
    lines = store.export_project(slug, "plate")
    rev = store.load_meta(slug)["revision"]
    order = f"r{rev}_expression-mutation_plate_order"
    assert {p.name for p in store.exports(slug)} == {
        f"{order}.csv",
        f"{order}_header.txt",
        f"r{rev}_expression_pooling.csv",
        f"r{rev}_mutation_pooling.csv",
    }
    import csv

    with open(store.root() / slug / "exports" / f"{order}.csv", encoding="utf-8-sig") as f:
        table = list(csv.reader(f))[1:]
    named = [r[2] for r in table if r[2] != "EMPTY"]
    assert len(table) == 288 and len(named) == len(set(named)) == sum(n.values())
    assert table[0][0] == f"{slug}_expression-mutation plate 1"
    # each panel's pool is its own slice of the shared order, not the first rows again
    with open(
        store.root() / slug / "exports" / f"r{rev}_mutation_pooling.csv", encoding="utf-8"
    ) as f:
        pooled = [r[2] for r in csv.reader(f)][1:-1]  # drop the header and the water row
    assert n["mutation"] and pooled == named[n["expression"] :]
    assert lines[0].startswith(f"Plate order: {sum(n.values())} probes")
    assert [line.split(":")[0] for line in lines[1:]] == ["Expression panel", "Mutation panel"]
    assert store.order_diff(slug) == {"added": [], "removed": [], "changed": {}}


def test_plate_cost_uses_entered_prices(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    store.save_probes(slug, probes)
    meta = store.load_meta(slug)
    meta["order_settings"] = {"per_dna_base": 1.0, "currency": "SEK"}
    store.save_meta(slug, meta)
    assert "SEK at your prices" in store.export_project(slug, "plate")[0]


def test_diff_ignores_probes_left_out_of_a_passing_only_order(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
    probes[0]["probe"].qc_errors.append("forced fail")  # never ordered
    store.save_probes(slug, probes)
    store.export_project(slug, "plate")
    store.set_state(
        slug, [probes[1]["id"]], "locked"
    )  # raises the revision, changes nothing ordered
    assert store.order_diff(slug) == {"added": [], "removed": [], "changed": {}}


def test_junction_pos_indexes_the_stored_transcript(tmp_path):
    """Isoforms with different 5' ends put the shared region away from 0 in the first one."""
    from core.sequence import reverse_complement

    rng = random.Random(11)
    core_seq = "".join(rng.choice("ACGT") for _ in range(900))
    t1 = "".join(rng.choice("ACGT") for _ in range(120)) + core_seq
    t2 = "".join(rng.choice("ACGT") for _ in range(15)) + core_seq
    p = load_all_presets()["t4rnl2_sop_default"]
    cands = run_pipeline(
        ["G"], build_active(p), Protocol.T4RNL2, isoform_sequences={"G": {"T1": t1, "T2": t2}}
    ).candidates
    assert cands and all(c.target.target_start >= 100 for c in cands)
    slug = store.new_project("Iso", {"expression": "T4RNL2"})
    store.merge_design(slug, cands, {"expression"})
    for entry in store.load_probes(slug):
        c = entry["probe"]
        seq, j = c.target.mrna_sequence, c.junction_pos
        assert seq == {"T1": t1, "T2": t2}[c.target.transcript_id]
        assert reverse_complement(c.arm3) == seq[j - len(c.arm3) : j]
        assert reverse_complement(c.arm5) == seq[j + 1 : j + 1 + len(c.arm5)]
