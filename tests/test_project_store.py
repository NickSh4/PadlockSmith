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
    return run_pipeline(["G"], build_active(p), Protocol.T4RNL2,
                        isoform_sequences={"G": {"T": seq}}).candidates


def test_probe_round_trips_through_disk(candidates):
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, candidates, {"expression"})
    back = [p["probe"] for p in store.load_probes(slug)]
    for a, b in zip(sorted(candidates, key=lambda c: c.junction_pos), back):
        assert (a.arm3, a.arm5, a.rn_bases, a.idt_notation, a.score.total) == \
               (b.arm3, b.arm5, b.rn_bases, b.idt_notation, b.score.total)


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
