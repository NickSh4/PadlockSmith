"""Render smoke test: every page builds without a browser (catches NiceGUI API misuse)."""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from nicegui import events, ui
from nicegui.testing.user_simulation import user_simulation

from core.pipeline import run_pipeline
from core.restraints import build_active, load_all_presets
from data import project_store as store
from data.models import Protocol

pytestmark = pytest.mark.anyio


@pytest.fixture
def anyio_backend():
    return "asyncio"


@pytest.fixture(autouse=True)
def tmp_root(tmp_path, monkeypatch):
    monkeypatch.setenv("PADLOCK_PROJECTS", str(tmp_path))


async def test_every_page_renders():
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(1500))
    cands = run_pipeline(
        ["G"],
        build_active(load_all_presets()["t4rnl2_sop_default"]),
        Protocol.T4RNL2,
        isoform_sequences={"G": {"T": seq}},
    ).candidates
    slug = store.new_project("Cortex", {"expression": "T4RNL2"})
    store.merge_design(slug, cands, {"expression"})  # barcodes unset: Check is blocked
    main = Path(__file__).parent / "_gui_main.py"
    async with user_simulation(main_file=main) as user:
        for tab in ["probes", "genes", "barcodes", "files", "history", "settings"]:
            await user.open(f"/project/{slug}?tab={tab}")
            await user.should_see("4 Check")
            await user.should_see("Cortex")
        await user.open(f"/project/{slug}?tab=files")
        await user.should_see("Check before export")
        for path in ["/", "/new", "/barcodes", "/presets", "/anchors"]:
            await user.open(path)


async def test_barcode_cell_commit_revalidates_and_blocks_save():
    slug = store.new_project("Bars", {"expression": "T4RNL2"})
    m = store.load_meta(slug)
    m["genes"] = ["ACTB", "GAPDH"]
    m["barcodes"] = {"ACTB": "ACGTACGTACGTACGTACGT", "GAPDH": "TTGCAACGTTGCAACGTTGC"}
    store.save_meta(slug, m)
    main = Path(__file__).parent / "_gui_main.py"
    async with user_simulation(main_file=main) as user:
        await user.open(f"/project/{slug}?tab=barcodes")
        # every tab is rendered, so pick the barcode table (the one with a commit handler)
        table = next(
            t
            for t in user.find(kind=ui.table).elements
            if any(h.type == "commit" for h in t._event_listeners.values())
        )
        save = user.find("Save barcodes").elements.pop()
        assert save.enabled
        # Slot events are not reachable by a simulated user, so fire the same event the
        # cell's blur handler emits.
        for h in table._event_listeners.values():
            if h.type == "commit":
                events.handle_event(
                    h.handler,
                    events.GenericEventArguments(
                        sender=table,
                        client=table.client,
                        args={"name": "ACTB", "seq": " ttgcaacgttgcaacgttgc "},
                    ),
                )
        rows = {r["name"]: r for r in table.rows}
        assert rows["ACTB"]["msg"] == "Duplicate of GAPDH"
        assert not save.enabled


def test_order_step_stays_done_when_only_the_revision_moved():
    from ui_web.page_project import _steps

    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(1500))
    cands = run_pipeline(
        ["G"],
        build_active(load_all_presets()["t4rnl2_sop_default"]),
        Protocol.T4RNL2,
        isoform_sequences={"G": {"T": seq}},
    ).candidates
    slug = store.new_project("Ord", {"expression": "T4RNL2"})
    store.merge_design(slug, cands, {"expression"})
    probes = store.load_probes(slug)
    for p in probes:
        p["probe"].lbar_seq = "ACGT" * 5
        p["probe"].qc_report.blast_pass = True  # as after a BLAST run, so Check is clear
    store.save_probes(slug, probes)
    store.export_project(slug, "plate")
    ordered = store.load_meta(slug)["ordered_revision"]
    store.set_state(slug, [probes[0]["id"]], "locked")  # bumps the revision, orders nothing new
    assert store.load_meta(slug)["revision"] != ordered

    def order_step():
        return next(s for s in _steps(slug) if "Order" in s["label"])

    assert order_step()["state"] == "done" and f"rev {ordered}" in order_step()["text"]
    probes = store.load_probes(slug)
    probes[1]["probe"].lbar_seq = "TTGC" * 5  # an ordered field now differs
    store.save_probes(slug, probes)
    assert order_step()["text"] == "Changed since order"
