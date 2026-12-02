"""Runner.status(): the one-line progress text, built from the log lines without a real run."""

import time

from ui_web.worker import Runner


def _runner(lines: list[str], genes=None) -> Runner:
    r = Runner()
    r.lines = lines
    r.started = time.monotonic() - 134
    r.genes = genes
    return r


def test_status_shows_panel_current_step_and_elapsed():
    r = _runner(
        [
            "── Expression panel · KOD ──",
            "│  Step 1/7: Fetching transcript sequences",
            "  ✓ Step 5 done (0.1s)",
            "│  Step 6/7: BLAST specificity QC",
        ]
    )
    assert r.status() == "Expression panel · Step 6/7: BLAST specificity QC · 2:14"


def test_status_ignores_step_end_lines():
    r = _runner(["── Expression panel · KOD ──", "│  Step 5/7: Scoring", "  ✓ Step 5 done (0.1s)"])
    assert "Step 5/7: Scoring" in r.status()


def test_status_ignores_a_step_from_the_previous_panel():
    r = _runner(["── Expression panel · KOD ──", "│  Step 7/7: Done", "── Mutation panel · KOD ──"])
    assert r.status() == "Mutation panel · 2:14"


def test_status_shows_gene_count_while_fetching():
    r = _runner(
        ["── Expression panel · KOD ──", "│  Step 1/7: Fetching transcript sequences"],
        genes=(12, 40),
    )
    assert "gene 12 of 40" in r.status()


def test_status_hides_gene_count_after_fetching():
    r = _runner(["── Expression panel · KOD ──", "│  Step 2/7: Consensus regions"], genes=(40, 40))
    assert "gene" not in r.status()


def test_status_while_cancelling():
    r = _runner(["── Expression panel · KOD ──"])
    r._cancel.set()
    assert r.status().startswith("Cancelling · ")


def test_status_before_any_output():
    assert _runner([]).status().startswith("Starting")
