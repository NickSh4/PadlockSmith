"""Background design run for one project. Pages poll `runner.lines` with ui.timer."""

from __future__ import annotations

import re
import threading
import time

from core.genotyping import run_genotyping
from core.pipeline import run_pipeline, run_variant_pipeline
from core.restraints import build_active, load_all_presets
from core.variants import parse_hgvs_batch
from data import project_store as store
from data.models import SPECIES_REGISTRY, Protocol
from qc.blast import source_mismatch

_PANEL_RE = re.compile(r"── (\w+) panel")
_STEP_RE = re.compile(r"Step (\d+)/(\d+): (.+)")


def preset_id(protocol: Protocol | str) -> str:
    return f"{Protocol(protocol).value.lower()}_sop_default"


def design_project(slug: str, log, cancel: threading.Event, on_gene=None) -> None:
    """Run every panel of the project and merge the probes (locked probes survive)."""
    meta = store.load_meta(slug)
    presets = load_all_presets()
    common = dict(
        species=meta["species"],
        transcript_source=meta["source"],
        local_fasta_path=meta["fasta_path"],
        lbar_map=meta["barcodes"],
        genome_build=getattr(SPECIES_REGISTRY.get(meta["species"]), "genome_build", "GRCh38"),
        on_progress=log,
        on_gene_progress=on_gene,
        cancel_event=cancel,
    )
    blast = meta.get("blast") or {}
    blast_on = bool(blast.get("enabled") and blast.get("db"))
    if blast_on and (warn := source_mismatch(blast["db"], meta["source"])):
        log(f"WARNING: {warn}")
    new, ran, not_found, failed, notes = [], set(), set(), {}, {}
    for panel, proto_value in meta["panels"].items():
        proto = Protocol(proto_value)
        overrides = meta["overrides"].get(panel, {})
        if blast_on:
            overrides = {**overrides, "blast_databases": [blast["db"]]}
        active = build_active(presets[preset_id(proto)], overrides)
        banner = f"── {panel.capitalize()} panel · {proto.value} ──"
        if panel == "genotyping" and meta.get("genotyping_genes"):
            log(banner)
            if blast_on:
                log("BLAST skipped for genotyping: the arms target the other species by design")
            cands, notes, nf, fl = run_genotyping(
                meta["genotyping_genes"],
                active,
                meta["species"],
                meta["species_b"],
                meta["source"],
                meta["fasta_path"],
                meta.get("fasta_path_b", ""),
                lbar_map=meta["barcodes"],
                sites_per_gene=meta.get("sites_per_gene", 3),
                on_progress=log,
                cancel_event=cancel,
            )
            ran.add(panel)
            new += [("genotyping", c) for c in cands]
            not_found |= set(nf)
            failed.update(fl)
            continue
        if panel == "expression" and meta["genes"]:
            log(banner)
            result = run_pipeline(meta["genes"], active, proto, run_blast=blast_on, **common)
        elif panel == "mutation" and meta["variants"]:
            log(banner)
            variants, _ = parse_hgvs_batch("\n".join(meta["variants"]))
            for v in variants:
                v.generate_wt = meta["generate_wt"]
            result = run_variant_pipeline(variants, active, proto, run_blast=blast_on, **common)
        else:
            continue
        ran.add(panel)
        new += result.candidates
        not_found |= set(result.genes_not_found)
        failed.update(result.genes_failed)
    if cancel.is_set():
        log("Cancelled; nothing was saved.")
        return
    meta = store.load_meta(slug)
    meta["genes_not_found"], meta["genes_failed"] = sorted(not_found), failed
    meta["gene_notes"] = notes
    store.save_meta(slug, meta)
    if ran:
        store.merge_design(slug, new, ran)
        store.log(slug, "designed", f"{len(new)} probes · {', '.join(sorted(ran))}")
    log(f"Done · {len(new)} probes designed")


class Runner:
    """One design run at a time (single-user desktop tool)."""

    def __init__(self):
        self.lines: list[str] = []
        self.slug: str | None = None
        self.error: str | None = None
        self.started = 0.0
        self.genes: tuple[int, int] | None = None
        self._thread: threading.Thread | None = None
        self._cancel = threading.Event()

    @property
    def running(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def start(self, slug: str) -> bool:
        if self.running:
            return False
        self.lines, self.slug, self.error = [], slug, None
        self._cancel = threading.Event()
        self.started, self.genes = time.monotonic(), None

        def target():
            try:
                design_project(
                    slug,
                    self.lines.append,
                    self._cancel,
                    lambda i, n: setattr(self, "genes", (i + 1, n)),
                )
            except Exception as e:  # noqa: BLE001 — shown to the user, run state stays consistent
                self.error = str(e)
                self.lines.append(f"FAILED: {e}")

        self._thread = threading.Thread(target=target, daemon=True)
        self._thread.start()
        return True

    def cancel(self) -> None:
        self._cancel.set()

    def status(self) -> str:
        """One line for the progress bar: panel, step, gene count, elapsed time."""
        panel = step = None
        for line in reversed(self.lines):
            if step is None and (m := _STEP_RE.search(line)):
                step = m
            if m := _PANEL_RE.search(line):  # a step above this belongs to the previous panel
                panel = f"{m[1].capitalize()} panel"
                break
        parts = [panel] if panel else []
        if step:
            parts.append(f"Step {step[1]}/{step[2]}: {step[3]}")
            if step[3].startswith("Fetching") and self.genes:
                parts.append(f"gene {self.genes[0]} of {self.genes[1]}")
        if not parts:
            parts.append("Starting")
        s = int(time.monotonic() - self.started)
        parts.append(f"{s // 60}:{s % 60:02d}")
        return ("Cancelling · " if self._cancel.is_set() else "") + " · ".join(parts)


runner = Runner()
