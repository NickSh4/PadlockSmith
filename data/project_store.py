"""Projects on disk: one folder per panel, plain files, no database.

    <PADLOCK_PROJECTS or ~/PadlockProjects>/
      <slug>/
        project.json    settings, panels, inputs, barcodes, status, revision
        probes.json     every probe with a stable id and a state (designed / locked / removed)
        history.jsonl   append-only event log
        exports/        r<revision>_<panel>_<kind>.<ext>

A folder can be copied, emailed or put in git as-is.
"""

from __future__ import annotations

import csv
import datetime
import json
import os
import re
import shutil
from dataclasses import asdict
from pathlib import Path

from data.models import (
    ProbeCandidate,
    ProbeScore,
    ProbeTarget,
    Protocol,
    ProvenanceMetadata,
    QCReport,
)

STATES = ("designed", "locked", "removed")


def root() -> Path:
    r = Path(os.environ.get("PADLOCK_PROJECTS", Path.home() / "PadlockProjects"))
    r.mkdir(parents=True, exist_ok=True)
    return r


def _now() -> str:
    return datetime.datetime.now().isoformat(timespec="seconds")


def _slug(name: str) -> str:
    base = re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-") or "panel"
    slug, i = base, 2
    while (root() / slug).exists():
        slug, i = f"{base}-{i}", i + 1
    return slug


# ── Probes ───────────────────────────────────────────────────


def probe_id(c: ProbeCandidate) -> str:
    """Stable across re-runs: barcodes, edits and exports point at this, never at a row number."""
    allele = "" if c.target.variant_pos is None else ("_MUT" if c.target.variant_alt else "_WT")
    return f"{c.target.gene_symbol}_{c.target.transcript_id}_{c.junction_pos}_{c.protocol.value}{allele}"


def panel_of(c: ProbeCandidate) -> str:
    """Mutation probes are the ones locked on a variant position."""
    return "mutation" if c.target.variant_pos is not None else "expression"


def candidate_to_dict(c: ProbeCandidate) -> dict:
    d = asdict(c)
    d["protocol"] = c.protocol.value
    # The whole transcript is stored with target_start/target_end: junction_pos is an index
    # into it (and part of the probe id), so trimming the sequence to the window would leave
    # junction_pos pointing past the arms by the window's start.
    return d


def candidate_from_dict(d: dict) -> ProbeCandidate:
    d = dict(d)
    d["target"] = ProbeTarget(**d["target"])
    d["protocol"] = Protocol(d["protocol"])
    d["score"] = ProbeScore.from_dict(d.get("score") or {})
    d["qc_report"] = QCReport.from_dict(d.get("qc_report") or {})
    if d.get("provenance"):
        d["provenance"] = ProvenanceMetadata.from_dict(d["provenance"])
    known = {f for f in ProbeCandidate.__dataclass_fields__}
    return ProbeCandidate(**{k: v for k, v in d.items() if k in known})


# ── Projects ─────────────────────────────────────────────────


def new_project(
    name: str,
    panels: dict[str, str],
    species: str = "Homo sapiens",
    source: str = "NCBI",
    fasta_path: str = "",
    species_b: str = "",
    fasta_path_b: str = "",
) -> str:
    """Create a project folder; panels = {"expression"|"mutation"|"genotyping": protocol value}.

    A genotyping panel compares `species` (A) with `species_b` (B). Returns the slug.
    """
    if not panels:
        raise ValueError("A project needs at least one panel")
    if "genotyping" in panels:
        if not species_b or species_b == species:
            raise ValueError("A genotyping panel needs two different species")
        if panels["genotyping"] != "KOD":
            raise ValueError("Genotyping needs KOD: only its rN discriminates at the ligation site")
    if panels.get("mutation", "KOD") != "KOD":
        raise ValueError(
            "A mutation panel needs KOD: only its rN discriminates at the ligation site"
        )
    slug = _slug(name)
    (root() / slug / "exports").mkdir(parents=True)
    meta = {
        "name": name,
        "created": _now(),
        "updated": _now(),
        "panels": panels,
        "species": species,
        "source": source,
        "fasta_path": fasta_path,
        "genes": [],
        "variants": [],
        "generate_wt": True,
        "species_b": species_b,
        "fasta_path_b": fasta_path_b,
        "genotyping_genes": [],
        "sites_per_gene": 3,
        "gene_notes": {},
        "barcodes": {},
        "overrides": {},
        "genes_not_found": [],
        "genes_failed": {},
        "revision": 0,
        "ordered_revision": None,
    }
    _write_json(root() / slug / "project.json", meta)
    _write_json(root() / slug / "probes.json", [])
    log(slug, "created", f"panels: {panels}")
    return slug


def list_projects() -> list[dict]:
    """Summaries for the Projects page; reads only project.json and probes.json counts."""
    rows = []
    for d in sorted(root().iterdir()):
        if (d / "project.json").is_file():
            meta = load_meta(d.name)
            probes = load_probes(d.name)
            rows.append(
                {
                    "slug": d.name,
                    **meta,
                    "status": status(meta, probes),
                    "n_probes": sum(p["state"] != "removed" for p in probes),
                }
            )
    return sorted(rows, key=lambda r: r["updated"], reverse=True)


def load_meta(slug: str) -> dict:
    meta: dict = json.loads((root() / slug / "project.json").read_text(encoding="utf-8"))
    return meta


def save_meta(slug: str, meta: dict) -> None:
    meta["updated"] = _now()
    _write_json(root() / slug / "project.json", meta)


def load_probes(slug: str) -> list[dict]:
    """[{"id", "state", "panel", "probe": ProbeCandidate}, …]"""
    raw = json.loads((root() / slug / "probes.json").read_text(encoding="utf-8"))
    return [{**p, "probe": candidate_from_dict(p["probe"])} for p in raw]


def save_probes(slug: str, probes: list[dict]) -> None:
    _write_json(
        root() / slug / "probes.json",
        [{**p, "probe": candidate_to_dict(p["probe"])} for p in probes],
    )
    meta = load_meta(slug)
    meta["revision"] += 1
    save_meta(slug, meta)


def merge_design(slug: str, new: list, panels: set[str]) -> list[dict]:
    """Replace the designed probes of the re-run panels; locked probes always survive.

    `new` holds candidates, or (panel, candidate) pairs where the panel can't be inferred
    (genotyping probes are variant-locked like mutation probes).
    """
    old = load_probes(slug)
    keep = [p for p in old if p["panel"] not in panels or p["state"] == "locked"]
    locked_ids = {p["id"] for p in keep}
    tagged = [item if isinstance(item, tuple) else (panel_of(item), item) for item in new]
    merged = keep + [
        {"id": probe_id(c), "state": "designed", "panel": panel, "probe": c}
        for panel, c in tagged
        if probe_id(c) not in locked_ids
    ]
    merged.sort(key=lambda p: (p["panel"], p["probe"].target.gene_symbol, p["probe"].junction_pos))
    save_probes(slug, merged)
    return merged


def set_state(slug: str, ids: list[str], new_state: str) -> None:
    if new_state not in STATES:
        raise ValueError(new_state)
    probes = load_probes(slug)
    for p in probes:
        if p["id"] in ids:
            p["state"] = new_state
    save_probes(slug, probes)
    log(slug, new_state, ", ".join(ids))


def status(meta: dict, probes: list[dict]) -> str:
    """Lifecycle: Draft → Designed → Barcoded; Needs retry when genes failed to download."""
    if meta.get("archived"):
        return "Archived"
    if meta.get("genes_failed"):
        return "Needs retry"
    live = [p for p in probes if p["state"] != "removed"]
    if not live:
        return "Draft"
    if all("N" not in p["probe"].lbar_seq.upper() for p in live):
        return "Barcoded"
    return "Designed"


def apply_barcodes(slug: str) -> int:
    """Write the project's barcodes into its probes and re-assemble them. Returns probes updated.

    Key: gene symbol for expression probes, probe name (lbar_id) for mutation probes.
    """
    from core.protocols import get_strategy

    meta, probes = load_meta(slug), load_probes(slug)
    n = 0
    for p in probes:
        c = p["probe"]
        seq = meta["barcodes"].get(c.lbar_id or c.target.gene_symbol)
        if seq and seq != c.lbar_seq:
            strategy = get_strategy(c.protocol)
            c.lbar_seq = seq
            c.full_sequence = strategy.assemble_probe(c)
            c.idt_notation = strategy.assemble_idt(c)
            # A real barcode need not be the length of the NNNN placeholder it replaces,
            # so the recorded length goes stale here. csv_export, tools/padlock_qc.py and
            # page_qc all read total_length, and QC compares it against
            # total_probe_length_min/max — measured 81 recorded against a real 89.
            c.total_length = len(c.full_sequence) + (1 if c.rn_bases else 0)
            n += 1
    if n:
        save_probes(slug, probes)
        log(slug, "barcodes", f"{n} probes updated")
    return n


def rename(slug: str, name: str) -> None:
    meta = load_meta(slug)
    old, meta["name"] = meta["name"], name
    save_meta(slug, meta)
    log(slug, "renamed", f"{old} → {name}")


def duplicate(slug: str) -> str:
    meta = load_meta(slug)
    new = _slug(meta["name"] + " copy")
    shutil.copytree(root() / slug, root() / new)
    meta["name"] += " (copy)"
    meta["ordered_revision"] = meta["ordered_snapshot"] = None
    save_meta(new, meta)
    log(new, "duplicated", f"from {slug}")
    return new


def set_archived(slug: str, archived: bool) -> None:
    meta = load_meta(slug)
    meta["archived"] = archived
    save_meta(slug, meta)
    log(slug, "archived" if archived else "unarchived")


def delete(slug: str) -> None:
    shutil.rmtree(root() / slug)


# ── History and exports ──────────────────────────────────────


def log(slug: str, action: str, detail: str = "") -> None:
    with open(root() / slug / "history.jsonl", "a", encoding="utf-8") as f:
        f.write(json.dumps({"time": _now(), "action": action, "detail": detail}) + "\n")


def history(slug: str) -> list[dict]:
    path = root() / slug / "history.jsonl"
    if not path.exists():
        return []
    return [
        json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()
    ]


def export_path(slug: str, panel: str, kind: str, ext: str) -> Path:
    rev = load_meta(slug)["revision"]
    return root() / slug / "exports" / f"r{rev}_{panel}_{kind}{ext}"


EXPORT_FORMATS = {
    "csv": ("CSV", ".csv"),
    "tsv": ("TSV", ".tsv"),
    "idt": ("IDT order", ".csv"),
    "plate": ("IDT plates + pooling", ".csv"),
    "fasta": ("FASTA", ".fa"),
}

# Prices default to 0 ("not entered"): the estimate is never based on invented prices.
ORDER_DEFAULTS = {
    "plate_size": 96,
    "scale": "200 picomole Ultramer DNA Plate Oligo",
    "purification": "Standard Desalting",
    "stock_um": 200.0,  # the resuspension the lab asks IDT for
    "per_probe_um": 1.0,
    "pool_ul": 100.0,
    "currency": "SEK",
    "per_dna_base": 0.0,
    "per_rna_base": 0.0,
    "per_phos": 0.0,
}
ORDERED_FIELDS = ("arm3", "arm5", "rn_bases", "lbar_seq", "idt_notation")


def order_settings(meta: dict) -> dict:
    return {**ORDER_DEFAULTS, **(meta.get("order_settings") or {})}


def _export_plates(slug: str, groups: dict[str, list], settings: dict) -> list[str]:
    """One IDT order for all panels (one padding to the picomole minimum), one pool per panel."""
    from export import plates

    probes = [c for group in groups.values() for c in group]
    size, scale, label = int(settings["plate_size"]), settings["scale"], "-".join(groups)
    rows = plates.layout(probes, size)
    form = plates.order_form(rows, probes, f"{slug}_{label}", scale, settings["purification"], size)
    path = export_path(slug, label, "plate_order", ".csv")
    with open(path, "w", newline="", encoding="utf-8-sig") as f:  # BOM so Excel reads µ correctly
        csv.writer(f).writerows([plates.columns(scale)] + form)
    log(slug, "exported", path.name)
    line = (
        f"Plate order: {len(probes)} probes → "
        f"{len({r[0] for r in form})} × {size}-well plate(s) in {path.name}"
    )
    if scale in plates.PICOMOLE:
        head = export_path(slug, label, "plate_order_header", ".txt")
        head.write_text(
            plates.form_header(probes, scale, size, settings["stock_um"]), encoding="utf-8"
        )
        log(slug, "exported", head.name)
        if len(form) > len(probes):
            line += f", padded with {len(form) - len(probes)} EMPTY wells to IDT's minimum"
        line += f"; the form's header fields are in {head.name}"
    if settings["per_dna_base"] or settings["per_rna_base"] or settings["per_phos"]:
        total = plates.cost(
            probes, settings["per_dna_base"], settings["per_rna_base"], settings["per_phos"]
        )
        line += f"; estimated {total:,.2f} {settings['currency']} at your prices"
    else:
        line += "; enter your IDT prices for a cost estimate"
    lines, start = [line], 0
    for panel, group in groups.items():
        panel_rows, start = rows[start : start + len(group)], start + len(group)
        try:  # a pool that doesn't fit must not block the order itself
            pool = plates.pooling(
                panel_rows, settings["stock_um"], settings["per_probe_um"], settings["pool_ul"]
            )
        except ValueError as e:
            lines.append(f"{panel.capitalize()} panel: no pooling sheet ({e})")
            continue
        path = export_path(slug, panel, "pooling", ".csv")
        plates.write(
            path,
            pool,
            [
                ("plate", "Plate"),
                ("well", "Well"),
                ("name", "Name"),
                ("volume_ul", f"Volume (µL) for {settings['pool_ul']:g} µL pool"),
            ],
        )
        log(slug, "exported", path.name)
        lines.append(
            f"{panel.capitalize()} panel: {len(group)} probes, {pool[0]['volume_ul']:g} µL "
            f"of each {settings['stock_um']:g} µM stock per pool"
        )
    return lines


def order_diff(slug: str) -> dict:
    """What changed since the frozen order: {"added", "removed", "changed": {id: [fields]}}."""
    meta = load_meta(slug)
    snap = meta.get("ordered_snapshot")
    path = root() / slug / snap if snap else None
    if not path or not path.exists():
        return {}
    snap = json.loads(path.read_text(encoding="utf-8"))
    then = {p["id"]: p for p in snap["probes"]}
    now = {
        p["id"]: p["probe"]
        for p in load_probes(slug)
        if p["state"] != "removed"
        and p["panel"] in snap["panels"]
        and (p["probe"].passes_qc or not snap.get("passing_only", True))
    }  # same filter as the order
    changed = {}
    for i in then.keys() & now.keys():
        fields = [f for f in ORDERED_FIELDS if then[i].get(f) != getattr(now[i], f)]
        if fields:
            changed[i] = fields
    return {
        "added": sorted(now.keys() - then.keys()),
        "removed": sorted(then.keys() - now.keys()),
        "changed": dict(sorted(changed.items())),
    }


def export_project(slug: str, fmt: str, passing_only: bool = True) -> list[str]:
    """The status lines of export_with_errors."""
    return export_with_errors(slug, fmt, passing_only)[0]


def export_with_errors(
    slug: str, fmt: str, passing_only: bool = True
) -> tuple[list[str], list[str]]:
    """Write one file per panel into exports/ (plates: one order for all panels); return
    (status lines, the lines among them that are failures).

    An IDT or plate export freezes the revision and snapshots the ordered probes, which drive
    the "changed since the order" banner and its diff.
    """
    from export.csv_export import export_csv, export_fasta, export_tsv
    from export.idt_export import export_idt_order

    live = [p for p in load_probes(slug) if p["state"] != "removed"]
    groups = {}  # panel -> the live entries to export
    for panel in sorted({p["panel"] for p in live}):
        entries = [
            p for p in live if p["panel"] == panel and (p["probe"].passes_qc or not passing_only)
        ]
        if entries:
            groups[panel] = entries
    lines, errors, ordered = [], [], {}  # panel -> the live entries that went into the order
    if fmt == "plate" and groups:
        try:  # IDT's minimum is per order, so all panels go on one order
            lines = _export_plates(
                slug,
                {k: [p["probe"] for p in v] for k, v in groups.items()},
                order_settings(load_meta(slug)),
            )
            ordered = groups
        except ValueError as e:
            lines = [f"Plate order: {e}"]
            errors = list(lines)
    for panel, entries in groups.items() if fmt != "plate" else []:
        group = [p["probe"] for p in entries]
        path = export_path(slug, panel, fmt, EXPORT_FORMATS[fmt][1])
        try:
            if fmt == "csv":
                export_csv(group, path)
            elif fmt == "tsv":
                export_tsv(group, path)
            elif fmt == "idt":
                export_idt_order(group, path)
                ordered[panel] = entries
            else:
                export_fasta(group, path)
            lines.append(f"{panel.capitalize()} panel: {len(group)} probes → {path.name}")
            log(slug, "exported", path.name)
        except ValueError as e:
            lines.append(f"{panel.capitalize()} panel: {e}")
            errors.append(lines[-1])
    if ordered:
        meta = load_meta(slug)
        meta["ordered_revision"] = meta["revision"]
        meta["ordered_snapshot"] = f"ordered_r{meta['revision']}.json"
        _write_json(
            root() / slug / meta["ordered_snapshot"],
            {
                "panels": sorted(ordered),
                "passing_only": passing_only,
                "probes": [
                    {"id": p["id"], **{f: getattr(p["probe"], f) for f in ORDERED_FIELDS}}
                    for entries in ordered.values()
                    for p in entries
                ],
            },
        )
        save_meta(slug, meta)
    if not lines:
        lines = ["No probes to export."]
        errors = list(lines)
    return lines, errors


def exports(slug: str) -> list[Path]:
    return sorted(
        (root() / slug / "exports").glob("*"), key=lambda p: p.stat().st_mtime, reverse=True
    )


def _write_json(path: Path, data) -> None:
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1, default=str), encoding="utf-8")
    tmp.replace(path)  # atomic: a crash mid-write never leaves a half-written project
