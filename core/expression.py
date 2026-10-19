"""Gene expression levels and cell-type markers from the Human Protein Atlas (CC BY 4.0).

Two HPA tables are downloaded once into .cache/hpa and read locally afterwards:
    rna_tissue_consensus.tsv.zip   gene x tissue, nTPM
    rna_single_cell_type.tsv.zip   gene x cell type, nCPM
Genes are looked up by upper-cased symbol, so mouse or chicken symbols resolve to the human
ortholog's values (HPA is human data). Cite: Uhlén M et al., Science 2015; proteinatlas.org.
"""
from __future__ import annotations

import csv
import datetime
import io
import urllib.request
import zipfile
from functools import lru_cache
from pathlib import Path

CACHE = Path(__file__).resolve().parent.parent / ".cache" / "hpa"
URL = "https://www.proteinatlas.org/download/tsv/{}.tsv.zip"
TABLES = {"tissue": "rna_tissue_consensus", "cell": "rna_single_cell_type"}

# shortcut: cut-offs are not calibrated for padlock ISS (high ~ housekeeping level, where crowding
# starts in Xenium guidance); replace with values fitted to the lab's own spot counts.
LOW_NTPM = 5.0
HIGH_NTPM = 500.0
ENRICHED_FOLD = 4.0  # HPA's "cell type enriched": at least 4x the highest other cell type


def _path(kind: str) -> Path:
    p = CACHE / f"{TABLES[kind]}.tsv.zip"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        with urllib.request.urlopen(URL.format(TABLES[kind]), timeout=120) as r, open(tmp, "wb") as f:
            f.write(r.read())
        tmp.replace(p)  # never leave a half-downloaded table behind
    return p


@lru_cache(maxsize=None)
def table(kind: str) -> dict[str, dict[str, float]]:
    """{GENE SYMBOL: {tissue or cell type: value}} for kind 'tissue' or 'cell'."""
    out: dict[str, dict[str, float]] = {}
    with zipfile.ZipFile(_path(kind)) as z, z.open(z.namelist()[0]) as h:
        for row in csv.DictReader(io.TextIOWrapper(h, encoding="utf-8"), delimiter="\t"):
            where = row.get("Tissue") or row.get("Cell type")
            out.setdefault(row["Gene name"].upper(), {})[where] = float(row["nTPM" if kind == "tissue" else "nCPM"])
    return out


def source() -> str:
    """Provenance line stored with every snapshot."""
    dates = [datetime.date.fromtimestamp(_path(k).stat().st_mtime).isoformat() for k in TABLES]
    return f"Human Protein Atlas (CC BY 4.0), tables downloaded {max(dates)}"


def tissues() -> list[str]:
    return sorted({t for v in table("tissue").values() for t in v})


def cell_types() -> list[str]:
    return sorted({c for v in table("cell").values() for c in v})


def flag(ntpm: float | None) -> str:
    if ntpm is None:
        return "no data"
    return "low" if ntpm < LOW_NTPM else "very high" if ntpm >= HIGH_NTPM else ""


def gene_levels(genes: list[str], tissue: str) -> dict[str, dict]:
    """Per gene: nTPM in `tissue`, top tissue, top 3 cell types (nCPM), and a low/very-high flag."""
    tis, cell = table("tissue"), table("cell")
    out = {}
    for g in genes:
        t, c = tis.get(g.upper(), {}), cell.get(g.upper(), {})
        v = t.get(tissue)
        top_t = max(t.items(), key=lambda kv: kv[1]) if t else None
        out[g] = {"ntpm": v, "flag": flag(v) if t else "no data",
                  "top_tissue": [top_t[0], top_t[1]] if top_t else None,
                  "top_cells": sorted(c.items(), key=lambda kv: -kv[1])[:3]}
    return out


def markers(cell_type: str, n: int = 20) -> list[dict]:
    """Genes enriched in `cell_type` (>= 4x any other cell type), highest expression first."""
    hits = []
    for gene, vals in table("cell").items():
        v = vals.get(cell_type, 0.0)
        if v <= 0:
            continue
        other = max((x for ct, x in vals.items() if ct != cell_type), default=0.0)
        if v >= ENRICHED_FOLD * other:
            hits.append({"gene": gene, "ncpm": v, "fold": round(v / other, 1) if other else None})
    return sorted(hits, key=lambda h: -h["ncpm"])[:n]
