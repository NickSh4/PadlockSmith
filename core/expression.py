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
from functools import cache
from pathlib import Path
from typing import Any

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
        with (
            urllib.request.urlopen(URL.format(TABLES[kind]), timeout=120) as r,
            open(tmp, "wb") as f,
        ):
            f.write(r.read())
        tmp.replace(p)  # never leave a half-downloaded table behind
    return p


@cache
def table(kind: str) -> dict[str, dict[str, float]]:
    """{GENE SYMBOL: {tissue or cell type: value}} for kind 'tissue' or 'cell'."""
    out: dict[str, dict[str, float]] = {}
    with zipfile.ZipFile(_path(kind)) as z, z.open(z.namelist()[0]) as h:
        for row in csv.DictReader(io.TextIOWrapper(h, encoding="utf-8"), delimiter="\t"):
            where = row.get("Tissue") or row.get("Cell type")
            if not where:
                continue  # neither column present: a None key would poison the table
            out.setdefault(str(row["Gene name"]).upper(), {})[where] = float(
                row["nTPM" if kind == "tissue" else "nCPM"]
            )
    return out


def source() -> str:
    """Provenance line stored with every snapshot."""
    dates = [datetime.date.fromtimestamp(_path(k).stat().st_mtime).isoformat() for k in TABLES]
    return f"Human Protein Atlas (CC BY 4.0), tables downloaded {max(dates)}"


def tissues() -> list[str]:
    return sorted({t for v in table("tissue").values() for t in v})


def cell_types() -> list[str]:
    return sorted({c for v in table("cell").values() for c in v})


# Picker groups: (label, Material Symbols icon, HPA cell types). Hand-made from HPA's 154 names;
# anything HPA adds later lands in "Other" until it is placed here.
CELL_GROUPS = [
    (
        "Brain & nerve",
        "sym_o_neurology",
        [
            "astrocytes",
            "bergmann glia",
            "brain excitatory neurons",
            "brain inhibitory neurons",
            "choroid plexus epithelial cells",
            "ependymal cells",
            "microglia",
            "oligodendrocyte progenitor cells",
            "oligodendrocytes",
            "other brain neurons",
            "schwann cells",
        ],
    ),
    (
        "Eye",
        "sym_o_ophthalmology",
        [
            "cone photoreceptor cells",
            "conjunctival goblet cells",
            "lacrimal acinar cells",
            "müller glia",
            "ocular epithelial cells",
            "retinal amacrine cells",
            "retinal bipolar cells",
            "retinal ganglion cells",
            "retinal horizontal cells",
            "retinal pigment epithelial cells",
            "rod photoreceptor cells",
        ],
    ),
    (
        "Blood & immune",
        "sym_o_immunology",
        [
            "b-cells",
            "cdc",
            "erythrocyte progenitors",
            "erythrocytes",
            "hematopoietic stem cells",
            "hofbauer cells",
            "innate lymphoid cells",
            "kupffer cells",
            "macrophages",
            "mast cells",
            "medullary thymic epithelial cells",
            "megakaryocyte progenitors",
            "megakaryocyte-erythroid progenitors",
            "megakaryocytes",
            "monocyte progenitors",
            "monocytes",
            "neutrophil progenitors",
            "neutrophils",
            "nk-cells",
            "pdcs",
            "plasma cells",
            "platelets",
            "t-cells",
            "thymic myoid cells",
            "thymocytes",
        ],
    ),
    (
        "Heart & vessels",
        "sym_o_cardiology",
        [
            "cardiomyocytes",
            "epicardial cells",
            "lymphatic endothelial cells",
            "pericytes",
            "smooth muscle cells",
            "vascular endothelial cells",
            "vascular smooth muscle cells",
        ],
    ),
    (
        "Muscle & stroma",
        "sym_o_rheumatology",
        [
            "adipocytes",
            "fibro-adipogenic progenitors",
            "fibroblasts",
            "mesothelial cells",
            "myonuclei",
            "myosatellite cells",
        ],
    ),
    (
        "Skin",
        "sym_o_dermatology",
        ["basal keratinocytes", "melanocytes", "suprabasal keratinocytes"],
    ),
    (
        "Lung & airway",
        "sym_o_pulmonology",
        [
            "alveolar cells type 1",
            "alveolar cells type 2",
            "respiratory basal cells",
            "respiratory ciliated cells",
            "respiratory deuterosomal cells",
            "respiratory ionocytes",
            "respiratory secretory cells",
            "submucosal glandular cells",
            "transitional alveolar cells",
        ],
    ),
    (
        "Mouth & gut",
        "sym_o_gastroenterology",
        [
            "colonocytes",
            "enteric stem cells",
            "enteric transient amplifying cells",
            "enterocytes",
            "esophageal apical cells",
            "esophageal basal cells",
            "esophageal suprabasal cells",
            "foveolar cells",
            "gastric chief cells",
            "gastric progenitor cells",
            "goblet cells",
            "mucous neck cells",
            "neuroendocrine cells",
            "paneth cells",
            "parietal cells",
            "salivary acinar cells",
            "salivary basal cells",
            "salivary duct cells",
            "salivary ionocytes",
            "salivary myoepithelial cells",
            "tuft cells",
        ],
    ),
    (
        "Liver & pancreas",
        "sym_o_glucose",
        [
            "cholangiocytes",
            "hepatic stellate cells",
            "hepatocytes",
            "pancreatic acinar cells",
            "pancreatic duct cells",
            "pancreatic islet cells",
        ],
    ),
    (
        "Kidney & bladder",
        "sym_o_nephrology",
        [
            "distal convoluted tubule cells",
            "loop of henle epithelial cells",
            "papillary tip epithelial cells",
            "podocytes",
            "proximal tubule cells",
            "renal collecting duct intercalated cells",
            "renal collecting duct principal cells",
            "renal connecting tubule cells",
            "urothelial cells",
        ],
    ),
    (
        "Hormone glands",
        "sym_o_endocrinology",
        [
            "adrenal cortex cells",
            "adrenal medulla cells",
            "corticotrophs",
            "gonadotrophs",
            "lactotrophs",
            "pituicytes/fscs",
            "pituitary stem cells",
            "somatotrophs",
            "thyrotrophs",
        ],
    ),
    (
        "Female & placenta",
        "sym_o_gynecology",
        [
            "breast hormone-responsive cells",
            "breast lactating cells",
            "breast myoepithelial cells",
            "breast secretory cells",
            "cytotrophoblasts",
            "decidual stromal cells",
            "endometrial ciliated cells",
            "endometrial glandular cells",
            "endometrial luminal cells",
            "endometrial secretory cells",
            "endometrial stromal cells",
            "extravillous trophoblasts",
            "fallopian secretory cells",
            "fallopian tube ciliated cells",
            "granulosa cells",
            "migrating cytotrophoblasts",
            "oocytes",
            "ovarian stromal cells",
            "syncytiotrophoblasts",
        ],
    ),
    (
        "Male",
        "sym_o_urology",
        [
            "basal prostatic cells",
            "differentiating spermatogonia",
            "early primary spermatocytes",
            "early spermatids",
            "epididymal basal cells",
            "epididymal clear cells",
            "epididymal efferent duct absorptive cells",
            "epididymal efferent duct ciliated cells",
            "epididymal principal cells",
            "late primary spermatocytes",
            "late spermatids",
            "leydig cells",
            "peritubular myoid cells",
            "prostatic club cells",
            "prostatic glandular cells",
            "prostatic hillock cells",
            "sertoli cells",
            "undifferentiated spermatogonia",
        ],
    ),
]


def cell_groups(types: list[str]) -> list[tuple[str, str, list[str]]]:
    """CELL_GROUPS limited to `types`, plus an "Other" group for any type not placed."""
    have = set(types)
    out = [(name, icon, [t for t in members if t in have]) for name, icon, members in CELL_GROUPS]
    placed = {t for _, _, members in CELL_GROUPS for t in members}
    rest = [t for t in types if t not in placed]
    return [g for g in out if g[2]] + ([("Other", "sym_o_category", rest)] if rest else [])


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
        out[g] = {
            "ntpm": v,
            "flag": flag(v) if t else "no data",
            "top_tissue": [top_t[0], top_t[1]] if top_t else None,
            "top_cells": sorted(c.items(), key=lambda kv: -kv[1])[:3],
        }
    return out


def markers(cell_type: str, n: int = 20) -> list[dict]:
    """Genes enriched in `cell_type` (>= 4x any other cell type), highest expression first."""
    hits: list[dict[str, Any]] = []
    for gene, vals in table("cell").items():
        v = vals.get(cell_type, 0.0)
        if v <= 0:
            continue
        other = max((x for ct, x in vals.items() if ct != cell_type), default=0.0)
        if v >= ENRICHED_FOLD * other:
            hits.append({"gene": gene, "ncpm": v, "fold": round(v / other, 1) if other else None})
    return sorted(hits, key=lambda h: -float(h["ncpm"]))[:n]
