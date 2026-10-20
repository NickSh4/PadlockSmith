"""Order-ready plates: well layout, pooling sheet, and a cost estimate from your own prices.

Plates fill column-wise (A1, B1 … H1, A2), IDT's default. Sequences use IDT notation without
spaces (/5Phos/…rG). Prices are never assumed: the estimate uses the unit prices you enter.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

from data.models import ProbeCandidate
from export.idt_export import check_barcodes, order_name

PLATES = {96: (8, 12), 384: (16, 24)}


def wells(size: int = 96) -> list[str]:
    rows, cols = PLATES[size]
    return [f"{chr(65 + r)}{c}" for c in range(1, cols + 1) for r in range(rows)]


def layout(probes: list[ProbeCandidate], size: int = 96) -> list[dict]:
    """[{plate, well, name, sequence}] — a new plate starts when one is full."""
    check_barcodes(probes)
    ws = wells(size)
    return [{"plate": i // len(ws) + 1, "well": ws[i % len(ws)], "name": order_name(c, i),
             "sequence": c.idt_notation.replace(" ", "")} for i, c in enumerate(probes)]


def pooling(rows: list[dict], stock_um: float, per_probe_um: float, pool_ul: float) -> list[dict]:
    """Volume of each probe for one equimolar pool; raises if the pool can't be made."""
    if min(stock_um, per_probe_um, pool_ul) <= 0:
        raise ValueError("Stock, per-probe concentration and pool volume must be positive")
    each = per_probe_um * pool_ul / stock_um
    water = pool_ul - each * len(rows)
    if water < 0:
        most = int(stock_um / per_probe_um)
        raise ValueError(f"{len(rows)} probes at {per_probe_um:g} µM each from {stock_um:g} µM stocks "
                         f"don't fit in {pool_ul:g} µL (at most {most} probes). Lower the per-probe "
                         "concentration or split the pool.")
    out = [{**r, "volume_ul": round(each, 2)} for r in rows]
    out.append({"plate": "", "well": "", "name": "water / buffer", "sequence": "", "volume_ul": round(water, 2)})
    return out


def cost(probes: list[ProbeCandidate], per_dna_base: float, per_rna_base: float,
         per_phos: float) -> float:
    """Sum of bases x unit price plus the 5'-phosphate fee per oligo, at the prices you entered."""
    total = 0.0
    for c in probes:
        n_rna = len(re.findall(r"r[ACGU]", c.idt_notation))
        n_dna = len(re.sub(r"/[^/]*/|r[ACGU]|\s", "", c.idt_notation))
        total += n_dna * per_dna_base + n_rna * per_rna_base + (per_phos if "/5Phos/" in c.idt_notation else 0)
    return round(total, 2)


def write(path: Path, rows: list[dict], columns: list[tuple[str, str]]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([title for _, title in columns])
        for r in rows:
            w.writerow([r.get(key, "") for key, _ in columns])
