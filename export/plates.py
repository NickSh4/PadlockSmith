"""Order-ready plates: well layout, pooling sheet, and a cost estimate from your own prices.

Plates fill row-wise (A1, A2 … A12, B1), as the insituLOH_v2 order that shipped did. Sequences
use IDT notation without spaces (/5Phos/…rG). Prices are never assumed: the estimate uses the
unit prices you enter.

The default scale goes on IDT's "picomole Plate Order Form" sheet, the way the lab orders:
Quantity Only, 0.2 nmol, short orders padded with EMPTY wells to the sheet's 288-oligo
minimum, and the RNA notes for its Special Instructions box (form_header).
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from data.models import ProbeCandidate
from export.idt_export import check_barcodes, order_name

PLATES = {96: (8, 12), 384: (16, 24)}

# IDT plate order template: scale -> (allowed lengths or None, purifications), as listed in
# its Instructions sheet and scale drop-downs.
SCALES = {
    # picomole sheet; it states no lengths, so this is the Ultramer range (45-200 bases)
    "200 picomole Ultramer DNA Plate Oligo": ((45, 200), ["Standard Desalting"]),
    "25 nmole DNA Plate Oligo": ((15, 60), ["Standard Desalting"]),
    "100 nmole DNA Plate Oligo": (
        (15, 90),
        [
            "Standard Desalting",
            "PAGE Purification",
            "HPLC Purification",
            "RNase-Free HPLC Purification",
        ],
    ),
    "250 nmole DNA Plate Oligo": (
        (5, 100),
        [
            "Standard Desalting",
            "PAGE Purification",
            "HPLC Purification",
            "RNase-Free HPLC Purification",
            "IE-HPLC Purification",
        ],
    ),
    "1 umole DNA Plate Oligo": (
        (5, 100),
        [
            "Standard Desalting",
            "PAGE Purification",
            "HPLC Purification",
            "RNase-Free HPLC Purification",
            "IE-HPLC Purification",
        ],
    ),
    # None = no length check. These are the scales a padlock with an rN actually needs,
    # so they are also the ones that go unvalidated — fill in the real ranges from your
    # copy of IDT's form rather than leaving the gap silent.
    "100 nmole RNA Plate Oligo": (None, ["Standard Desalting", "RNase-Free HPLC Purification"]),
    "250 nmole RNA Plate Oligo": (None, ["Standard Desalting", "RNase-Free HPLC Purification"]),
    "1 umole RNA Plate Oligo": (None, ["Standard Desalting", "RNase-Free HPLC Purification"]),
    "4 nmole Ultramer DNA Plate Oligo": ((45, 200), ["Standard Desalting"]),
    "20 nmole Ultramer DNA Plate Oligo": ((45, 200), ["Standard Desalting"]),
    "PAGE Ultramer Plate Oligo": ((45, 200), ["PAGE Purification"]),
}
# Header of the order table (row 34) in IDT's Plate Order Form, in order.
ORDER_COLUMNS = [
    "Plate Name",
    "Well Position",
    "Sequence Name",
    "Sequence",
    "Scale",
    "Purification",
    "Normalization Style",
    "Quantity (nmoles)",
    "Concentration (µM)",
    "Volume\n (µL)",
    "Buffer",
    "Notes",
]
# The "picomole Plate Order Form" sheet: its table header (row 34), its fixed fill for the
# lab's orders, its plate types (D25 drop-down) and its stated minimum order.
PICOMOLE = {"200 picomole Ultramer DNA Plate Oligo"}
PICOMOLE_COLUMNS = ["Plate Name(s)"] + [c for c in ORDER_COLUMNS[1:] if not c.startswith("Volume")]
PICOMOLE_FILL = ["Quantity Only", 0.2, "", "IDTE Buffer pH 8.0 (10mM Tris-HCl, 0.1mM EDTA)"]
PICOMOLE_PLATES = {96: "96-well V-bottom", 384: "384 Axygen Deep Well"}
PICOMOLE_MIN_ORDER = 288


def columns(scale: str) -> list[str]:
    return PICOMOLE_COLUMNS if scale in PICOMOLE else ORDER_COLUMNS


def wells(size: int = 96) -> list[str]:
    rows, cols = PLATES[size]
    return [f"{chr(65 + r)}{c}" for r in range(rows) for c in range(1, cols + 1)]


def _has_rna(c: ProbeCandidate) -> bool:
    return re.search(r"r[ACGU]", c.idt_notation) is not None


def layout(probes: list[ProbeCandidate], size: int = 96) -> list[dict]:
    """[{plate, well, name, sequence}] — a new plate starts when one is full."""
    check_barcodes(probes)
    ws = wells(size)
    return [
        {
            "plate": i // len(ws) + 1,
            "well": ws[i % len(ws)],
            "name": order_name(c, i),
            "sequence": c.idt_notation.replace(" ", ""),
        }
        for i, c in enumerate(probes)
    ]


def length(c: ProbeCandidate) -> int:
    """Bases in the oligo (DNA + RNA), modifications excluded."""
    return len(re.sub(r"/[^/]*/|\s|r(?=[ACGU])", "", c.idt_notation))


def order_form(
    rows: list[dict],
    probes: list[ProbeCandidate],
    plate_prefix: str,
    scale: str,
    purification: str,
    size: int = 96,
) -> list[list]:
    """Rows for the table of IDT's order sheet for `scale` (see columns); raises if a probe
    doesn't fit the scale. A picomole order is padded with EMPTY wells to its minimum."""
    if scale not in SCALES:
        raise ValueError(f"Unknown IDT scale: {scale}")
    lengths, purifications = SCALES[scale]
    if purification not in purifications:
        raise ValueError(
            f"{purification} isn't offered for {scale} (choose {', '.join(purifications)})"
        )
    if lengths:
        bad = [
            (r["name"], length(c))
            for r, c in zip(rows, probes)
            if not lengths[0] <= length(c) <= lengths[1]
        ]
        if bad:
            lo, hi = min(n for _, n in bad), max(n for _, n in bad)
            span = f"{lo}-{hi}" if lo != hi else str(lo)
            names = ", ".join(n for n, _ in bad[:2])
            more = f" and {len(bad) - 2} more" if len(bad) > 2 else ""
            raise ValueError(
                f"{scale} takes {lengths[0]}-{lengths[1]} bases, but {len(bad)} "
                f"{'probe is' if len(bad) == 1 else 'probes are'} outside that ({span} nt): "
                f"{names}{more}. Choose an IDT scale that takes {span}-nt oligos."
            )
    fill = PICOMOLE_FILL if scale in PICOMOLE else ["Full Yield", "", "", "", ""]

    def line(plate, well, name, seq, note):
        return [f"{plate_prefix} plate {plate}", well, name, seq, scale, purification, *fill, note]

    out = [
        line(
            r["plate"],
            r["well"],
            r["name"],
            r["sequence"],
            "contains RNA base (rN)" if _has_rna(c) else "",
        )
        for r, c in zip(rows, probes)
    ]
    if scale in PICOMOLE:  # the sheet says to list empty wells as EMPTY in name and sequence
        ws = wells(size)
        out += [
            line(i // len(ws) + 1, ws[i % len(ws)], "EMPTY", "EMPTY", "")
            for i in range(len(rows), PICOMOLE_MIN_ORDER)
        ]
    return out


def form_header(probes: list[ProbeCandidate], scale: str, size: int, stock_um: float) -> str:
    """What goes above the picomole sheet's table: plate type, scale and, for probes with an
    rN, the Special Instructions the lab orders RNA with (the scale drop-down has no RNA)."""
    lines = [
        "Sheet: picomole Plate Order Form",
        f"Plate Type: {PICOMOLE_PLATES[size]}",
        f"Scale: {scale}",
    ]
    if any(_has_rna(c) for c in probes):
        lines += [
            "Special Instructions:",
            "PLEASE NOTE THESE ARE RNA OLIGOS",
            "SCALE OF SYNTHESIS SHOULD BE 4 nmol (4nmRU)",
            f"Resuspension should be at {stock_um:g} uM",  # the pooling sheet's stock
        ]
    return "\n".join(lines) + "\n"


def pooling(rows: list[dict], stock_um: float, per_probe_um: float, pool_ul: float) -> list[dict]:
    """Volume of each probe for one equimolar pool; raises if the pool can't be made."""
    if min(stock_um, per_probe_um, pool_ul) <= 0:
        raise ValueError("Stock, per-probe concentration and pool volume must be positive")
    each = per_probe_um * pool_ul / stock_um
    water = pool_ul - each * len(rows)
    if water < 0:
        most = int(stock_um / per_probe_um)
        raise ValueError(
            f"{len(rows)} probes at {per_probe_um:g} µM each from {stock_um:g} µM stocks "
            f"don't fit in {pool_ul:g} µL (at most {most} probes). Lower the per-probe "
            "concentration or split the pool."
        )
    out = [{**r, "volume_ul": round(each, 2)} for r in rows]
    out.append(
        {
            "plate": "",
            "well": "",
            "name": "water / buffer",
            "sequence": "",
            "volume_ul": round(water, 2),
        }
    )
    return out


def cost(
    probes: list[ProbeCandidate], per_dna_base: float, per_rna_base: float, per_phos: float
) -> float:
    """Sum of bases x unit price plus the 5'-phosphate fee per oligo, at the prices you entered."""
    total = 0.0
    for c in probes:
        n_rna = len(re.findall(r"r[ACGU]", c.idt_notation))
        n_dna = len(re.sub(r"/[^/]*/|r[ACGU]|\s", "", c.idt_notation))
        total += (
            n_dna * per_dna_base
            + n_rna * per_rna_base
            + (per_phos if "/5Phos/" in c.idt_notation else 0)
        )
    return round(total, 2)


def write(path: Path, rows: list[dict], columns: list[tuple[str, str]]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([title for _, title in columns])
        for r in rows:
            w.writerow([r.get(key, "") for key, _ in columns])
