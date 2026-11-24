"""Order-ready plates: well layout, pooling sheet, and a cost estimate from your own prices.

Plates fill column-wise (A1, B1 … H1, A2). Sequences use IDT notation without spaces
(/5Phos/…rG). Prices are never assumed: the estimate uses the unit prices you enter.

On the fill order: the sheet states a well per probe, so IDT fills what it says either
way. It only matters for a downstream step that assumes an order instead of reading the
sheet — a pipetting or OT2 protocol. Worth knowing that the insituLOH_v2 sheet that
shipped was filled row-wise (A1, A2, A3), so confirm which your protocols expect before
trusting this one.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from data.models import ProbeCandidate
from export.idt_export import check_barcodes, order_name

PLATES = {96: (8, 12), 384: (16, 24)}

# IDT "Plate Order Form" sheet: scale -> (allowed lengths or None, purifications), as listed
# in IDT's plate order template (Instructions sheet and the scale drop-down).
SCALES = {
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


def wells(size: int = 96) -> list[str]:
    rows, cols = PLATES[size]
    return [f"{chr(65 + r)}{c}" for c in range(1, cols + 1) for r in range(rows)]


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
    rows: list[dict], probes: list[ProbeCandidate], plate_prefix: str, scale: str, purification: str
) -> list[list]:
    """Rows for IDT's Plate Order Form table; raises if a probe doesn't fit the scale."""
    if scale not in SCALES:
        raise ValueError(f"Unknown IDT scale: {scale}")
    lengths, purifications = SCALES[scale]
    if purification not in purifications:
        raise ValueError(
            f"{purification} isn't offered for {scale} (choose {', '.join(purifications)})"
        )
    if lengths:
        bad = [
            f"{r['name']} ({length(c)} nt)"
            for r, c in zip(rows, probes)
            if not lengths[0] <= length(c) <= lengths[1]
        ]
        if bad:
            raise ValueError(
                f"{scale} takes {lengths[0]}-{lengths[1]} bases; too long or short: "
                + ", ".join(bad[:4])
                + (" …" if len(bad) > 4 else "")
            )
    return [
        [
            f"{plate_prefix} plate {r['plate']}",
            r["well"],
            r["name"],
            r["sequence"],
            scale,
            purification,
            "Full Yield",
            "",
            "",
            "",
            "",
            "contains RNA base (rN)" if re.search(r"r[ACGU]", c.idt_notation) else "",
        ]
        for r, c in zip(rows, probes)
    ]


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
