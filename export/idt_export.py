"""IDT order sheet export (Phase 2: provenance columns)."""
from __future__ import annotations
import csv
import re
from pathlib import Path
from data.models import ProbeCandidate, Protocol


def parse_barcodes(lines) -> dict[str, str]:
    """Parse 'name,barcode' rows (header optional). Raises ValueError on a non-ACGT barcode."""
    barcodes = {}
    for row in csv.reader(lines):
        if len(row) < 2 or row[0].strip().lower() in ("", "gene", "name"):
            continue
        seq = row[1].strip().upper()
        if not seq or set(seq) - set("ACGT"):
            raise ValueError(f"Barcode for '{row[0]}' must be A/C/G/T only, got '{row[1]}'")
        barcodes[row[0].strip()] = seq
    return barcodes


def check_barcodes(candidates: list[ProbeCandidate]) -> None:
    """Refuse the placeholder N barcode: IDT would synthesise random bases there."""
    missing = sorted({c.lbar_id or c.target.gene_symbol for c in candidates
                      if "N" in c.lbar_seq.upper()})
    if missing:
        raise ValueError(f"No barcode (lbar) assigned for: {', '.join(missing)}. "
                         "Provide barcodes before exporting an IDT order.")


def order_name(c: ProbeCandidate, i: int) -> str:
    """IDT needs unique names; all probes of a gene share lbar_id, so number them."""
    label = c.lbar_id if c.lbar_id and c.lbar_id != c.target.gene_symbol else ""
    name = "_".join(p for p in (c.target.gene_symbol, c.protocol.value, label, str(i + 1)) if p)
    name = re.sub(r"[^A-Za-z0-9_.-]", "-", name)  # order sheets reject '>' from c.35G>A names
    return f"CTRL_{name}" if c.is_control else name


def export_idt_order(candidates: list[ProbeCandidate], path: str | Path):
    """Export IDT ordering sheet.

    Columns: Name, Sequence, Scale, Purification, Product Type, Control, Restraints Hash
    KOD/T4RNL2 -> Ultramer RNA Oligo
    SCRINSHOT -> DNA Ultramer

    Raises ValueError if any probe still has the placeholder N barcode:
    IDT would synthesise random bases there and the probe could not be decoded.
    """
    check_barcodes(candidates)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Name", "Sequence", "Scale", "Purification",
                     "Product Type", "Is Control", "Restraints Hash"])
        for i, c in enumerate(candidates):
            name = order_name(c, i)
            seq = c.idt_notation
            scale = "100 nmol"
            purif = "Standard Desalting"

            if c.protocol in (Protocol.KOD, Protocol.T4RNL2):
                product = "Ultramer RNA Oligo"
            else:
                product = "DNA Ultramer"

            r_hash = c.provenance.restraints_hash if c.provenance else ""
            w.writerow([name, seq, scale, purif, product, c.is_control, r_hash])
