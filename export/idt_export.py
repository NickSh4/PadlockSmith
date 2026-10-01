"""IDT order sheet export (Phase 2: provenance columns)."""
from __future__ import annotations
import csv
from pathlib import Path
from data.models import ProbeCandidate, Protocol


def export_idt_order(candidates: list[ProbeCandidate], path: str | Path):
    """Export IDT ordering sheet.

    Columns: Name, Sequence, Scale, Purification, Product Type, Control, Restraints Hash
    KOD/T4RNL2 -> Ultramer RNA Oligo
    SCRINSHOT -> DNA Ultramer
    """
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Name", "Sequence", "Scale", "Purification",
                     "Product Type", "Is Control", "Restraints Hash"])
        for i, c in enumerate(candidates):
            name = f"{c.target.gene_symbol}_{c.protocol.value}_{c.lbar_id or i+1}"
            if c.is_control:
                name = f"CTRL_{name}"
            seq = c.idt_notation
            scale = "100 nmol"
            purif = "Standard Desalting"

            if c.protocol in (Protocol.KOD, Protocol.T4RNL2):
                product = "Ultramer RNA Oligo"
            else:
                product = "DNA Ultramer"

            r_hash = c.provenance.restraints_hash if c.provenance else ""
            w.writerow([name, seq, scale, purif, product, c.is_control, r_hash])
