"""IDT order sheet export (Phase 2: provenance columns)."""

from __future__ import annotations

import csv
import re
from collections import Counter
from itertools import combinations
from pathlib import Path

from data.models import ProbeCandidate, Protocol


def parse_barcodes(lines) -> dict[str, str]:
    """Parse 'name,barcode' rows (header optional).

    Raises ValueError on a non-ACGT barcode, a repeated name, a repeated sequence, or
    mixed lengths. The UI flags collisions but cannot stop an export, and the CLI never
    saw them at all, so uniqueness is enforced here, at the one entry point both use.
    """
    barcodes: dict[str, str] = {}
    owner: dict[str, str] = {}
    for row in csv.reader(lines):
        if len(row) < 2 or row[0].strip().lower() in ("", "gene", "name"):
            continue
        name = row[0].strip()
        seq = row[1].strip().upper()
        if not seq or set(seq) - set("ACGT"):
            raise ValueError(f"Barcode for '{name}' must be A/C/G/T only, got '{row[1]}'")
        if name in barcodes:
            raise ValueError(
                f"'{name}' appears twice in the barcode file; the later row would win silently"
            )
        if seq in owner:
            raise ValueError(
                f"'{name}' and '{owner[seq]}' share the barcode {seq}. Their signals could "
                "not be told apart once synthesised."
            )
        # Mixed lengths change probe length per gene, which is what left the recorded
        # total_length stale and the QC length check reading the wrong number.
        if barcodes and len(seq) != len(next(iter(barcodes.values()))):
            raise ValueError(
                f"Barcode for '{name}' is {len(seq)} nt but the others are "
                f"{len(next(iter(barcodes.values())))} nt; all must be the same length"
            )
        barcodes[name] = seq
        owner[seq] = name
    return barcodes


def barcode_problems(rows: list[tuple[str, str]]) -> dict[str, str]:
    """Name -> problem text ("" when fine) for (name, stripped upper-case sequence) rows.

    "Empty" is only a warning (the row is simply not saved); every other non-empty
    message is an error. Checked in the order Empty, alphabet, length, duplicate, so a
    row shows the first thing to fix.
    """
    lengths = Counter(len(s) for _, s in rows if s)
    common = lengths.most_common(1)[0][0] if lengths else 0
    out: dict[str, str] = {}
    for name, seq in rows:
        if not seq:
            out[name] = "Empty"
        elif set(seq) - set("ACGT"):
            out[name] = "Only A, C, G, T allowed"
        elif len(seq) != common:
            out[name] = f"Length {len(seq)}, others {common}"
        else:
            # Both twins are flagged; otherwise the first owner reads OK beside its copy.
            other = next((n for n, s in rows if s == seq and n != name), "")
            out[name] = f"Duplicate of {other}" if other else ""
    return out


def closest_pair(seqs: dict[str, str]) -> tuple[int, str, str] | None:
    """Smallest Hamming distance between equal-length non-empty barcodes, with names.

    One mismatch can decode as the wrong gene, so the UI surfaces this.
    """
    best: tuple[int, str, str] | None = None
    for (a, sa), (b, sb) in combinations([(n, s) for n, s in seqs.items() if s], 2):
        if len(sa) != len(sb):
            continue
        d = sum(x != y for x, y in zip(sa, sb, strict=True))
        if best is None or d < best[0]:
            best = (d, a, b)
    return best


def check_barcodes(candidates: list[ProbeCandidate]) -> None:
    """Refuse barcodes that could not be decoded after synthesis.

    The placeholder N, which IDT would synthesise as random bases, and one barcode
    shared by two probes that must be told apart. parse_barcodes catches the latter on
    the way in, but a project's stored meta can be hand-edited or written by an older
    version, so the export is the backstop.
    """
    missing = sorted(
        {c.lbar_id or c.target.gene_symbol for c in candidates if "N" in c.lbar_seq.upper()}
    )
    if missing:
        raise ValueError(
            f"No barcode (lbar) assigned for: {', '.join(missing)}. "
            "Provide barcodes before exporting an IDT order."
        )

    # All probes of one gene share its barcode by design, so the unit that has to be
    # distinguishable is (gene, lbar_id) — for variant probes lbar_id holds the probe
    # name, which is what keeps a WT and a mutant probe apart.
    owners: dict[str, set[tuple[str, str]]] = {}
    for c in candidates:
        owners.setdefault(c.lbar_seq.upper(), set()).add((c.target.gene_symbol, c.lbar_id))
    clashes = {bc: sorted(who) for bc, who in owners.items() if len(who) > 1}
    if clashes:

        def _who(pairs):
            return ", ".join(f"{g}/{lid}" if lid and lid != g else g for g, lid in pairs)

        detail = "; ".join(f"{bc} shared by {_who(who)}" for bc, who in sorted(clashes.items()))
        raise ValueError(f"Barcode collision — these probes could not be told apart: {detail}")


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
        w.writerow(
            [
                "Name",
                "Sequence",
                "Scale",
                "Purification",
                "Product Type",
                "Is Control",
                "Restraints Hash",
            ]
        )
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
