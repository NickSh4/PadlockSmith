"""Plate layout, pooling volumes and cost estimate."""

import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from data.models import ProbeCandidate, ProbeTarget, Protocol
from export import plates


def _probe(i, idt="/5Phos/ACGTACGT rG"):
    t = ProbeTarget("Gene", "NM_1", "ACGT" * 10, 0, 40)
    return ProbeCandidate(
        target=t,
        arm5="AAAA",
        arm3="CCCC",
        junction_pos=i,
        junction_shift=0,
        lbar_id="Gene",
        protocol=Protocol.KOD,
        idt_notation=idt,
    )


def test_wells_fill_columns_first():
    w = plates.wells(96)
    assert (
        w[:3] == ["A1", "B1", "C1"] and w[7:9] == ["H1", "A2"] and w[-1] == "H12" and len(w) == 96
    )
    assert plates.wells(384)[15:17] == ["P1", "A2"] and len(plates.wells(384)) == 384


def test_layout_starts_new_plate_and_strips_spaces():
    rows = plates.layout([_probe(i) for i in range(97)], 96)
    assert rows[95]["plate"] == 1 and rows[95]["well"] == "H12"
    assert rows[96]["plate"] == 2 and rows[96]["well"] == "A1"
    assert rows[0]["sequence"] == "/5Phos/ACGTACGTrG"
    assert len({r["name"] for r in rows}) == 97


def test_pooling_volumes_and_overflow():
    rows = plates.layout([_probe(i) for i in range(10)], 96)
    pool = plates.pooling(rows, stock_um=100, per_probe_um=1, pool_ul=100)
    assert all(r["volume_ul"] == 1.0 for r in pool[:-1]) and pool[-1]["volume_ul"] == 90.0
    with pytest.raises(ValueError, match="at most 10"):
        plates.pooling(plates.layout([_probe(i) for i in range(11)], 96), 100, 10, 100)


def test_cost_counts_dna_rna_and_phosphate():
    p = _probe(0)  # 8 DNA bases, 1 RNA base, 5'Phos
    assert plates.cost(
        [p, copy.deepcopy(p)], per_dna_base=0.5, per_rna_base=10, per_phos=20
    ) == 2 * (4 + 10 + 20)


def test_build_db_reports_missing_tool_and_fasta(tmp_path, monkeypatch):
    from core.errors import BlastUnavailable, ExternalToolError
    from qc import blast

    with pytest.raises(ExternalToolError, match="FASTA not found"):
        blast.build_db(str(tmp_path / "nope.fa"))
    fa = tmp_path / "tx.fa"
    fa.write_text(">NM_1\nACGT\n")
    monkeypatch.setattr(blast.shutil, "which", lambda _name: None)
    with pytest.raises(BlastUnavailable, match="makeblastdb"):
        blast.build_db(str(fa), tmp_path)


def test_idt_export_refuses_placeholder_barcode_on_plates():
    p = _probe(0)
    p.lbar_seq = "NNNN"
    with pytest.raises(ValueError, match="No barcode"):
        plates.layout([p])


def test_order_form_matches_idt_template_and_checks_scale():
    long = _probe(0, idt="/5Phos/" + "ACGT" * 15 + " rG")  # 60 DNA + 1 RNA base
    rows = plates.layout([long, copy.deepcopy(long)], 96)
    form = plates.order_form(
        rows,
        [long, long],
        "proj_expression",
        "4 nmole Ultramer DNA Plate Oligo",
        "Standard Desalting",
    )
    assert len(plates.ORDER_COLUMNS) == 12 and len(form[0]) == 12
    assert form[1][:3] == ["proj_expression plate 1", "B1", rows[1]["name"]]
    assert (
        form[0][3].endswith("rG")
        and form[0][6] == "Full Yield"
        and form[0][11] == "contains RNA base (rN)"
    )
    with pytest.raises(ValueError, match="15-60 bases"):
        plates.order_form(rows, [long, long], "p", "25 nmole DNA Plate Oligo", "Standard Desalting")
    with pytest.raises(ValueError, match="isn't offered"):
        plates.order_form(
            rows, [long, long], "p", "4 nmole Ultramer DNA Plate Oligo", "HPLC Purification"
        )
    assert plates.length(long) == 61


def test_dna_only_probe_gets_no_rna_note():
    dna = _probe(0, idt="/5Phos/" + "ACGT" * 15)
    form = plates.order_form(
        plates.layout([dna]), [dna], "p", "4 nmole Ultramer DNA Plate Oligo", "Standard Desalting"
    )
    assert form[0][11] == ""
