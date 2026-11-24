"""HPA expression lookups and cell-type markers, on small local tables (no network)."""

import os
import sys
import zipfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from core import expression


def _zip(path, name, header, rows):
    with zipfile.ZipFile(path, "w") as z:
        z.writestr(
            name + ".tsv", "\n".join(["\t".join(header)] + ["\t".join(map(str, r)) for r in rows])
        )


@pytest.fixture(autouse=True)
def tables(tmp_path, monkeypatch):
    monkeypatch.setattr(expression, "CACHE", tmp_path)
    expression.table.cache_clear()
    _zip(
        tmp_path / "rna_tissue_consensus.tsv.zip",
        "rna_tissue_consensus",
        ["Gene", "Gene name", "Tissue", "nTPM"],
        [
            ("E1", "GAD1", "brain", 69.1),
            ("E1", "GAD1", "liver", 0.4),
            ("E2", "ACTB", "brain", 3100.0),
            ("E2", "ACTB", "liver", 2500.0),
        ],
    )
    _zip(
        tmp_path / "rna_single_cell_type.tsv.zip",
        "rna_single_cell_type",
        ["Gene", "Gene name", "Cell type", "nCPM"],
        [
            ("E1", "GAD1", "inhibitory neurons", 309.1),
            ("E1", "GAD1", "hepatocytes", 2.0),
            ("E2", "ACTB", "inhibitory neurons", 900.0),
            ("E2", "ACTB", "hepatocytes", 1200.0),
        ],
    )
    yield
    expression.table.cache_clear()


def test_levels_and_flags():
    lv = expression.gene_levels(["Gad1", "ACTB", "NOPE"], "liver")  # mouse-style symbol resolves
    assert lv["Gad1"]["ntpm"] == 0.4 and lv["Gad1"]["flag"] == "low"
    assert lv["Gad1"]["top_tissue"] == ["brain", 69.1]
    assert lv["Gad1"]["top_cells"][0] == ("inhibitory neurons", 309.1)
    assert lv["ACTB"]["flag"] == "very high"
    assert lv["NOPE"]["flag"] == "no data"


def test_markers_use_hpa_enriched_rule():
    m = expression.markers("inhibitory neurons")
    assert [h["gene"] for h in m] == ["GAD1"]  # ACTB is broadly expressed, not enriched
    assert m[0]["fold"] == round(309.1 / 2.0, 1)
    assert expression.markers("hepatocytes") == []


def test_lists():
    assert expression.tissues() == ["brain", "liver"]
    assert expression.cell_types() == ["hepatocytes", "inhibitory neurons"]


def test_cell_groups_place_each_type_once_and_keep_strays():
    groups = expression.cell_groups(expression.cell_types())
    assert groups == [
        ("Liver & pancreas", "sym_o_glucose", ["hepatocytes"]),
        ("Other", "sym_o_category", ["inhibitory neurons"]),
    ]  # unknown names aren't dropped
    members = [t for _, _, m in expression.CELL_GROUPS for t in m]
    assert len(members) == len(set(members)) == 154  # HPA v24 single-cell types, one tile each
