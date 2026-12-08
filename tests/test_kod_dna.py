"""KOD 3' end per panel: chimeric (3' rN, default) or all DNA (same oligo, that base as DNA)."""

import copy
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from core.designer import design_probes
from core.protocols import get_strategy
from core.restraints import SafetyError, build_active, load_all_presets
from data import project_store as store
from data.models import ProbeCandidate, ProbeTarget, Protocol, RestraintsProfile
from export import plates
from tests.test_designer import _make_target, _permissive_restraints
from tools import padlock_qc
from ui_web.anatomy import parts
from ui_web.page_project import PARAMS, panel_overrides
from ui_web.page_qc import _spec


def _cand(rn="rU", dna=False, protocol=Protocol.KOD):
    t = ProbeTarget("G", "T1", "ACGT" * 20, 0, 80)
    c = ProbeCandidate(
        target=t,
        arm5="GATCCGATCCGATCCGATCC",
        arm3="TACGTTACGTTACGTTACGT",
        junction_pos=20,
        junction_shift=0,
        lbar_id="L1",
        lbar_seq="ACGTACGTACGTACGTACGT",
        rn_bases=rn,
        rn_is_dna=dna,
        protocol=protocol,
    )
    s = get_strategy(protocol)
    c.full_sequence = s.assemble_probe(c)
    c.idt_notation = s.assemble_idt(c)
    c.total_length = len(c.full_sequence) + 1
    return c


def test_chimeric_kod_idt_is_unchanged():
    assert _cand("rG").idt_notation == (
        "/5Phos/TACGTTACGTTACGTTACGTACGTACGTACGTACGTACGTTGCGTCTATTTAGTGGAGCCGATCCGATCCGATCCGATCC rG"
    )


@pytest.mark.parametrize("rn,base", [("rU", "T"), ("rA", "A"), ("rC", "C"), ("rG", "G")])
def test_all_dna_idt_has_no_r_bases_and_same_length(rn, base):
    chim, dna = _cand(rn), _cand(rn, dna=True)
    assert dna.idt_notation == "/5Phos/" + dna.full_sequence + " " + base
    assert "r" not in dna.idt_notation.replace("/5Phos/", "")
    assert dna.full_sequence == chim.full_sequence and dna.total_length == chim.total_length
    assert plates.length(dna) == plates.length(chim)


def test_designer_all_dna_keeps_arms_and_junction():
    target = _make_target()
    base = _permissive_restraints()
    chim, _ = design_probes(target, build_active(base), Protocol.KOD)
    dna, _ = design_probes(target, build_active(base, {"kod_3prime": "dna"}), Protocol.KOD)
    assert chim and not any(c.rn_is_dna for c in chim)
    assert chim[0].idt_notation.rsplit(" ", 1)[1].startswith("r")
    assert dna and all(c.rn_is_dna for c in dna)
    key = lambda c: (c.arm3, c.arm5, c.junction_pos, c.arm5_tm, c.rn_bases)  # noqa: E731
    assert [key(c) for c in dna] == [key(c) for c in chim]
    assert all(not any(ch == "r" for ch in c.idt_notation[7:]) for c in dna)


def test_restraints_safety_errors():
    p = load_all_presets()
    assert p["kod_sop_default"].kod_3prime == "rna"
    build_active(p["kod_sop_default"], {"kod_3prime": "dna"})
    with pytest.raises(SafetyError):
        build_active(p["kod_sop_default"], {"kod_3prime": "both"})
    for name in ("t4rnl2_sop_default", "scrinshot_sop_default"):
        with pytest.raises(SafetyError):
            build_active(p[name], {"kod_3prime": "dna"})


def test_old_probes_json_loads_chimeric(tmp_path, monkeypatch):
    monkeypatch.setenv("PADLOCK_PROJECTS", str(tmp_path))
    slug = store.new_project("Old", {"expression": "KOD"})
    store.merge_design(slug, [_cand("rG")], {"expression"})
    path = tmp_path / slug / "probes.json"
    raw = json.loads(path.read_text(encoding="utf-8"))
    del raw[0]["probe"]["rn_is_dna"]
    path.write_text(json.dumps(raw), encoding="utf-8")
    assert store.load_probes(slug)[0]["probe"].rn_is_dna is False
    store.save_probes(slug, [{**store.load_probes(slug)[0]}])
    assert "rn_is_dna" in json.loads(path.read_text(encoding="utf-8"))[0]["probe"]


def test_page_qc_spec_rn_follows_the_panel():
    kod = RestraintsProfile(protocol=Protocol.KOD)
    dna = RestraintsProfile(protocol=Protocol.KOD, kod_3prime="dna")
    t4 = RestraintsProfile(protocol=Protocol.T4RNL2)
    assert (_spec(kod)["rn"], _spec(dna)["rn"], _spec(t4)["rn"]) == (1, 0, 1)
    chim, alldna = _cand("rG"), _cand("rG", dna=True)

    def blockers(c, spec):
        row = {"idt": c.idt_notation, "arm5": c.arm5, "arm3": c.arm3}
        return [f for f in padlock_qc.check([row], "KOD", spec=spec) if "ribonucleotide" in f[2]]

    assert not blockers(alldna, _spec(dna)) and not blockers(chim, _spec(kod))
    assert blockers(chim, _spec(dna))[0][0] == "BLOCKER"  # stale chimeric probe in a DNA panel
    assert blockers(alldna, _spec(kod))[0][0] == "BLOCKER"  # and the reverse


def test_padlock_qc_kod_dna_spec():
    assert padlock_qc.SPECS["KOD-DNA"]["rn"] == 0 and padlock_qc.SPECS["KOD"]["rn"] == 1
    chim, alldna = _cand("rG"), _cand("rG", dna=True)
    rows = lambda c: [{"idt": c.idt_notation, "arm5": c.arm5, "arm3": c.arm3}]  # noqa: E731
    has = lambda f: any("ribonucleotide" in x[2] for x in f)  # noqa: E731
    assert not has(padlock_qc.check(rows(alldna), "KOD-DNA"))
    assert has(padlock_qc.check(rows(chim), "KOD-DNA"))
    assert has(padlock_qc.check(rows(alldna), "KOD"))
    assert not has(padlock_qc.check(rows(chim), "KOD"))


def test_plates_treat_all_dna_as_dna():
    dna = _cand("rU", dna=True)
    dna.lbar_id = "Gene"
    form = plates.order_form(
        plates.layout([dna]), [dna], "p", "4 nmole Ultramer DNA Plate Oligo", "Standard Desalting"
    )
    assert form[0][11] == ""
    assert "RNA" not in plates.form_header([dna], "4 nmole Ultramer DNA Plate Oligo", 96, 100)
    assert plates.length(dna) == len(dna.full_sequence) + 1
    assert plates.cost([dna], per_dna_base=1, per_rna_base=1000, per_phos=0) == plates.length(dna)


@pytest.mark.parametrize("rn", ["rU", "rA", "rC", "rG"])
def test_anatomy_parts_join_to_idt_for_all_dna(rn):
    c = _cand(rn, dna=True)
    p = dict(parts(c))
    assert "rN" not in p
    joined = "/5Phos/" + p["5′ arm"] + p["Barcode"] + p["Anchor"] + p["3′ arm"]
    assert joined + " " + p["3′ DNA base"] == c.idt_notation


def test_design_tab_save_keeps_kod_3prime():
    preset = load_all_presets()["kod_sop_default"]
    values = {f: getattr(preset, f) for f, _, _ in PARAMS}
    assert panel_overrides(preset, values, "dna") == {"kod_3prime": "dna"}
    assert panel_overrides(preset, values, "rna") == {}
    assert panel_overrides(preset, values, None) == {}
    values["arm_length_max"] = 19
    assert panel_overrides(preset, copy.deepcopy(values), "dna") == {
        "arm_length_max": 19,
        "kod_3prime": "dna",
    }


@pytest.fixture
def anyio_backend():
    return "asyncio"


@pytest.mark.anyio
async def test_design_tab_shows_3prime_select_for_kod_expression_only(tmp_path, monkeypatch):
    from pathlib import Path

    from nicegui.testing.user_simulation import user_simulation

    monkeypatch.setenv("PADLOCK_PROJECTS", str(tmp_path))
    kod = store.new_project("Kod", {"expression": "KOD"})
    t4 = store.new_project("T4", {"expression": "T4RNL2"})
    main = Path(__file__).parent / "_gui_main.py"
    async with user_simulation(main_file=main) as user:
        await user.open(f"/project/{kod}")
        await user.should_see("3′ end")
        await user.open(f"/project/{t4}")
        await user.should_not_see("3′ end")
