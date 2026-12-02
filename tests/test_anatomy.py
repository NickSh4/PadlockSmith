"""Probe anatomy: parts match the IDT string; the binding site is located on the target."""

import pytest

from core.protocols import get_strategy
from data.models import ProbeCandidate, ProbeTarget, Protocol
from ui_web.anatomy import anatomy_html, parts, site

TSEQ = "ACGTACGGATC"
LBAR = "ACGTACGTACGTACGTACGT"


def make(protocol, arm3="TACGT", arm5="GATCC", rn="rG", j=5, lbar=LBAR, tseq=TSEQ):
    c = ProbeCandidate(
        target=ProbeTarget("G", "T1", tseq, 0, len(tseq)),
        arm5=arm5,
        arm3=arm3,
        junction_pos=j,
        junction_shift=0,
        lbar_id="L1",
        lbar_seq=lbar,
        rn_bases="" if protocol == Protocol.SCRINSHOT else rn,
        protocol=protocol,
    )
    c.idt_notation = get_strategy(protocol).assemble_idt(c)
    return c


@pytest.mark.parametrize("protocol", list(Protocol))
def test_parts_join_to_idt(protocol):
    c = make(protocol)
    assert len(parts(c)) == (5 if protocol == Protocol.SCRINSHOT else 6)
    p = dict(parts(c))
    joined = "/5Phos/" + p["5′ arm"] + p["Barcode"] + p["Anchor"] + p["3′ arm"]
    if "rN" in p:
        joined += " " + p["rN"]
    assert joined == c.idt_notation


def test_site_kod_worked_example():
    s = site(make(Protocol.KOD))
    assert (s["left"], s["mid"], s["right"]) == ("ACGTA", "C", "GGATC")
    assert (s["probe_left"], s["probe_mid"], s["probe_right"]) == ("TGCAT", "G", "CCTAG")
    assert s["pairs"] is True


def test_site_scrinshot_worked_example():
    s = site(make(Protocol.SCRINSHOT, arm5="ATCCG"))
    assert (s["left"], s["mid"], s["right"]) == ("ACGTA", "", "CGGAT")
    assert s["probe_left"] + s["probe_right"] == "TGCAT" + "GCCTA"
    assert s["pairs"] is None


def test_unpaired_rn_reported():
    c = make(Protocol.T4RNL2, rn="rU")
    assert site(c)["pairs"] is False
    assert "does not pair" in anatomy_html(c)


def _variant(c, v=True):
    c.target.variant_pos = 5 if v else None
    return anatomy_html(c)


def test_pairing_sentence_by_probe_kind():
    # TSEQ[5] is C: rG pairs, rU does not
    html = _variant(make(Protocol.T4RNL2, rn="rU"))
    assert "does not pair with the reference mRNA base C at transcript position 5 (0-based)" in html
    assert "it targets the variant allele." in html
    html = _variant(make(Protocol.T4RNL2, rn="rG"))
    assert "pairs with the reference mRNA base C" in html and "wild-type allele." in html
    html = _variant(make(Protocol.T4RNL2, rn="rG"), False)
    assert "rG pairs with mRNA C at transcript position 5 (0-based)." in html
    html = _variant(make(Protocol.T4RNL2, rn="rU"), False)
    assert "Check this probe." in html and "pa-note t-amber" in html


def test_caption_names_the_nick_ends():
    assert "rN 3′ end meet" in anatomy_html(make(Protocol.KOD))
    assert "3′ end of the 3′ arm meet" in anatomy_html(make(Protocol.SCRINSHOT, arm5="ATCCG"))


def test_site_missing_gives_none():
    c = make(Protocol.KOD, tseq="TTTTTTTTTTT")
    assert site(c) is None
    assert "Binding site not found" in anatomy_html(c)


@pytest.mark.parametrize("protocol", list(Protocol))
def test_html_runs_for_all_protocols(protocol):
    html = anatomy_html(make(protocol, arm5="ATCCG" if protocol == Protocol.SCRINSHOT else "GATCC"))
    assert "Bound to target" in html and "total" in html


def test_html_unset_barcode_and_escaping():
    c = make(Protocol.KOD, lbar="N" * 20)
    c.anchor_name = "<b>x</b>"  # falls back to Anchor1, must never reach the page unescaped
    html = anatomy_html(c)
    assert "barcode not set (20 N)" in html and "pa-unset" in html
    assert "<b>" not in html


def test_windowed_target_reports_transcript_position_without_note():
    html = anatomy_html(make(Protocol.KOD, j=211))
    assert "at transcript position 211 (0-based)" in html and "stored junction" not in html


def test_misplaced_junction_is_shown():
    html = anatomy_html(make(Protocol.KOD, j=3))
    assert "at transcript position 5 (0-based) (stored junction position 3)." in html
