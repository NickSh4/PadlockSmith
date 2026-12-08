"""Probe anatomy: the IDT sequence split into parts, and how the probe sits on its target.

Pure functions. In the code `arm3` is the arm at the probe's 5'-P end and `arm5` the arm at
its 3' end; the UI labels by probe position, so "5′ arm" is `arm3` and "3′ arm" is `arm5`."""

from __future__ import annotations

from html import escape

from core.protocols import three_prime_tail
from core.sequence import reverse_complement
from data.models import ANCHORS, Protocol

PER_LINE = 50
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _anchor(c) -> str:
    return ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"]).sequence


def _unset(lbar: str) -> bool:
    return bool(lbar) and set(lbar.upper()) == {"N"}


def parts(c) -> list[tuple[str, str]]:
    """The probe 5'→3' as (label, sequence); joined it equals c.idt_notation."""
    out = [
        ("5′P", ""),
        ("5′ arm", c.arm3),
        ("Barcode", c.lbar_seq),
        ("Anchor", _anchor(c)),
        ("3′ arm", c.arm5),
    ]
    if c.protocol != Protocol.SCRINSHOT:
        out.append(("3′ DNA base" if c.rn_is_dna else "rN", three_prime_tail(c)))
    return out


def site(c) -> dict | None:
    """Where the arms bind in the stored target (which may be a window of the transcript)."""
    t = c.target.mrna_sequence.upper().replace("U", "T")
    left, right = reverse_complement(c.arm3.upper()), reverse_complement(c.arm5.upper())
    gap = 0 if c.protocol == Protocol.SCRINSHOT else 1
    n = len(left)

    def fits(j: int) -> bool:
        return (
            j >= n
            and t[j - n : j] == left
            and t[j + gap : j + gap + len(right)] == right
            and j + gap + len(right) <= len(t)
        )

    j = c.junction_pos
    if not fits(j):
        # junction_pos is the hint; a probe whose arms still sit contiguously elsewhere is found too
        j = next((i + n for i in range(len(t)) if fits(i + n)), -1)
        if j < 0:
            return None
    ref = t[j] if gap else ""
    rn = three_prime_tail(c)[-1:].upper() if gap else ""  # "U" chimeric, "T" all DNA
    return {
        "j": j,
        "left": left,
        "mid": ref,
        "right": right,
        "probe_left": c.arm3[::-1],
        "probe_mid": rn,
        "probe_right": c.arm5[::-1],
        "ref": ref,
        "pairs": (_COMP.get(rn.replace("U", "T")) == ref) if rn else None,
    }


def _span(cls: str, text: str, title: str) -> str:
    t = escape(title, quote=True)
    return f'<span class="{cls}" title="{t}" aria-label="{t}">{escape(text)}</span>'


def _cells(c) -> list[tuple[str, str, str, str]]:
    """(class, label, text, title) per part that has sequence, 5'→3'."""
    out = []
    for label, seq in parts(c):
        if label == "5′P":
            continue
        n = len(seq)
        if label in ("5′ arm", "3′ arm"):
            code = "arm3" if label == "5′ arm" else "arm5"
            out.append(("pa-arm", label, seq, f"{label} · {n} nt · code: {code}"))
        elif label == "Barcode":
            if _unset(seq):
                out.append(("pa-bc pa-unset", label, seq, f"Barcode not set · {n} N"))
            else:
                out.append(("pa-bc", label, seq, f"Barcode · {n} nt"))
        elif label == "Anchor":
            out.append(("pa-anchor", label, seq, f"Anchor {c.anchor_name} · {n} nt"))
        elif seq:
            out.append(("pa-rn", label, seq, f"{label} {seq} · 3′ end, 1 nt"))
    return out


def _bar(c) -> str:
    # one flat list of (css class, title, char) so parts can wrap across lines
    chars: list[tuple[str, str, str, bool]] = []
    for cls, _label, seq, title in _cells(c):
        if cls == "pa-rn":
            continue
        chars += [(cls, title, ch, i == 0) for i, ch in enumerate(seq)]
    rn = next((x for x in _cells(c) if x[0] == "pa-rn"), None)
    total = len(chars) + (1 if rn else 0)
    lines = []
    for start in range(0, max(total, 1), PER_LINE):
        ruler = [" "] * PER_LINE
        for n in range(start + 10, min(start + PER_LINE, total) + 1, 10):
            for k, d in enumerate(str(n)[::-1]):
                ruler[n - start - 1 - k] = d
        # fixed gutter so the ruler stays aligned on every line; only the first carries the 5′P
        row = ['<span class="pa-g">']
        if start == 0:
            row.append(_span("pa-p5", "5′P", "5′ phosphate (/5Phos/)"))
        row.append("</span>")
        run: list[str] = []
        key = None
        for cls, title, ch, first in chars[start : start + PER_LINE]:
            if key is None or (cls, title) != key[:2] or first:
                if run:
                    row.append(_span(key[0] + (" pa-b" if key[3] else ""), "".join(run), key[1]))
                run, key = [], (cls, title, ch, first)
            run.append(ch)
        if run:
            row.append(_span(key[0] + (" pa-b" if key[3] else ""), "".join(run), key[1]))
        if rn and start + PER_LINE >= total > start:
            row.append(_span("pa-rn pa-b", rn[2], rn[3]))
        lines.append(
            f'<div class="pa-ruler">   {"".join(ruler).rstrip()}</div><div>{"".join(row)}</div>'
        )
    return f'<div class="pa-bar">{"".join(lines)}</div>'


def _bound(c) -> str:
    s = site(c)
    if s is None:
        return (
            '<div class="pa-note t-amber">'
            "Binding site not found in the stored target sequence.</div>"
        )
    arm = lambda txt, side: _span("pa-arm", txt, f"{side} binds here")  # noqa: E731
    j = _span("pa-j", s["mid"], "junction") if s["mid"] else ""
    # the nick is a mark on the span right after it, so it adds no width to the aligned lines
    nk = "ligation nick"
    pj = _span("pa-j pa-nick", s["probe_mid"], nk) if s["probe_mid"] else ""
    rarm = _span(
        "pa-arm" + ("" if pj else " pa-nick"),
        s["probe_right"],
        nk if not pj else "3′ arm binds here",
    )
    top = f"5′ {arm(s['left'], '5′ arm')}{j}{arm(s['right'], '3′ arm')} 3′"
    bot = f"3′ {arm(s['probe_left'], '5′ arm')}{pj}{rarm} 5′"
    mark = " " * (3 + len(s["left"])) + "↑ nick"
    if c.junction_pos >= len(c.target.mrna_sequence):
        # the stored target is a window; junction_pos is in transcript coordinates, so no mismatch
        pos = str(c.junction_pos)
    else:
        pos = str(s["j"])
    at = f"transcript position {pos} (0-based)"
    if c.junction_pos < len(c.target.mrna_sequence) and s["j"] != c.junction_pos:
        at += f" (stored junction position {c.junction_pos})"  # show a wrong stored value
    cls = "pa-note"
    if s["pairs"] is None:
        msg = "No rN (DNA-only); the nick is between the arms."
    else:
        rn = escape(three_prime_tail(c))
        ref = escape(s["ref"])
        variant = c.target.variant_pos is not None
        if variant and s["pairs"]:
            msg = f"{rn} pairs with the reference mRNA base {ref} at {at}: wild-type allele."
        elif variant:
            msg = (
                f"{rn} does not pair with the reference mRNA base {ref} at {at}: "
                "it targets the variant allele."
            )
        elif s["pairs"]:
            msg = f"{rn} pairs with mRNA {ref} at {at}."
        else:
            cls += " t-amber"  # an expression probe must pair, so this is a real problem
            msg = f"{rn} does not pair with the mRNA base {ref} at {at}. Check this probe."
    end = (
        "the 3′ end of the 3′ arm"
        if c.protocol == Protocol.SCRINSHOT
        else "the 3′ DNA base"
        if c.rn_is_dna
        else "the rN 3′ end"
    )
    cap = (
        f"Probe drawn 3′→5′ (antiparallel): the 5′-P end of the 5′ arm and {end} meet at the nick."
    )
    return (
        '<div class="pa-label">Bound to target</div>'
        f'<div class="pa-bound"><div>{top}</div><div>{bot}</div>'
        f'<div class="t-muted">{mark}</div></div><div class="{cls}">{msg}</div>'
        f'<div class="pl-meta">{cap}</div>'
    )


def _legend(c) -> str:
    bits = ["5′P"]
    total = 0
    for label, seq in parts(c)[1:]:
        if label == "rN":
            if seq:
                bits.append("rN 1")
                total += 1
            continue
        n = len(seq)
        total += n
        name = label[:1].lower() + label[1:]  # "Barcode" -> "barcode", keeps "3′ DNA base"
        if label == "Barcode" and _unset(seq):
            bits.append(f"barcode not set ({n} N)")
        else:
            bits.append(f"{name} {n} nt")
    bits.append(f"total {total} nt")
    return f'<div class="pl-meta">{escape(" · ".join(bits))}</div>'


def anatomy_html(c) -> str:
    return f'<div class="pa">{_bar(c)}{_bound(c)}{_legend(c)}</div>'
