"""Regression tests: every shipped preset must actually be usable.

Two real bugs motivated this file, both of which produced *silent* wrong
behaviour rather than an error:

1. Unsatisfiable constraint windows. The KOD and T4RNL2 presets specified
   Tm 65-75 C with GC 40-60% while Tm was computed at the library default
   of 50 mM Na+, where a 20-mer tops out near 61 C. No sequence could
   satisfy both, so the designer returned zero probes and the user was
   left to guess why.

2. No junction tiling. design_probes() pinned the junction to the middle
   of the designable region (tw // 2 +/- junction_shift), so on a 1300 nt
   transcript only ~7 positions were ever evaluated. Every candidate
   overlapped every other, and the non-overlap selector collapsed them to
   a single probe per region.

Together these meant a single-isoform gene such as mouse Gapdh returned
one probe, or none at all.
"""

import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from core.pipeline import run_pipeline  # noqa: E402
from core.restraints import (  # noqa: E402
    build_active,
    check_tm_gc_satisfiable,
    load_all_presets,
    validate_restraints_consistency,
)
from data.models import Protocol  # noqa: E402

PRESET_PROTOCOL = {
    "kod_sop_default": Protocol.KOD,
    "t4rnl2_sop_default": Protocol.T4RNL2,
    "scrinshot_sop_default": Protocol.SCRINSHOT,
}


@pytest.fixture(scope="module")
def transcript() -> str:
    """A deterministic ~1.3 kb transcript, comparable to mouse Gapdh."""
    rng = random.Random(1)
    return "".join(rng.choice("ACGT") for _ in range(1280))


@pytest.fixture(scope="module")
def presets():
    return load_all_presets()


# ── Constraint satisfiability ───────────────────────────────


@pytest.mark.parametrize("preset_id", sorted(PRESET_PROTOCOL))
def test_preset_tm_and_gc_windows_are_satisfiable(presets, preset_id):
    """A shipped preset must not demand a Tm its GC window cannot reach."""
    problem = check_tm_gc_satisfiable(presets[preset_id])
    assert problem is None, f"{preset_id}: {problem}"


@pytest.mark.parametrize("preset_id", sorted(PRESET_PROTOCOL))
def test_preset_has_no_consistency_warnings(presets, preset_id):
    warnings = validate_restraints_consistency(presets[preset_id])
    assert warnings == [], f"{preset_id}: {warnings}"


@pytest.mark.parametrize("preset_id", sorted(PRESET_PROTOCOL))
def test_preset_declares_buffer_conditions(presets, preset_id):
    """Tm thresholds are meaningless without the buffer they assume.

    Each preset carries its protocol's own buffer: 2x SSC + 10% formamide
    (T4RNL2), SCRINSHOT's 39 mM Na+ / 75 mM K+ / 10 mM Mg2+ + 20% formamide,
    and the KOD ligation buffer (50 mM NaCl, 10 mM MgCl2, 10% DMSO).
    """
    p = presets[preset_id]
    assert p.na_conc > 0, f"{preset_id} declares no Na+ concentration"
    assert 0.01 <= p.na_conc <= 1.0, (
        f"{preset_id} na_conc={p.na_conc} M is outside the plausible range "
        f"for a hybridisation or ligation buffer"
    )
    assert 0 <= p.mg_conc <= 0.1
    assert p.oligo_conc > 0


# ── End-to-end designability ────────────────────────────────


@pytest.mark.parametrize("preset_id", sorted(PRESET_PROTOCOL))
def test_preset_yields_probes_on_a_normal_transcript(presets, transcript, preset_id):
    """Every shipped preset must produce probes on an ordinary transcript."""
    preset = presets[preset_id]
    res = run_pipeline(
        ["Gapdh"],
        build_active(preset),
        PRESET_PROTOCOL[preset_id],
        species="Mus musculus",
        isoform_sequences={"Gapdh": {"NM_008084": transcript}},
    )
    assert res.success, f"{preset_id}: pipeline failed"
    assert res.candidates, (
        f"{preset_id} produced ZERO probes on a 1.3 kb transcript — "
        f"check that the Tm window is reachable within the GC window"
    )


@pytest.mark.parametrize("preset_id", sorted(PRESET_PROTOCOL))
def test_probe_tms_fall_inside_the_declared_window(presets, transcript, preset_id):
    """Reported Tm must honour the profile's own window and buffer."""
    preset = presets[preset_id]
    res = run_pipeline(
        ["Gapdh"],
        build_active(preset),
        PRESET_PROTOCOL[preset_id],
        species="Mus musculus",
        isoform_sequences={"Gapdh": {"NM_008084": transcript}},
    )
    for c in res.candidates:
        for label, tm in (("arm5", c.arm5_tm), ("arm3", c.arm3_tm)):
            assert preset.tm_min <= tm <= preset.tm_max, (
                f"{preset_id} {label} Tm {tm:.1f} outside {preset.tm_min}-{preset.tm_max} C"
            )


# ── Junction tiling ─────────────────────────────────────────


def test_single_isoform_gene_yields_multiple_spaced_probes(presets, transcript):
    """REGRESSION: a single-isoform gene must not collapse to one probe.

    find_consensus_regions() returns the whole transcript as one region
    when there is only one isoform. Before junction tiling existed, that
    single region produced candidates at only one locus, so mouse Gapdh
    came back with exactly one probe no matter how many good sites existed.
    """
    preset = presets["kod_sop_default"]
    res = run_pipeline(
        ["Gapdh"],
        build_active(preset),
        Protocol.KOD,
        species="Mus musculus",
        isoform_sequences={"Gapdh": {"NM_008084": transcript}},
        max_probes_per_gene=10,
    )
    assert len(res.candidates) > 1, (
        "single-isoform gene collapsed to one probe — junction tiling is "
        "not walking the designable region"
    )

    junctions = sorted(c.junction_pos for c in res.candidates)
    span = junctions[-1] - junctions[0]
    assert span > 200, (
        f"probes span only {span} nt of a {len(transcript)} nt transcript — "
        f"candidates are clustered rather than tiled: {junctions}"
    )


def test_selected_probes_do_not_overlap(presets, transcript):
    """Adjacent probes must clear both arms."""
    preset = presets["kod_sop_default"]
    res = run_pipeline(
        ["Gapdh"],
        build_active(preset),
        Protocol.KOD,
        species="Mus musculus",
        isoform_sequences={"Gapdh": {"NM_008084": transcript}},
        max_probes_per_gene=10,
    )
    junctions = sorted(c.junction_pos for c in res.candidates)
    footprint = preset.arm_length_max * 2
    for a, b in zip(junctions, junctions[1:]):
        assert b - a >= footprint, (
            f"probes at {a} and {b} are {b - a} nt apart, closer than the "
            f"{footprint} nt probe footprint"
        )


def test_probes_are_returned_in_transcript_order(presets, transcript):
    """Exported panels should read 5' to 3' along the transcript."""
    preset = presets["kod_sop_default"]
    res = run_pipeline(
        ["Gapdh"],
        build_active(preset),
        Protocol.KOD,
        species="Mus musculus",
        isoform_sequences={"Gapdh": {"NM_008084": transcript}},
        max_probes_per_gene=10,
    )
    junctions = [c.junction_pos for c in res.candidates]
    assert junctions == sorted(junctions)
