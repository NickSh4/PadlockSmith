"""Tests for restraints merging, persistence, safety, hashing, diff (Phase 2)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from core.restraints import (
    SafetyError,
    build_active,
    bump_version,
    compare_profiles,
    load_all_presets,
    validate_restraints_consistency,
)
from data.models import Protocol, RestraintsProfile, ScoringWeights


def test_default_profile_values():
    p = RestraintsProfile()
    assert p.arm_length_min == 15
    assert p.tm_min == 50.0
    assert p.gc_min == 0.30


def test_build_active_no_overrides():
    p = RestraintsProfile(id="test", tm_min=60.0)
    active = build_active(p)
    assert active.get("tm_min") == 60.0


def test_build_active_with_overrides():
    p = RestraintsProfile(id="test", tm_min=60.0, tm_max=70.0)
    active = build_active(p, {"tm_min": 55.0})
    assert active.get("tm_min") == 55.0
    assert active.get("tm_max") == 70.0
    prof = active.profile
    assert prof.tm_min == 55.0


def test_active_reset():
    p = RestraintsProfile(id="test", tm_min=60.0)
    active = build_active(p, {"tm_min": 50.0})
    assert active.get("tm_min") == 50.0
    active.reset()
    assert active.get("tm_min") == 60.0


def test_safety_t4rnl2_tail_max():
    p = RestraintsProfile(protocol=Protocol.T4RNL2, t4rnl2_rna_tail_max=2)
    with pytest.raises(SafetyError, match="cannot exceed 1"):
        build_active(p)


def test_safety_t4rnl2_tail_min():
    p = RestraintsProfile(protocol=Protocol.T4RNL2, t4rnl2_rna_tail_min=0)
    with pytest.raises(SafetyError, match="single terminating rN"):
        build_active(p)


def test_safety_arm_too_short():
    p = RestraintsProfile(arm_length_min=5)
    with pytest.raises(SafetyError, match="too short"):
        build_active(p)


def test_unsafe_overrides_are_refused():
    # REGRESSION: build_active never ran these rules, so 7-nt arms designed and "passed"
    p = load_all_presets()["t4rnl2_sop_default"]
    with pytest.raises(SafetyError, match="too short"):
        build_active(p, {"arm_length_min": 6, "arm_length_max": 8})
    with pytest.raises(SafetyError, match="above max"):
        build_active(p, {"arm_length_min": 20, "arm_length_max": 18})


def test_consistency_warnings():
    p = RestraintsProfile(tm_min=80.0, tm_max=60.0)
    warns = validate_restraints_consistency(p)
    assert any("Tm min" in w for w in warns)


def test_profile_serialization():
    p = RestraintsProfile(id="test", protocol=Protocol.SCRINSHOT, gc_min=0.50)
    d = p.to_dict()
    assert d["protocol"] == "SCRINSHOT"
    assert d["gc_min"] == 0.50
    p2 = RestraintsProfile.from_dict(d)
    assert p2.protocol == Protocol.SCRINSHOT
    assert p2.gc_min == 0.50


def test_load_presets():
    presets = load_all_presets()
    assert len(presets) >= 3
    assert "kod_sop_default" in presets
    assert "t4rnl2_sop_default" in presets
    assert "scrinshot_sop_default" in presets


# Phase 2 tests


def test_compute_hash_deterministic():
    p = RestraintsProfile(id="test", tm_min=65.0, gc_min=0.40)
    h1 = p.compute_hash()
    h2 = p.compute_hash()
    assert h1 == h2
    assert len(h1) == 64


def test_compute_hash_differs_on_change():
    p1 = RestraintsProfile(id="test", tm_min=65.0)
    p2 = RestraintsProfile(id="test", tm_min=70.0)
    assert p1.compute_hash() != p2.compute_hash()


def test_compute_hash_ignores_metadata():
    p1 = RestraintsProfile(id="a", name="Alpha", version=1)
    p2 = RestraintsProfile(id="b", name="Beta", version=2)
    assert p1.compute_hash() == p2.compute_hash()


def test_diff_from():
    p1 = RestraintsProfile(tm_min=65.0, gc_min=0.40)
    p2 = RestraintsProfile(tm_min=70.0, gc_min=0.40)
    diffs = p1.diff_from(p2)
    assert "tm_min" in diffs
    assert diffs["tm_min"] == (65.0, 70.0)
    assert "gc_min" not in diffs


def test_diff_from_identical():
    p1 = RestraintsProfile()
    p2 = RestraintsProfile()
    diffs = p1.diff_from(p2)
    assert len(diffs) == 0


def test_compare_profiles():
    p1 = RestraintsProfile(tm_min=65.0)
    p2 = RestraintsProfile(tm_min=70.0)
    cmp = compare_profiles(p1, p2)
    assert not cmp["identical"]
    assert cmp["num_diffs"] >= 1
    assert "tm_min" in cmp["formatted"]


def test_bump_version():
    p = RestraintsProfile(version=1)
    p2 = bump_version(p)
    assert p2.version == 2
    assert p.version == 1


def test_scoring_weights_in_profile():
    p = RestraintsProfile(weights=ScoringWeights(tm_balance=0.5, gc_content=0.1))
    d = p.to_dict()
    assert d["weights"]["tm_balance"] == 0.5
    p2 = RestraintsProfile.from_dict(d)
    assert p2.weights.tm_balance == 0.5
    assert p2.weights.gc_content == 0.1


def test_scoring_weights_sum_warning():
    p = RestraintsProfile(
        weights=ScoringWeights(
            tm_balance=0.5, gc_content=0.5, junction_quality=0.5, specificity=0.5, structure=0.5
        )
    )
    warns = validate_restraints_consistency(p)
    assert any("weights sum" in w.lower() for w in warns)


def test_preset_has_new_fields():
    presets = load_all_presets()
    for pid, p in presets.items():
        assert hasattr(p, "kmer_size")
        assert hasattr(p, "weights")
        assert hasattr(p, "top_n_per_gene")
        assert p.kmer_size > 0
        assert p.top_n_per_gene > 0


def test_from_dict_filters_unknown_keys():
    d = {"id": "test", "protocol": "KOD", "unknown_field": True, "future_field": 42}
    p = RestraintsProfile.from_dict(d)
    assert p.id == "test"
    assert not hasattr(p, "unknown_field")
