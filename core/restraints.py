"""Restraints management: load presets, merge overrides, validate safety rules.
Phase 2: versioning, hashing, diff support.
"""

from __future__ import annotations

import json
from pathlib import Path

from data.models import ActiveRestraints, Protocol, RestraintsProfile

PRESETS_DIR = Path(__file__).parent.parent / "presets" / "default_presets"
USER_PRESETS_DIR = Path(__file__).parent.parent / "presets" / "user_presets"


def load_all_presets() -> dict[str, RestraintsProfile]:
    """Load all preset JSONs from default + user dirs."""
    presets = {}
    for d in [PRESETS_DIR, USER_PRESETS_DIR]:
        if not d.exists():
            continue
        for f in sorted(d.glob("*.json")):
            data = json.loads(f.read_text())
            p = RestraintsProfile.from_dict(data)
            presets[p.id] = p
    return presets


def presets_for_protocol(protocol: Protocol) -> dict[str, RestraintsProfile]:
    """Return presets matching the given protocol."""
    return {k: v for k, v in load_all_presets().items() if v.protocol == protocol}


def build_active(preset: RestraintsProfile, overrides: dict | None = None) -> ActiveRestraints:
    """Build ActiveRestraints from a preset + user overrides; raises SafetyError on an unsafe override."""
    active = ActiveRestraints(base=preset.copy(), overrides=dict(overrides or {}))
    validate_safety(active, preset.protocol)
    return active


# --- SAFETY VALIDATION (non-overridable) ---

# SafetyError now lives in core.errors alongside the rest of the
# hierarchy; re-exported here so `from core.restraints import SafetyError`
# keeps working for existing callers and tests.
from core.errors import SafetyError  # noqa: E402,F401


def validate_safety(active: ActiveRestraints, protocol: Protocol):
    """Enforce non-negotiable safety rules regardless of user overrides.
    Raises SafetyError if violated.
    """
    r = active.profile

    # T4RNL2: exactly one terminating rN at 3' end.
    # phi29 polymerase stalls on ribonucleotides during RCA, so the chimeric
    # tail is locked to a single discriminatory rN — both floor and ceiling = 1.
    if protocol == Protocol.T4RNL2:
        if r.t4rnl2_rna_tail_max > 1:
            raise SafetyError(
                "T4RNL2 RNA tail max cannot exceed 1 (phi29 stalls on rN during RCA). "
                f"Got {r.t4rnl2_rna_tail_max}."
            )
        if r.t4rnl2_rna_tail_min < 1:
            raise SafetyError(
                "T4RNL2 requires a single terminating rN at 3' end. "
                f"Got min={r.t4rnl2_rna_tail_min}."
            )

    # Arm lengths must be positive and sane
    if r.arm_length_min < 10:
        raise SafetyError(f"Arm length min too short: {r.arm_length_min}. Minimum 10 nt.")
    if r.arm_length_max > 30:
        raise SafetyError(f"Arm length max too long: {r.arm_length_max}. Maximum 30 nt.")
    if r.arm_length_min > r.arm_length_max:
        raise SafetyError(f"Arm length min ({r.arm_length_min}) is above max ({r.arm_length_max}).")

    # KOD 3' end: chimeric ("rna") or all DNA ("dna"); DNA only exists for KOD
    if r.kod_3prime not in ("rna", "dna"):
        raise SafetyError(f"Unknown KOD 3' end {r.kod_3prime!r}: use 'rna' or 'dna'.")
    if r.kod_3prime == "dna" and protocol != Protocol.KOD:
        raise SafetyError("An all-DNA 3' end is only available for KOD.")

    # BLAST threshold sanity
    if r.blast_identity_threshold < 50:
        raise SafetyError("BLAST identity threshold below 50% is not meaningful.")


def check_tm_gc_satisfiable(r: RestraintsProfile) -> str | None:
    """Detect a Tm window unreachable within the GC window.

    Tm and GC are not independent: for a fixed arm length and buffer, GC
    content bounds the achievable Tm. If the highest-GC arm the profile
    permits still melts below ``tm_min`` (or the lowest-GC arm melts above
    ``tm_max``), *no* sequence can satisfy both and the designer silently
    returns nothing.

    This is exactly how the shipped SOP presets failed: they specified
    Tm 65-75 C with GC 40-60%, while Tm was computed at the library default
    of 50 mM Na+, where a 20-mer tops out near 61 C.

    Returns a human-readable explanation, or None if the windows overlap.
    """
    from core.tm import arm_tm

    n = r.arm_length_max
    if n < 2:
        return None

    def _tm_at(gc_fraction: float) -> float:
        n_gc = max(0, min(n, round(n * gc_fraction)))
        seq = ("GC" * n)[:n_gc] + ("AT" * n)[: n - n_gc]
        return arm_tm(seq, r)

    tm_at_max_gc = _tm_at(r.gc_max)
    tm_at_min_gc = _tm_at(r.gc_min)
    salt_mm = r.na_conc * 1000

    if tm_at_max_gc < r.tm_min:
        return (
            f"Tm window unreachable: at {r.gc_max * 100:.0f}% GC (the maximum "
            f"allowed) a {n}-mer melts at ~{tm_at_max_gc:.1f} C in "
            f"{salt_mm:.0f} mM Na+, below tm_min={r.tm_min} C. No sequence "
            f"can satisfy both windows. Raise gc_max, lower tm_min, or set "
            f"na_conc to match your hybridisation buffer "
            f"(2xSSC = 0.30 M)."
        )
    if tm_at_min_gc > r.tm_max:
        return (
            f"Tm window unreachable: at {r.gc_min * 100:.0f}% GC (the minimum "
            f"allowed) a {n}-mer already melts at ~{tm_at_min_gc:.1f} C in "
            f"{salt_mm:.0f} mM Na+, above tm_max={r.tm_max} C. Lower gc_min, "
            f"raise tm_max, or correct na_conc."
        )
    return None


def validate_restraints_consistency(r: RestraintsProfile) -> list[str]:
    """Return list of warnings (non-fatal) about constraint inconsistencies."""
    warnings = []
    if r.tm_min >= r.tm_max:
        warnings.append(f"Tm min ({r.tm_min}) >= Tm max ({r.tm_max})")

    unsat = check_tm_gc_satisfiable(r)
    if unsat:
        warnings.append(unsat)
    if r.gc_min >= r.gc_max:
        warnings.append(f"GC min ({r.gc_min}) >= GC max ({r.gc_max})")
    if r.arm_length_min > r.arm_length_max:
        warnings.append(f"Arm length min ({r.arm_length_min}) > max ({r.arm_length_max})")
    if r.total_probe_length_min > r.total_probe_length_max:
        warnings.append("Total probe length min > max")
    # Phase 2: scoring weights
    w = r.weights
    total_w = w.tm_balance + w.gc_content + w.junction_quality + w.specificity + w.structure
    if abs(total_w - 1.0) > 0.05:
        warnings.append(f"Scoring weights sum to {total_w:.2f}, expected ~1.0")
    return warnings


def save_user_preset(profile: RestraintsProfile):
    """Save a user-created preset to the user presets dir."""
    USER_PRESETS_DIR.mkdir(parents=True, exist_ok=True)
    path = USER_PRESETS_DIR / f"{profile.id}.json"
    path.write_text(json.dumps(profile.to_dict(), indent=2))


# --- Phase 2: Versioning & Diff ---


def bump_version(profile: RestraintsProfile) -> RestraintsProfile:
    """Return a copy with incremented version."""
    p = profile.copy()
    p.version += 1
    return p


def format_diff(diffs: dict[str, tuple]) -> str:
    """Human-readable diff string from RestraintsProfile.diff_from() output."""
    if not diffs:
        return "No differences."
    lines = []
    for field, (v1, v2) in diffs.items():
        lines.append(f"  {field}: {v1} → {v2}")
    return "\n".join(lines)


def compare_profiles(a: RestraintsProfile, b: RestraintsProfile) -> dict:
    """Compare two profiles. Returns summary dict."""
    diffs = a.diff_from(b)
    return {
        "hash_a": a.compute_hash(),
        "hash_b": b.compute_hash(),
        "identical": len(diffs) == 0,
        "num_diffs": len(diffs),
        "diffs": diffs,
        "formatted": format_diff(diffs),
    }
