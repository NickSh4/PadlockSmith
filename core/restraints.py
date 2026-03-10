"""Restraints management: load presets, merge overrides, validate safety rules.
Phase 2: versioning, hashing, diff support.
"""
from __future__ import annotations
import json
from pathlib import Path
from data.models import RestraintsProfile, ActiveRestraints, Protocol, ScoringWeights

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
    """Build ActiveRestraints from a preset + user overrides."""
    return ActiveRestraints(base=preset.copy(), overrides=dict(overrides or {}))


# --- SAFETY VALIDATION (non-overridable) ---

class SafetyError(Exception):
    pass


def validate_safety(active: ActiveRestraints, protocol: Protocol):
    """Enforce non-negotiable safety rules regardless of user overrides.
    Raises SafetyError if violated.
    """
    r = active.profile

    # T4RNL2: RNA tail <=3 for phi29 compatibility
    if protocol == Protocol.T4RNL2:
        if r.t4rnl2_rna_tail_max > 3:
            raise SafetyError(
                "T4RNL2 RNA tail max cannot exceed 3 (phi29 compatibility). "
                f"Got {r.t4rnl2_rna_tail_max}."
            )
        if r.t4rnl2_rna_tail_min < 2:
            raise SafetyError(
                "T4RNL2 requires at least 2 ribonucleotides at 3' end. "
                f"Got min={r.t4rnl2_rna_tail_min}."
            )

    # Arm lengths must be positive and sane
    if r.arm_length_min < 10:
        raise SafetyError(f"Arm length min too short: {r.arm_length_min}. Minimum 10 nt.")
    if r.arm_length_max > 30:
        raise SafetyError(f"Arm length max too long: {r.arm_length_max}. Maximum 30 nt.")

    # BLAST threshold sanity
    if r.blast_identity_threshold < 50:
        raise SafetyError("BLAST identity threshold below 50% is not meaningful.")


def validate_restraints_consistency(r: RestraintsProfile) -> list[str]:
    """Return list of warnings (non-fatal) about constraint inconsistencies."""
    warnings = []
    if r.tm_min >= r.tm_max:
        warnings.append(f"Tm min ({r.tm_min}) >= Tm max ({r.tm_max})")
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
