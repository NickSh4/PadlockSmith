"""Protocol strategies: KOD, T4RNL2, SCRINSHOT.

Each protocol defines chemistry behavior, junction logic, and how to interpret restraints.
"""

from __future__ import annotations

from abc import ABC, abstractmethod

from core.sequence import (
    max_homopolymer,
    mRNA_base_to_rN,
)
from core.tm import arm_tm
from data.models import ANCHORS, ProbeCandidate, ProbeTarget, Protocol, RestraintsProfile

# An rN probe ligates the rN to the base after the 5'-P. KOD's bias at that pair is still being
# measured (ligation-bias v2) and nothing supported the old "purine before the rN" rule, so no
# junction is preferred or penalised until a measured table exists.
_RN_JUNCTION_UNSCORED = (
    "neutral",
    "Junction not scored: the rN–5′P ligation bias isn't measured yet",
)


def three_prime_tail(c: ProbeCandidate) -> str:
    """The 3'-terminal base as written in IDT notation: "rU" (chimeric) or "T" (all DNA).

    An all-DNA KOD probe is the same oligo with that base as DNA; rn_bases keeps the identity.
    """
    if c.rn_is_dna:
        return c.rn_bases[1:].replace("U", "T")
    return c.rn_bases


class ProtocolStrategy(ABC):
    """Base class for protocol-specific probe design logic."""

    protocol: Protocol

    @abstractmethod
    def build_rn_suffix(self, target: ProbeTarget, junction_idx: int, r: RestraintsProfile) -> str:
        """Return the rN/RNA suffix string in IDT notation."""
        ...

    @abstractmethod
    def assemble_probe(self, candidate: ProbeCandidate) -> str:
        """Assemble full probe sequence with IDT notation."""
        ...

    @abstractmethod
    def assemble_idt(self, candidate: ProbeCandidate) -> str:
        """Assemble IDT ordering notation."""
        ...

    @abstractmethod
    def validate_junction(
        self, pre_rn_base: str, post_phos_base: str, r: RestraintsProfile
    ) -> tuple[str, str]:
        """Return (category, message) for junction quality.

        For KOD/T4RNL2: pre_rn_base = arm5[-1] (last base before rN),
                        post_phos_base = arm3[0] (first base after 5'-P); not scored.
        For SCRINSHOT:  pre_rn_base = arm5[-1] (last base at 3' probe end),
                        post_phos_base = arm3[0] (first base at 5' probe end).
        """
        ...

    def score_junction(self, pre_rn_base: str, post_phos_base: str, r: RestraintsProfile) -> int:
        """Score junction: 2=preferred, 1=neutral, 0=nonpreferred."""
        cat, _ = self.validate_junction(pre_rn_base, post_phos_base, r)
        return {"preferred": 2, "neutral": 1, "nonpreferred": 0}.get(cat, 1)

    def validate_arm(self, seq: str, arm_name: str, r: RestraintsProfile) -> list[tuple[str, str]]:
        """Validate arm against restraints. Return list of (level, message)."""
        issues = []
        n = len(seq)
        if n < r.arm_length_min or n > r.arm_length_max:
            issues.append(
                ("error", f"{arm_name} length {n} outside [{r.arm_length_min}, {r.arm_length_max}]")
            )

        # GC is a whole-target filter in the designer, not a per-arm rule.

        tm = arm_tm(seq, r)
        if tm < r.tm_min or tm > r.tm_max:
            issues.append(("warning", f"{arm_name} Tm={tm:.1f}°C outside [{r.tm_min}, {r.tm_max}]"))

        hp = max_homopolymer(seq)
        if hp > r.homopolymer_max:
            issues.append(("warning", f"{arm_name} homopolymer run of {hp} > {r.homopolymer_max}"))

        return issues


class ProtocolKOD(ProtocolStrategy):
    protocol = Protocol.KOD

    def build_rn_suffix(self, target: ProbeTarget, junction_idx: int, r: RestraintsProfile) -> str:
        # Single discriminatory rN at 3' end, complement of mRNA base at junction
        if target.variant_pos is not None:
            # SNV mode: rN = complement of variant base
            mrna_base = (
                target.variant_alt or target.mrna_sequence[target.target_start + target.variant_pos]
            )
        else:
            # Gene detection: rN = complement of junction base on mRNA
            # Junction base = the mRNA base right at the 3' arm boundary
            mrna_base = target.mrna_sequence[junction_idx]
        return mRNA_base_to_rN(mrna_base)

    def assemble_probe(self, c: ProbeCandidate) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end (its 5' end is at ligation junction),
        # arm5 at 3' end before rN (its 3' end is at ligation junction)
        return c.arm3 + c.lbar_seq + anchor.sequence + c.arm5

    def assemble_idt(self, c: ProbeCandidate) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end before rN
        core = c.arm3 + c.lbar_seq + anchor.sequence + c.arm5
        return f"/5Phos/{core} {three_prime_tail(c)}"

    def validate_junction(
        self, pre_rn_base: str, post_phos_base: str, r: RestraintsProfile
    ) -> tuple[str, str]:
        return _RN_JUNCTION_UNSCORED


class ProtocolT4RNL2(ProtocolStrategy):
    """T4 RNA Ligase 2 protocol — single discriminatory rN at 3' end.

    Identical junction logic to KOD: one ribonucleotide at the ligation
    site that is the complement of the mRNA base at the junction.
    The difference from KOD is the ligase used (T4 RNA Ligase 2 instead
    of KOD1Rnl), which affects experimental but not design logic.
    """

    protocol = Protocol.T4RNL2

    def build_rn_suffix(self, target: ProbeTarget, junction_idx: int, r: RestraintsProfile) -> str:
        # Single discriminatory rN at 3' end — same as KOD
        if target.variant_pos is not None:
            mrna_base = (
                target.variant_alt or target.mrna_sequence[target.target_start + target.variant_pos]
            )
        else:
            mrna_base = target.mrna_sequence[junction_idx]
        return mRNA_base_to_rN(mrna_base)

    def assemble_probe(self, c: ProbeCandidate) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end before rN
        return c.arm3 + c.lbar_seq + anchor.sequence + c.arm5

    def assemble_idt(self, c: ProbeCandidate) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end before rN
        core = c.arm3 + c.lbar_seq + anchor.sequence + c.arm5
        return f"/5Phos/{core} {c.rn_bases}"

    def validate_junction(
        self, pre_rn_base: str, post_phos_base: str, r: RestraintsProfile
    ) -> tuple[str, str]:
        return _RN_JUNCTION_UNSCORED


class ProtocolSCRINSHOT(ProtocolStrategy):
    protocol = Protocol.SCRINSHOT

    def build_rn_suffix(self, target: ProbeTarget, junction_idx: int, r: RestraintsProfile) -> str:
        return ""  # No rN for SCRINSHOT

    def assemble_probe(self, c: ProbeCandidate) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end (SCRINSHOT: no rN)
        return c.arm3 + c.lbar_seq + anchor.sequence + c.arm5

    def assemble_idt(self, c: ProbeCandidate) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end (SCRINSHOT: no rN)
        core = c.arm3 + c.lbar_seq + anchor.sequence + c.arm5
        return f"/5Phos/{core}"

    def validate_junction(
        self, pre_ligation_base: str, post_ligation_base: str, r: RestraintsProfile
    ) -> tuple[str, str]:
        dinuc = (pre_ligation_base + post_ligation_base).upper()
        if dinuc in r.junction_preferred:
            return ("preferred", f"Junction dinucleotide {dinuc} is preferred")
        elif dinuc in r.junction_nonpreferred:
            return ("nonpreferred", f"Junction dinucleotide {dinuc} is non-preferred")
        return ("neutral", f"Junction dinucleotide {dinuc} is neutral")


PROTOCOL_STRATEGIES: dict[Protocol, ProtocolStrategy] = {
    Protocol.KOD: ProtocolKOD(),
    Protocol.T4RNL2: ProtocolT4RNL2(),
    Protocol.SCRINSHOT: ProtocolSCRINSHOT(),
}


def get_strategy(protocol: Protocol) -> ProtocolStrategy:
    return PROTOCOL_STRATEGIES[protocol]
