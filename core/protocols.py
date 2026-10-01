"""Protocol strategies: KOD, T4RNL2, SCRINSHOT.

Each protocol defines chemistry behavior, junction logic, and how to interpret restraints.
"""
from __future__ import annotations
from abc import ABC, abstractmethod
from data.models import (
    Protocol, RestraintsProfile, ProbeCandidate, ProbeTarget, ANCHORS
)
from core.sequence import (
    reverse_complement, gc_content, max_homopolymer,
    is_purine, dna_to_rna_notation, mRNA_base_to_rN
)
from core.tm import calc_tm


class ProtocolStrategy(ABC):
    """Base class for protocol-specific probe design logic."""
    protocol: Protocol

    @abstractmethod
    def build_rn_suffix(self, target: ProbeTarget, arm3_seq: str, r: RestraintsProfile) -> str:
        """Return the rN/RNA suffix string in IDT notation."""
        ...

    @abstractmethod
    def assemble_probe(self, candidate: ProbeCandidate, r: RestraintsProfile) -> str:
        """Assemble full probe sequence with IDT notation."""
        ...

    @abstractmethod
    def assemble_idt(self, candidate: ProbeCandidate, r: RestraintsProfile) -> str:
        """Assemble IDT ordering notation."""
        ...

    @abstractmethod
    def validate_junction(self, pre_rn_base: str, post_phos_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        """Return (category, message) for junction quality.

        For KOD/T4RNL2: pre_rn_base = arm5[-1] (last base before rN),
                        post_phos_base = arm3[0] (first base after 5'-P).
        For SCRINSHOT:  pre_rn_base = arm5[-1] (last base at 3' probe end),
                        post_phos_base = arm3[0] (first base at 5' probe end).
        """
        ...

    def score_junction(self, pre_rn_base: str, post_phos_base: str,
                       r: RestraintsProfile) -> int:
        """Score junction: 2=preferred, 1=neutral, 0=nonpreferred."""
        cat, _ = self.validate_junction(pre_rn_base, post_phos_base, r)
        return {"preferred": 2, "neutral": 1, "nonpreferred": 0}.get(cat, 1)

    def validate_arm(self, seq: str, arm_name: str, r: RestraintsProfile) -> list[tuple[str, str]]:
        """Validate arm against restraints. Return list of (level, message)."""
        issues = []
        n = len(seq)
        if n < r.arm_length_min or n > r.arm_length_max:
            issues.append(("error", f"{arm_name} length {n} outside [{r.arm_length_min}, {r.arm_length_max}]"))

        gc = gc_content(seq)
        if gc < r.gc_min or gc > r.gc_max:
            issues.append(("warning", f"{arm_name} GC={gc:.2f} outside [{r.gc_min}, {r.gc_max}]"))

        tm = calc_tm(seq)
        if tm < r.tm_min or tm > r.tm_max:
            issues.append(("warning", f"{arm_name} Tm={tm:.1f}°C outside [{r.tm_min}, {r.tm_max}]"))

        hp = max_homopolymer(seq)
        if hp > r.homopolymer_max:
            issues.append(("warning", f"{arm_name} homopolymer run of {hp} > {r.homopolymer_max}"))

        return issues


class ProtocolKOD(ProtocolStrategy):
    protocol = Protocol.KOD

    def build_rn_suffix(self, target: ProbeTarget, arm3_seq: str, r: RestraintsProfile) -> str:
        # Single discriminatory rN at 3' end, complement of mRNA base at junction
        if target.variant_pos is not None:
            # SNV mode: rN = complement of variant base
            mrna_base = target.variant_alt or target.mrna_sequence[target.target_start + target.variant_pos]
        else:
            # Gene detection: rN = complement of junction base on mRNA
            # Junction base = the mRNA base right at the 3' arm boundary
            junction_idx = target.target_start + (len(arm3_seq))  # approx
            if junction_idx < len(target.mrna_sequence):
                mrna_base = target.mrna_sequence[junction_idx]
            else:
                mrna_base = "A"
        return mRNA_base_to_rN(mrna_base)

    def assemble_probe(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end (its 5' end is at ligation junction),
        # arm5 at 3' end before rN (its 3' end is at ligation junction)
        return c.arm3 + c.lbar_seq + anchor.sequence + c.arm5

    def assemble_idt(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end before rN
        core = c.arm3 + c.lbar_seq + anchor.sequence + c.arm5
        return f"/5Phos/{core} {c.rn_bases}"

    def validate_junction(self, pre_rn_base: str, post_phos_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        # KOD: prefer purine at -1 position (last base before rN = arm5[-1])
        b = pre_rn_base.upper()
        if r.kod_purine_at_minus1 == "enforce":
            if not is_purine(b):
                return ("nonpreferred", f"KOD requires purine at -1, got {b}")
        elif r.kod_purine_at_minus1 == "prefer":
            if is_purine(b):
                return ("preferred", "Purine at -1 (preferred for KOD)")
            return ("neutral", f"Pyrimidine at -1 ({b}), purine preferred")
        return ("neutral", "Junction check disabled for KOD")


class ProtocolT4RNL2(ProtocolStrategy):
    """T4 RNA Ligase 2 protocol — single discriminatory rN at 3' end.

    Identical junction logic to KOD: one ribonucleotide at the ligation
    site that is the complement of the mRNA base at the junction.
    The difference from KOD is the ligase used (T4 RNA Ligase 2 instead
    of KOD polymerase), which affects experimental but not design logic.
    """
    protocol = Protocol.T4RNL2

    def build_rn_suffix(self, target: ProbeTarget, arm3_seq: str, r: RestraintsProfile) -> str:
        # Single discriminatory rN at 3' end — same as KOD
        if target.variant_pos is not None:
            mrna_base = target.variant_alt or target.mrna_sequence[target.target_start + target.variant_pos]
        else:
            junction_idx = target.target_start + len(arm3_seq)
            mrna_base = target.mrna_sequence[junction_idx] if junction_idx < len(target.mrna_sequence) else "A"
        return mRNA_base_to_rN(mrna_base)

    def assemble_probe(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end before rN
        return c.arm3 + c.lbar_seq + anchor.sequence + c.arm5

    def assemble_idt(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end before rN
        core = c.arm3 + c.lbar_seq + anchor.sequence + c.arm5
        return f"/5Phos/{core} {c.rn_bases}"

    def validate_junction(self, pre_rn_base: str, post_phos_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        # Same purine preference as KOD for junction
        b = pre_rn_base.upper()
        if is_purine(b):
            return ("preferred", "Purine at -1 (preferred)")
        return ("neutral", f"Pyrimidine at -1 ({b})")


class ProtocolSCRINSHOT(ProtocolStrategy):
    protocol = Protocol.SCRINSHOT

    def build_rn_suffix(self, target: ProbeTarget, arm3_seq: str, r: RestraintsProfile) -> str:
        return ""  # No rN for SCRINSHOT

    def assemble_probe(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end (SCRINSHOT: no rN)
        return c.arm3 + c.lbar_seq + anchor.sequence + c.arm5

    def assemble_idt(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # arm3 at 5'-P end, arm5 at 3' end (SCRINSHOT: no rN)
        core = c.arm3 + c.lbar_seq + anchor.sequence + c.arm5
        return f"/5Phos/{core}"

    def validate_junction(self, pre_ligation_base: str, post_ligation_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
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
