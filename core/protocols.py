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
    def validate_junction(self, arm3_last_base: str, arm5_first_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        """Return (category, message) for junction quality."""
        ...

    def score_junction(self, arm3_last_base: str, junction_base: str,
                       r: RestraintsProfile) -> int:
        """Score junction: 2=preferred, 1=neutral, 0=nonpreferred."""
        cat, _ = self.validate_junction(arm3_last_base, junction_base, r)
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
        return c.arm5 + c.lbar_seq + anchor.sequence + c.arm3

    def assemble_idt(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        core = c.arm5 + c.lbar_seq + anchor.sequence + c.arm3
        return f"/5Phos/{core} {c.rn_bases}"

    def validate_junction(self, arm3_last_base: str, next_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        # KOD: prefer purine at -1 position (last base of 3' arm before rN)
        b = arm3_last_base.upper()
        if r.kod_purine_at_minus1 == "enforce":
            if not is_purine(b):
                return ("nonpreferred", f"KOD requires purine at -1, got {b}")
        elif r.kod_purine_at_minus1 == "prefer":
            if is_purine(b):
                return ("preferred", "Purine at -1 (preferred for KOD)")
            return ("neutral", f"Pyrimidine at -1 ({b}), purine preferred")
        return ("neutral", "Junction check disabled for KOD")


class ProtocolT4RNL2(ProtocolStrategy):
    protocol = Protocol.T4RNL2

    def build_rn_suffix(self, target: ProbeTarget, arm3_seq: str, r: RestraintsProfile) -> str:
        # Last 2-3 bases of 3' arm become RNA + discriminatory rN
        # The rn_bases field stores the full chimeric tail in IDT notation
        tail_len = r.t4rnl2_rna_tail_max  # use max (2 or 3)
        # Chimeric: last (tail_len - 1) bases of arm become RNA + 1 discrim rN
        if target.variant_pos is not None:
            mrna_base = target.variant_alt or target.mrna_sequence[target.target_start + target.variant_pos]
        else:
            junction_idx = target.target_start + len(arm3_seq)
            mrna_base = target.mrna_sequence[junction_idx] if junction_idx < len(target.mrna_sequence) else "A"
        discrim = mRNA_base_to_rN(mrna_base)
        # The chimeric notation includes RNA-ified arm bases + discrim
        arm_rna_count = min(tail_len - 1, len(arm3_seq))
        return f"{arm_rna_count}:{discrim}"  # encode as arm_rna_count:discrim_rN

    def assemble_probe(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        return c.arm5 + c.lbar_seq + anchor.sequence + c.arm3

    def assemble_idt(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        # Parse rn_bases format "arm_rna_count:discrim_rN"
        parts = c.rn_bases.split(":")
        arm_rna_count = int(parts[0]) if len(parts) == 2 else 2
        discrim = parts[1] if len(parts) == 2 else "rN"

        arm3_dna = c.arm3[:-arm_rna_count] if arm_rna_count > 0 else c.arm3
        arm3_rna = dna_to_rna_notation(c.arm3[-arm_rna_count:], arm_rna_count) if arm_rna_count > 0 else ""

        core = c.arm5 + c.lbar_seq + anchor.sequence + arm3_dna + arm3_rna
        return f"/5Phos/{core} {discrim}"

    def validate_junction(self, arm3_last_base: str, next_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        # Same purine preference as KOD for junction
        b = arm3_last_base.upper()
        if is_purine(b):
            return ("preferred", "Purine at -1 (preferred)")
        return ("neutral", f"Pyrimidine at -1 ({b})")


class ProtocolSCRINSHOT(ProtocolStrategy):
    protocol = Protocol.SCRINSHOT

    def build_rn_suffix(self, target: ProbeTarget, arm3_seq: str, r: RestraintsProfile) -> str:
        return ""  # No rN for SCRINSHOT

    def assemble_probe(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        return c.arm5 + c.lbar_seq + anchor.sequence + c.arm3

    def assemble_idt(self, c: ProbeCandidate, r: RestraintsProfile) -> str:
        anchor = ANCHORS.get(c.anchor_name, ANCHORS["Anchor1"])
        core = c.arm5 + c.lbar_seq + anchor.sequence + c.arm3
        return f"/5Phos/{core}"

    def validate_junction(self, arm3_last_base: str, arm5_first_base: str,
                          r: RestraintsProfile) -> tuple[str, str]:
        dinuc = (arm3_last_base + arm5_first_base).upper()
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
