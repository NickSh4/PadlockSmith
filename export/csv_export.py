"""Export probe results to CSV/TSV (Phase 2: provenance + scoring columns) and FASTA."""

from __future__ import annotations

import csv
from pathlib import Path

from core.protocols import three_prime_tail
from data.models import ProbeCandidate

COLUMNS = [
    "gene",
    "transcript_id",
    "protocol",
    "is_control",
    "arm5_seq",
    "arm5_length",
    "arm5_tm",
    "arm5_gc",
    "arm3_seq",
    "arm3_length",
    "arm3_tm",
    "arm3_gc",
    "junction_pos",
    "junction_shift",
    "lbar_id",
    "lbar_seq",
    "anchor",
    "rn_bases",
    "full_sequence",
    "idt_notation",
    "total_length",
    # Phase 2: Scoring
    "score_total",
    "score_tm_balance",
    "score_gc",
    "score_junction",
    "score_specificity",
    "score_structure",
    # Phase 2: QC
    "qc_pass",
    "kmer_pass",
    "kmer_hits_arm5",
    "kmer_hits_arm3",
    "blast_pass",
    "hairpin_dg",
    "qc_errors",
    "qc_warnings",
    # Phase 2: Provenance
    "restraints_hash",
    "restraints_profile_id",
    "restraints_version",
    "app_version",
    "design_timestamp",
]


def _candidate_row(c: ProbeCandidate) -> list:
    prov = c.provenance
    return [
        c.target.gene_symbol,
        c.target.transcript_id,
        c.protocol.value,
        c.is_control,
        c.arm5,
        len(c.arm5),
        f"{c.arm5_tm:.1f}",
        f"{c.arm5_gc:.3f}",
        c.arm3,
        len(c.arm3),
        f"{c.arm3_tm:.1f}",
        f"{c.arm3_gc:.3f}",
        c.junction_pos,
        c.junction_shift,
        c.lbar_id,
        c.lbar_seq,
        c.anchor_name,
        three_prime_tail(c),  # "rU" chimeric, "T" all-DNA KOD
        c.full_sequence,
        c.idt_notation,
        c.total_length,
        # Scoring
        f"{c.score.total:.4f}",
        f"{c.score.tm_balance:.4f}",
        f"{c.score.gc_content:.4f}",
        f"{c.score.junction_quality:.4f}",
        f"{c.score.specificity:.4f}",
        f"{c.score.structure:.4f}",
        # QC
        c.passes_qc,
        c.qc_report.kmer_pass if c.qc_report.kmer_pass is not None else "",
        c.qc_report.kmer_hits_arm5,
        c.qc_report.kmer_hits_arm3,
        c.qc_report.blast_pass if c.qc_report.blast_pass is not None else "",
        f"{c.qc_report.hairpin_dg:.1f}" if c.qc_report.hairpin_dg else "",
        "; ".join(c.qc_errors),
        "; ".join(c.qc_warnings),
        # Provenance
        prov.restraints_hash if prov else "",
        prov.restraints_profile_id if prov else "",
        prov.restraints_version if prov else "",
        prov.app_version if prov else "",
        prov.design_timestamp if prov else "",
    ]


def export_csv(candidates: list[ProbeCandidate], path: str | Path, delimiter: str = ","):
    # Plain UTF-8, no BOM. (utf-8-sig was nice for Excel but the BOM
    # character glues itself onto the first column header for any
    # programmatic reader using the default UTF-8 codec.)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=delimiter)
        w.writerow(COLUMNS)
        for c in candidates:
            w.writerow(_candidate_row(c))


def export_tsv(candidates: list[ProbeCandidate], path: str | Path):
    export_csv(candidates, path, delimiter="\t")


def export_fasta(candidates: list[ProbeCandidate], path: str | Path):
    """One record per probe, with the 3' rN as its plain base (rG -> G) so FASTA readers see the
    probe's real sequence; the header says whether that last base is RNA ("3prime=rG") or DNA
    ("3prime=G", all-DNA KOD)."""
    with open(path, "w", encoding="utf-8") as f:
        for i, c in enumerate(candidates, 1):
            tail = three_prime_tail(c)
            note = f"|3prime={tail}" if tail else ""
            f.write(
                f">{c.target.gene_symbol}|{c.lbar_id}|{i}{note}\n{c.full_sequence}{tail[-1:]}\n"
            )
