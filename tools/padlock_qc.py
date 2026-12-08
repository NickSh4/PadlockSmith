"""Padlock probe pre-order QC.

Standalone validator — mirrors the `padlock-probe-qc` skill. Checks an
ordered probe list for the errors that waste a synthesis order:
wrong arm orientation, wrong rN chemistry, missing 5' phosphate,
barcode collisions, and thermodynamic excursions.

Usage:
    python tools/padlock_qc.py probes.csv --protocol KOD
    python tools/padlock_qc.py probes.csv --protocol KOD --target-fasta target.fa
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from collections import Counter, defaultdict

COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def gc(s: str) -> float:
    s = s.upper()
    return (s.count("G") + s.count("C")) / len(s) if s else 0.0


def max_homopolymer(s: str) -> int:
    if not s:
        return 0
    best = run = 1
    for a, b in zip(s, s[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best


# SantaLucia 1998 nearest-neighbour: dH (kcal/mol), dS (cal/mol*K)
NN = {
    "AA": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "AC": (-8.4, -22.4),
    "AG": (-7.8, -21.0),
    "TA": (-7.2, -21.3),
    "TT": (-7.9, -22.2),
    "TC": (-8.2, -22.2),
    "TG": (-8.5, -22.7),
    "CA": (-8.5, -22.7),
    "CT": (-7.8, -21.0),
    "CC": (-8.0, -19.9),
    "CG": (-10.6, -27.2),
    "GA": (-8.2, -22.2),
    "GT": (-8.4, -22.4),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
}


def tm(seq: str, na: float = 0.05, oligo: float = 200e-9) -> float:
    """Nearest-neighbour Tm in °C. Returns nan for unusable input."""
    s = seq.upper().replace("U", "T")
    if len(s) < 2 or set(s) - set("ACGT"):
        return float("nan")
    dh = ds = 0.0
    for i in range(len(s) - 1):
        pair = NN.get(s[i : i + 2])
        if not pair:
            return float("nan")
        dh += pair[0]
        ds += pair[1]
    dh += 0.1 if s[0] in "GC" else 2.3
    ds += -2.8 if s[0] in "GC" else 4.1
    dh += 0.1 if s[-1] in "GC" else 2.3
    ds += -2.8 if s[-1] in "GC" else 4.1
    ds += 0.368 * (len(s) - 1) * math.log(na)
    return (dh * 1000) / (ds + 1.987 * math.log(oligo / 4)) - 273.15


SPECS = {
    "KOD": dict(rn=1, tm=(65, 75), gc=(0.40, 0.60), arm=(15, 20), hp=5, total=(75, 100)),
    "KOD-DNA": dict(rn=0, tm=(65, 75), gc=(0.40, 0.60), arm=(15, 20), hp=5, total=(75, 100)),
    "T4RNL2": dict(rn=1, tm=(60, 70), gc=(0.40, 0.60), arm=(15, 20), hp=5, total=(75, 100)),
    "SCRINSHOT": dict(rn=0, tm=(65, 75), gc=(0.50, 0.65), arm=(15, 25), hp=3, total=(70, 90)),
}
PREFERRED = {"AT", "TA", "GA", "AG"}
NONPREFERRED = {"CG", "GT", "GG", "GC"}


def count_rn(idt: str) -> int:
    """Count ribonucleotides in IDT notation (rA/rC/rG/rU)."""
    if not idt:
        return 0
    return len(re.findall(r"r[ACGUacgu]", idt))


def check(probes, protocol, targets=None, spec=None):
    """Validate probes. Returns [(severity, name, message), ...].

    spec overrides the built-in SPECS[protocol] limits (the app passes the panel's own preset).
    """
    spec = spec or SPECS[protocol]
    findings = []

    def add(sev, name, msg):
        findings.append((sev, name, msg))

    seen_seq, seen_bc = defaultdict(list), defaultdict(list)

    for p in probes:
        name = p.get("name") or p.get("gene") or "?"
        a5 = (p.get("arm5") or "").upper()
        a3 = (p.get("arm3") or "").upper()

        # alphabet
        for lbl, arm in (("arm5", a5), ("arm3", a3)):
            bad = set(arm) - set("ACGT")
            if arm and bad:
                add("BLOCKER", name, f"{lbl} contains non-ACGT: {sorted(bad)}")

        # 5' phosphate
        idt = p.get("idt") or p.get("sequence") or ""
        if idt and "5phos" not in idt.lower().replace("/", ""):
            add("BLOCKER", name, "no /5Phos/ - padlock cannot ligate without a 5' phosphate")

        # ribonucleotide count
        n_rn = count_rn(idt) if idt else p.get("rn_count")
        if n_rn is not None and n_rn != spec["rn"]:
            add(
                "BLOCKER",
                name,
                f"{n_rn} ribonucleotide(s); {protocol} requires exactly {spec['rn']}"
                + (" (phi29 stalls on RNA during RCA)" if n_rn > spec["rn"] else ""),
            )

        # orientation vs target mRNA
        if targets:
            key = p.get("transcript_id") or p.get("gene")
            mrna = (targets.get(key) or "").upper()
            if mrna:
                for lbl, arm in (("arm5", a5), ("arm3", a3)):
                    if not arm:
                        continue
                    if arm in mrna:
                        add(
                            "BLOCKER",
                            name,
                            f"{lbl} is IDENTICAL to the mRNA - arms must be the "
                            f"REVERSE COMPLEMENT; this probe will never ligate",
                        )
                    elif rc(arm) in mrna:
                        pass
                    else:
                        add(
                            "WARNING",
                            name,
                            f"{lbl} matches the target in neither orientation "
                            f"(wrong transcript, or spanning a junction?)",
                        )

        # thermodynamics
        t5, t3 = tm(a5), tm(a3)
        for lbl, t in (("arm5", t5), ("arm3", t3)):
            if math.isnan(t):
                continue
            lo, hi = spec["tm"]
            if not (lo <= t <= hi):
                add("WARNING", name, f"{lbl} Tm {t:.1f}C outside {lo}-{hi}C")
        if not (math.isnan(t5) or math.isnan(t3)):
            d = abs(t5 - t3)
            if d > spec.get("dtm", 3.0):
                add("WARNING", name, f"dTm {d:.1f}C between arms (>{spec.get('dtm', 3.0):g}C)")

        # composition
        for lbl, arm in (("arm5", a5), ("arm3", a3)):
            if not arm:
                continue
            g = gc(arm)
            lo, hi = spec["gc"]
            if not (lo <= g <= hi):
                add(
                    "WARNING",
                    name,
                    f"{lbl} GC {g * 100:.0f}% outside {lo * 100:.0f}-{hi * 100:.0f}%",
                )
            hp = max_homopolymer(arm)
            if hp > spec["hp"]:
                add("WARNING", name, f"{lbl} homopolymer run of {hp} (max {spec['hp']})")
            alo, ahi = spec["arm"]
            if not (alo <= len(arm) <= ahi):
                add("WARNING", name, f"{lbl} length {len(arm)} outside {alo}-{ahi} nt")

        # total length
        total = p.get("total") or (len(a5) + len(a3) if a5 and a3 else None)
        if total:
            lo, hi = spec["total"]
            if not (lo <= total <= hi):
                add("INFO", name, f"total length {total} outside {lo}-{hi} nt")

        # SCRINSHOT junction dinucleotide
        if protocol == "SCRINSHOT" and a3 and a5:
            dinuc = (a5[-1] + a3[0]).upper()  # probe 3' end, then 5'-P end — as the designer checks
            if dinuc in NONPREFERRED:
                add("WARNING", name, f"junction dinucleotide {dinuc} is non-preferred for SplintR")

        if a5 or a3:
            # identical arms with a different rN (WT vs MUT allele probes) are not duplicates
            seen_seq[(a5, a3, idt.replace(" ", "").upper())].append(name)
        bc = p.get("barcode")
        if bc:
            seen_bc[bc].append(name)

    # duplicates / collisions
    for _key, names in seen_seq.items():
        if len(names) > 1:
            add("BLOCKER", ", ".join(names), f"duplicate probe sequence ({len(names)} copies)")
    for bc, names in seen_bc.items():
        if len(set(names)) > 1:
            add(
                "BLOCKER",
                ", ".join(sorted(set(names))),
                f"barcode collision on '{bc}' - signals will be indistinguishable",
            )

    return findings


def _load(path):
    import pandas as pd

    if path.lower().endswith((".xlsx", ".xls")):
        df = pd.read_excel(path)
    else:
        df = pd.read_csv(path, sep=None, engine="python")
    df.columns = [str(c).strip().lower() for c in df.columns]

    def col(*names):
        for n in names:
            if n in df.columns:
                return n
        return None

    c = dict(
        gene=col("gene", "gene_symbol", "target", "symbol"),
        arm5=col("arm5", "arm5_seq", "5_arm", "arm_5", "left_arm"),
        arm3=col("arm3", "arm3_seq", "3_arm", "arm_3", "right_arm"),
        name=col("name", "probe_name", "id"),
        idt=col("idt_notation", "sequence", "full_sequence", "probe_seq"),
        barcode=col("lbar_id", "lbar_seq", "barcode", "lbar"),
        tid=col("transcript_id", "accession", "refseq"),
        total=col("total_length", "length"),
    )
    probes = []
    for _, r in df.iterrows():
        probes.append(
            {
                "gene": r[c["gene"]] if c["gene"] else None,
                "arm5": str(r[c["arm5"]]) if c["arm5"] else "",
                "arm3": str(r[c["arm3"]]) if c["arm3"] else "",
                "name": str(r[c["name"]]) if c["name"] else None,
                "idt": str(r[c["idt"]]) if c["idt"] else "",
                "barcode": r[c["barcode"]] if c["barcode"] else None,
                "transcript_id": r[c["tid"]] if c["tid"] else None,
                "total": (
                    int(r[c["total"]]) if c["total"] and str(r[c["total"]]).isdigit() else None
                ),
            }
        )
    return probes


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", help="probe CSV/TSV/XLSX")
    ap.add_argument("--protocol", required=True, choices=list(SPECS))
    ap.add_argument(
        "--target-fasta", default=None, help="target mRNA FASTA, enables the orientation check"
    )
    args = ap.parse_args()

    probes = _load(args.path)

    targets = None
    if args.target_fasta:
        seq = "".join(line.strip() for line in open(args.target_fasta) if not line.startswith(">"))
        # Single-sequence mode: check every probe against this target.
        targets = {}
        for p in probes:
            key = p.get("transcript_id") or p.get("gene") or p.get("name")
            targets[key] = seq
            p["transcript_id"] = key

    findings = check(probes, args.protocol, targets)
    order = {"BLOCKER": 0, "WARNING": 1, "INFO": 2}
    findings.sort(key=lambda f: order[f[0]])
    counts = Counter(f[0] for f in findings)

    print(f"{len(probes)} probes checked against {args.protocol}")
    if targets is None:
        print("  NOTE: no target supplied - ARM ORIENTATION NOT VERIFIED")
    print(f"  BLOCKER {counts['BLOCKER']}   WARNING {counts['WARNING']}   INFO {counts['INFO']}\n")
    for sev, name, msg in findings:
        print(f"[{sev:<7}] {name}: {msg}")
    if counts["BLOCKER"]:
        print("\nDO NOT ORDER - resolve blockers first.")
    elif counts["WARNING"]:
        print("\nOrderable, but review warnings.")
    else:
        print("\nClean.")
    sys.exit(1 if counts["BLOCKER"] else 0)


if __name__ == "__main__":
    main()
