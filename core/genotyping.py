"""Species genotyping panels: two probes per site that differ only in the 3' rN.

A site is a position where the two species' orthologous transcripts differ by exactly one
substitution, and both full probe arms around it are identical with no indel nearby. The
species-A probe and the species-B probe then share their arms and differ only in the rN at
the ligation junction, so the ligase (KOD) is what tells the species apart.

Every gene is kept: sites that break a preset rule are flagged and ranked last, never dropped.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio.Align import PairwiseAligner

from core.designer import design_variant_probes
from data.models import ActiveRestraints, ProbeCandidate, Protocol

GENOTYPING_PROTOCOLS = (Protocol.KOD,)  # cDNA-ISS (RT step) will join once its SOP is in

# rN (complement of the own-species base) facing the other species' base: G·U and U·G wobble
# pairs ligate almost as well as matches, so such a site barely discriminates.
_WOBBLE = {("rG", "T"), ("rG", "U"), ("rU", "G")}


@dataclass
class Site:
    pos: int  # 0-based position in species A's transcript (the base the rN pairs with)
    base_a: str
    base_b: str


@dataclass
class GeneResult:
    gene: str
    identity: float = 0.0  # % identical over aligned columns
    sites_found: int = 0
    pairs: list[tuple[ProbeCandidate, ProbeCandidate]] = field(default_factory=list)
    note: str = ""


def find_sites(seq_a: str, seq_b: str, arm: int, pad: int = 5) -> tuple[list[Site], float]:
    """Single-base differences flanked by `arm` identical nt on both sides and no indel within `pad`."""
    a, b = seq_a.upper().replace("U", "T"), seq_b.upper().replace("U", "T")
    aligner = PairwiseAligner(
        mode="global", match_score=2, mismatch_score=-3, open_gap_score=-8, extend_gap_score=-1
    )
    aln = aligner.align(a, b)[0]
    sites, matches, columns = [], 0, 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):  # gap-free blocks
        block_a, block_b = a[a0:a1], b[b0:b1]
        mism = [i for i in range(len(block_a)) if block_a[i] != block_b[i]]
        columns += len(block_a)
        matches += len(block_a) - len(mism)
        for i in mism:
            lo, hi = i - arm, i + arm
            if lo - pad < 0 or hi + pad >= len(block_a):
                continue  # too close to an indel or a transcript end
            if any(lo <= j <= hi for j in mism if j != i):
                continue  # a second difference inside the arms
            if block_a[i] in "ACGT" and block_b[i] in "ACGT":
                sites.append(Site(a0 + i, block_a[i], block_b[i]))
    identity = 100.0 * matches / columns if columns else 0.0
    return sites, identity


def _rank(pair: tuple[ProbeCandidate, ProbeCandidate]) -> tuple:
    a = pair[0]
    return (len(a.qc_errors), len(a.qc_warnings), -(a.score.total if a.score else 0.0))


def design_gene(
    gene: str,
    tx_a: str,
    mrna_a: str,
    mrna_b: str,
    active: ActiveRestraints,
    name_a: str,
    name_b: str,
    lbar_a: str,
    lbar_b: str,
    sites_per_gene: int = 3,
    kmer_index=None,
) -> GeneResult:
    """Design up to `sites_per_gene` A/B probe pairs for one ortholog pair."""
    r = active.profile
    sites, identity = find_sites(mrna_a, mrna_b, r.arm_length_max)
    res = GeneResult(gene, round(identity, 1), len(sites))
    if not sites:
        res.note = (
            f"No site where the species differ by one base with {r.arm_length_max} nt "
            f"identical on both sides ({identity:.1f}% identical)"
        )
        return res

    pairs = []
    for s in sites:
        # species A plays "WT" (ref), species B plays "MUT" (alt): same window, same arms
        probes = design_variant_probes(
            mrna_a,
            s.pos,
            gene,
            tx_a,
            s.base_a,
            s.base_b,
            active,
            Protocol.KOD,
            probe_name_wt=name_a,
            probe_name_mut=name_b,
            generate_wt=True,
            lbar_seq=lbar_b,
            lbar_seq_wt=lbar_a,
            kmer_index=kmer_index,
        )
        by_arms: dict[tuple[str, str], dict[str, ProbeCandidate]] = {}
        for c in probes:
            by_arms.setdefault((c.arm3, c.arm5), {})["b" if c.target.variant_alt else "a"] = c
        both = [(d["a"], d["b"]) for d in by_arms.values() if "a" in d and "b" in d]
        if not both:
            continue
        pa, pb = min(both, key=_rank)
        for own, other_base in ((pa, s.base_b), (pb, s.base_a)):
            if (own.rn_bases, other_base) in _WOBBLE:
                own.qc_warnings.append(
                    f"{own.rn_bases} faces {other_base} in the other species: wobble pair, weak discrimination"
                )
        pairs.append((pa, pb))

    # Best first; keep sites at least one probe footprint apart.
    spacing = 2 * r.arm_length_max + 1
    for pair in sorted(pairs, key=_rank):
        if len(res.pairs) >= sites_per_gene:
            break
        if all(abs(pair[0].junction_pos - q[0].junction_pos) >= spacing for q in res.pairs):
            res.pairs.append(pair)
    res.pairs.sort(key=lambda p: p[0].junction_pos)
    flagged = sum(1 for p in res.pairs if p[0].qc_warnings or p[1].qc_warnings)
    if not res.pairs:
        res.note = f"{len(sites)} site(s) found, none could be designed"
    elif flagged:
        res.note = (
            f"{flagged} of {len(res.pairs)} site(s) break a preset rule (flagged, ranked last)"
        )
    return res


def run_genotyping(
    genes: list[str],
    active: ActiveRestraints,
    species_a: str,
    species_b: str,
    transcript_source: str,
    fasta_a: str = "",
    fasta_b: str = "",
    lbar_map: dict[str, str] | None = None,
    sites_per_gene: int = 3,
    on_progress=None,
    cancel_event=None,
):
    """Fetch both species, design every gene. Returns (candidates, notes, not_found, failed).

    notes: {gene: text} for every gene with fewer pairs than asked, so no gene disappears silently.
    shortcut: orthologs are matched by gene symbol and the first transcript of each species is used;
    add Ensembl homology lookup / isoform consensus if symbols differ or isoforms matter.
    """
    from core.pipeline import fetch_sequences_for_genes
    from qc.kmer import KmerIndex

    log = on_progress or (lambda _m: None)
    lbar_map = lbar_map or {}
    name = {sp: species_label(sp) for sp in (species_a, species_b)}
    fetched = {}
    for sp, fasta in ((species_a, fasta_a), (species_b, fasta_b or fasta_a)):
        log(f"Fetching {len(genes)} gene(s) for {sp}")
        fetched[sp] = fetch_sequences_for_genes(
            genes, sp, transcript_source, fasta, on_progress=log, cancel_event=cancel_event
        )
    a_seqs, b_seqs = fetched[species_a].sequences, fetched[species_b].sequences
    failed = {**fetched[species_a].failed, **fetched[species_b].failed}

    kmer = KmerIndex(k=active.get("kmer_size"))
    for seqs in (a_seqs, b_seqs):
        for gene, isoforms in seqs.items():
            for s in isoforms.values():
                kmer.add_sequence(gene, s)  # both species under one label: orthologs are on-target

    n_lbar = "N" * active.get("lbar_length")
    candidates, notes, not_found = [], {}, []
    for gene in genes:
        if cancel_event is not None and cancel_event.is_set():
            break
        missing = [
            sp for sp, seqs in ((species_a, a_seqs), (species_b, b_seqs)) if gene not in seqs
        ]
        if missing:
            if gene not in failed:
                not_found.append(gene)
            notes[gene] = f"No transcript in {', '.join(missing)}"
            continue
        tx_a, mrna_a = next(iter(a_seqs[gene].items()))
        mrna_b = next(iter(b_seqs[gene].values()))
        res = design_gene(
            gene,
            tx_a,
            mrna_a,
            mrna_b,
            active,
            name[species_a],
            name[species_b],
            lbar_map.get(name[species_a], n_lbar),
            lbar_map.get(name[species_b], n_lbar),
            sites_per_gene=sites_per_gene,
            kmer_index=kmer,
        )
        log(
            f"{gene}: {res.identity}% identical, {res.sites_found} site(s), {len(res.pairs)} pair(s)"
        )
        for pa, pb in res.pairs:
            candidates += [pa, pb]
        if res.note or len(res.pairs) < sites_per_gene:
            notes[gene] = res.note or f"Only {len(res.pairs)} of {sites_per_gene} sites found"
    return candidates, notes, not_found, failed


def species_label(species: str) -> str:
    """Short lowercase name used as probe name and barcode key: 'mouse', 'rat', or the binomial."""
    from data.models import SPECIES_REGISTRY

    info = SPECIES_REGISTRY.get(species)
    return info.common_name.lower() if info else species
