"""Probe design engine (Phase 2). Scoring-based selection, top-N, k-mer prefilter.

ALL decisions use ActiveRestraints, never fixed constants.
"""

from __future__ import annotations

import datetime

from core.protocols import get_strategy
from core.scoring import rank_candidates
from core.sequence import gc_content, max_homopolymer, mRNA_base_to_rN, reverse_complement
from core.tm import arm_tm
from data.models import (
    ANCHORS,
    APP_VERSION,
    ActiveRestraints,
    ProbeCandidate,
    ProbeTarget,
    Protocol,
    ProvenanceMetadata,
    QCReport,
    RestraintsProfile,
)
from qc.kmer import KmerIndex, update_qc_report_kmer
from qc.structure import check_hairpin

#: Sentinel so callers can pass ``top_n=None`` to mean "return every ranked
#: candidate", while the default still honours ``RestraintsProfile.top_n_per_gene``.
_USE_PROFILE_TOP_N = object()


def design_probes(
    target: ProbeTarget,
    active: ActiveRestraints,
    protocol: Protocol,
    lbar_id: str = "",
    lbar_seq: str = "N" * 20,
    anchor_name: str = "Anchor1",
    strict: bool = False,
    kmer_index: KmerIndex | None = None,
    enable_provenance: bool = False,
    tile_step: int | None = None,
    top_n=_USE_PROFILE_TOP_N,
) -> tuple[list[ProbeCandidate], dict]:
    """Design probe candidates for a single target.

    Phase 2 enhancements:
    - K-mer prefilter on arms
    - Composite scoring via ScoringWeights
    - Top-N selection per gene
    - Provenance metadata
    - Diagnostic rejection counters (Phase 3)

    Returns:
        Tuple of (candidates, diagnostics) where diagnostics is a dict
        with rejection counters: tested, fail_arm_delta, fail_gc, fail_hp,
        fail_tm_range, fail_tm_delta, passed_filters.
    """
    r = active.profile
    strategy = get_strategy(protocol)
    anchor = ANCHORS.get(anchor_name, ANCHORS["Anchor1"])

    tstart = target.target_start
    tseq = target.target_seq
    tw = len(tseq)

    has_rn_gap = protocol in (Protocol.KOD, Protocol.T4RNL2)
    gap = 1 if has_rn_gap else 0
    candidates: list[ProbeCandidate] = []
    max_candidates = r.max_candidates_per_target

    # ── Junction tiling ──────────────────────────────────────────────
    # Walk the ligation junction across the ENTIRE designable region.
    #
    # Previously the junction was pinned to `tw // 2` and only varied by
    # junction_shift (±3 nt), so on a 1300 nt transcript just ~7 positions
    # near the midpoint were ever evaluated. Every candidate therefore
    # overlapped every other one, and the downstream non-overlap selection
    # collapsed them to a single probe per region. junction_shift is a
    # fine nudge around a site, not a tiling mechanism.
    #
    # tile_step defaults to arm_length_max, which oversamples relative to
    # the probe footprint (2 * arm_length); select_non_overlapping() then
    # thins the set using the user's min_spacing.
    step = tile_step if tile_step and tile_step > 0 else max(1, r.arm_length_max)
    first_j = r.arm_length_min
    last_j = tw - gap - r.arm_length_min
    tile_positions = list(range(first_j, last_j + 1, step)) or [tw // 2]

    # Spread the candidate budget across sites so that tiling positions near
    # the 3' end are not starved by the global cap.
    per_site_cap = max(1, max_candidates // max(1, len(tile_positions)))

    # Diagnostic rejection counters
    _n_tested = 0
    _fail_gc = 0
    _fail_hp = 0
    _fail_tm_range = 0
    _fail_tm_delta = 0
    _fail_arm_delta = 0

    for base_junction in tile_positions:
        if len(candidates) >= max_candidates:
            break
        _site_count = 0

        for shift in range(r.junction_shift_min, r.junction_shift_max + 1):
            if _site_count >= per_site_cap:
                break
            jpos = base_junction + shift
            arm5_start = jpos + gap
            if jpos < r.arm_length_min or arm5_start + r.arm_length_min > tw:
                continue

            for arm3_len in range(r.arm_length_min, min(jpos, r.arm_length_max) + 1):
                if _site_count >= per_site_cap:
                    break
                avail_5 = tw - arm5_start
                for arm5_len in range(r.arm_length_min, min(avail_5, r.arm_length_max) + 1):
                    if _site_count >= per_site_cap or len(candidates) >= max_candidates:
                        break
                    _n_tested += 1

                    if abs(arm5_len - arm3_len) > r.arm_length_delta_max:
                        _fail_arm_delta += 1
                        continue

                    mrna_3prime = tseq[jpos - arm3_len : jpos]
                    mrna_5prime = tseq[arm5_start : arm5_start + arm5_len]

                    # CRITICAL: arms are COMPLEMENT of mRNA (not identical)
                    arm3 = reverse_complement(mrna_3prime)
                    arm5 = reverse_complement(mrna_5prime)

                    # Quick filters
                    gc3, gc5 = gc_content(arm3), gc_content(arm5)
                    # GC on the whole target (both arms), like the SCRINSHOT/Moldia designers
                    if not (r.gc_min <= gc_content(arm3 + arm5) <= r.gc_max):
                        _fail_gc += 1
                        continue

                    hp3, hp5 = max_homopolymer(arm3), max_homopolymer(arm5)
                    if hp3 > r.homopolymer_max or hp5 > r.homopolymer_max:
                        _fail_hp += 1
                        continue

                    # Tm under the buffer conditions declared by the profile,
                    # not library defaults — see RestraintsProfile.na_conc.
                    tm3 = arm_tm(arm3, r)
                    tm5 = arm_tm(arm5, r)
                    if not (r.tm_min <= tm3 <= r.tm_max and r.tm_min <= tm5 <= r.tm_max):
                        _fail_tm_range += 1
                        continue
                    if abs(tm3 - tm5) > r.tm_delta_max:
                        _fail_tm_delta += 1
                        continue

                    # K-mer prefilter (Phase 2)
                    qc = QCReport()
                    update_qc_report_kmer(
                        qc, arm5, arm3, target.gene_symbol, kmer_index, r.kmer_max_hits
                    )

                    # Skip if k-mer prefilter fails in strict mode
                    if strict and qc.kmer_pass is False:
                        continue

                    rn = strategy.build_rn_suffix(target, tstart + jpos, r)

                    c = ProbeCandidate(
                        target=target,
                        arm5=arm5,
                        arm3=arm3,
                        junction_pos=tstart + jpos,
                        junction_shift=shift,
                        lbar_id=lbar_id,
                        lbar_seq=lbar_seq,
                        anchor_name=anchor_name,
                        anchor_seq=anchor.sequence,
                        rn_bases=rn,
                        rn_is_dna=bool(rn) and protocol == Protocol.KOD and r.kod_3prime == "dna",
                        protocol=protocol,
                        arm5_tm=tm5,
                        arm3_tm=tm3,
                        arm5_gc=gc5,
                        arm3_gc=gc3,
                        qc_report=qc,
                    )

                    # Assemble
                    c.full_sequence = strategy.assemble_probe(c)
                    c.idt_notation = strategy.assemble_idt(c)
                    c.total_length = len(c.full_sequence) + (1 if rn else 0)

                    # Hairpin QC
                    # Per arm: on the whole ~80 nt probe the heuristic finds a stem in nearly every sequence.
                    hp_pass, hp_dg, _hp_msg = min(
                        (check_hairpin(a, r.hairpin_dg_threshold) for a in (arm3, arm5)),
                        key=lambda h: h[1],
                    )
                    c.qc_report.hairpin_pass = hp_pass
                    c.qc_report.hairpin_dg = hp_dg
                    c.hairpin_dg = hp_dg

                    # Validate
                    _validate_candidate(c, r, strategy, strict)

                    # Provenance (Phase 2)
                    if enable_provenance:
                        c.provenance = ProvenanceMetadata(
                            app_version=APP_VERSION,
                            restraints_hash=r.compute_hash(),
                            restraints_profile_id=r.id,
                            restraints_version=r.version,
                            transcript_source="",
                            transcript_id=target.transcript_id,
                            design_timestamp=datetime.datetime.now(datetime.UTC).isoformat(),
                        )

                    candidates.append(c)
                    _site_count += 1

    # Phase 3: Attach diagnostic rejection stats for logging
    _diag = {
        "tested": _n_tested,
        "fail_arm_delta": _fail_arm_delta,
        "fail_gc": _fail_gc,
        "fail_hp": _fail_hp,
        "fail_tm_range": _fail_tm_range,
        "fail_tm_delta": _fail_tm_delta,
        "passed_filters": len(candidates),
        "tile_positions": len(tile_positions),
        "tile_step": step,
    }

    # Phase 2: Score and rank.
    # Callers that do their own spacing-aware selection (the pipeline) pass
    # top_n=None so ranking does not discard spatially diverse candidates
    # before select_non_overlapping() has seen them.
    effective_top_n = r.top_n_per_gene if top_n is _USE_PROFILE_TOP_N else top_n
    candidates = rank_candidates(candidates, r, top_n=effective_top_n)

    return candidates, _diag


def _validate_candidate(c: ProbeCandidate, r: RestraintsProfile, strategy, strict: bool):
    """Run validation; populate qc_errors and qc_warnings."""
    issues_5 = strategy.validate_arm(c.arm5, "5' arm", r)
    issues_3 = strategy.validate_arm(c.arm3, "3' arm", r)

    # Junction validation: arm5[-1] is the base before rN (or 3' probe end),
    # arm3[0] is the base after 5'-P
    if c.arm5:
        jcat, jmsg = strategy.validate_junction(c.arm5[-1], c.arm3[0] if c.arm3 else "", r)
        if jcat == "nonpreferred":
            issues_3.append(("warning", jmsg))

    # Total length
    total = c.total_length
    if total < r.total_probe_length_min or total > r.total_probe_length_max:
        issues_5.append(
            (
                "warning",
                f"Total probe length {total} outside [{r.total_probe_length_min}, {r.total_probe_length_max}]",
            )
        )

    # K-mer warnings
    if c.qc_report.kmer_pass is False:
        issues_5.append(
            (
                "warning",
                f"K-mer prefilter: arm5={c.qc_report.kmer_hits_arm5}, arm3={c.qc_report.kmer_hits_arm3} off-target hits",
            )
        )

    # Hairpin warnings
    if c.qc_report.hairpin_pass is False:
        issues_5.append(
            (
                "warning",
                f"Hairpin ΔG={c.qc_report.hairpin_dg:.1f} kcal/mol (threshold {r.hairpin_dg_threshold})",
            )
        )

    for level, msg in issues_5 + issues_3:
        if level == "error" or (strict and level == "warning"):
            c.qc_errors.append(msg)
        else:
            c.qc_warnings.append(msg)


def design_variant_probes(
    mrna_seq: str,
    mrna_variant_pos: int,
    gene: str,
    transcript_id: str,
    ref_base: str,
    alt_base: str,
    active: ActiveRestraints,
    protocol: Protocol,
    probe_name_wt: str = "",
    probe_name_mut: str = "",
    generate_wt: bool = True,
    lbar_id: str = "",
    lbar_seq: str = "N" * 20,
    anchor_name: str = "Anchor1",
    kmer_index: KmerIndex | None = None,
    enable_provenance: bool = False,
    lbar_seq_wt: str | None = None,
) -> list[ProbeCandidate]:
    """Design allele-specific probes with junction locked at the variant position.

    For KOD/T4RNL2: the variant sits at the rN gap position (mRNA[jpos]).
    The arms are IDENTICAL between WT and mutant probes — only the rN
    discriminatory base differs.

    For SCRINSHOT: the variant is at the 3' terminal base of the 3' arm
    (no rN gap, so the arm itself changes).

    Args:
        mrna_seq: Full mRNA sequence
        mrna_variant_pos: 0-based position of the variant on the mRNA
        gene: Gene symbol
        transcript_id: Transcript ID
        ref_base: Reference base at variant position (on mRNA/coding strand)
        alt_base: Alternate base
        active: Design constraints
        protocol: Ligation protocol
        probe_name_wt: Name for WT probe
        probe_name_mut: Name for mutant probe
        generate_wt: Whether to also generate the WT probe
        lbar_id: L-bar identifier
        lbar_seq: L-bar sequence
        anchor_name: Anchor name
        kmer_index: K-mer index for specificity prefilter
        enable_provenance: Whether to attach provenance metadata

    Returns:
        The best-scoring mutant probe, then the best WT probe if requested.
    """
    r = active.profile
    strategy = get_strategy(protocol)
    anchor = ANCHORS.get(anchor_name, ANCHORS["Anchor1"])
    has_rn_gap = protocol in (Protocol.KOD, Protocol.T4RNL2)
    gap = 1 if has_rn_gap else 0

    # For KOD/T4RNL2: junction sits ON the variant position (rN gap = variant)
    # For SCRINSHOT: junction sits AFTER the variant (variant is last base of arm3)
    # We build a target window centred on the variant
    window_half = max(r.arm_length_max + 5, r.target_window // 2)
    t_start = max(0, mrna_variant_pos - window_half)
    t_end = min(len(mrna_seq), mrna_variant_pos + window_half + 1)
    tseq = mrna_seq[t_start:t_end]
    tw = len(tseq)

    # Variant position within the target window
    vpos_local = mrna_variant_pos - t_start

    # Locked junction position within the window
    if has_rn_gap:
        # KOD/T4RNL2: gap IS the variant base → jpos = vpos_local
        jpos = vpos_local
    else:
        # SCRINSHOT: no gap → variant is the LAST base of arm3 → jpos = vpos_local + 1
        jpos = vpos_local + 1

    arm5_start = jpos + gap

    # ── Generate candidates: vary arm lengths only (junction is locked) ──
    allele_probes = []  # (allele_label, ref_or_alt, target)

    # Build allele targets
    for allele_label, allele_base, is_wt in [
        ("mut", alt_base, False),
        ("wt", ref_base, True),
    ]:
        if is_wt and not generate_wt:
            continue

        target = ProbeTarget(
            gene_symbol=gene,
            transcript_id=transcript_id,
            mrna_sequence=mrna_seq,
            target_start=t_start,
            target_end=t_end,
            variant_pos=vpos_local,
            variant_ref=ref_base,
            variant_alt=allele_base if not is_wt else None,
            is_control=False,
        )

        name = probe_name_wt if is_wt else probe_name_mut
        allele_probes.append((allele_label, allele_base, target, name))

    all_candidates = []

    for allele_label, allele_base, target, name in allele_probes:
        candidates = []

        for arm3_len in range(r.arm_length_min, min(jpos, r.arm_length_max) + 1):
            avail_5 = tw - arm5_start
            for arm5_len in range(r.arm_length_min, min(avail_5, r.arm_length_max) + 1):
                if abs(arm5_len - arm3_len) > r.arm_length_delta_max:
                    continue

                mrna_3prime = tseq[jpos - arm3_len : jpos]
                mrna_5prime = tseq[arm5_start : arm5_start + arm5_len]

                arm3 = reverse_complement(mrna_3prime)
                arm5 = reverse_complement(mrna_5prime)

                # For SCRINSHOT: the variant base is the last base of mrna_3prime
                # so arm3's 5' end (= complement of last mRNA base) carries the variant.
                # We need to substitute the variant base into arm3.
                if not has_rn_gap:
                    # SCRINSHOT: replace the mRNA base at jpos-1 (= vpos_local) with allele_base
                    modified_3prime = mrna_3prime[:-1] + allele_base
                    arm3 = reverse_complement(modified_3prime)

                # The junction cannot move off the variant, so rule misses are warnings, not
                # rejections (arm Tm range and homopolymers are warned by validate_arm).
                gc3, gc5 = gc_content(arm3), gc_content(arm5)
                tm3, tm5 = arm_tm(arm3, r), arm_tm(arm5, r)
                rule_misses = []
                gc = gc_content(arm3 + arm5)
                if not (r.gc_min <= gc <= r.gc_max):
                    rule_misses.append(f"Target GC={gc:.2f} outside [{r.gc_min}, {r.gc_max}]")
                if abs(tm3 - tm5) > r.tm_delta_max:
                    rule_misses.append(f"Arm Tm difference {abs(tm3 - tm5):.1f} > {r.tm_delta_max}")

                # K-mer prefilter
                qc = QCReport()
                update_qc_report_kmer(
                    qc, arm5, arm3, target.gene_symbol, kmer_index, r.kmer_max_hits
                )

                # Allele-specific rN (KOD/T4RNL2); SCRINSHOT carries the allele in arm3
                rn = mRNA_base_to_rN(allele_base) if has_rn_gap else ""

                c = ProbeCandidate(
                    target=target,
                    arm5=arm5,
                    arm3=arm3,
                    junction_pos=mrna_variant_pos,
                    junction_shift=0,
                    lbar_id=name or lbar_id,
                    lbar_seq=(lbar_seq_wt or lbar_seq) if target.variant_alt is None else lbar_seq,
                    anchor_name=anchor_name,
                    anchor_seq=anchor.sequence,
                    rn_bases=rn,
                    protocol=protocol,
                    arm5_tm=tm5,
                    arm3_tm=tm3,
                    arm5_gc=gc5,
                    arm3_gc=gc3,
                    qc_report=qc,
                )

                c.full_sequence = strategy.assemble_probe(c)
                c.idt_notation = strategy.assemble_idt(c)
                c.total_length = len(c.full_sequence) + (1 if rn else 0)

                # Per arm: on the whole ~80 nt probe the heuristic finds a stem in nearly every sequence.
                hp_pass, hp_dg, hp_msg = min(
                    (check_hairpin(a, r.hairpin_dg_threshold) for a in (arm3, arm5)),
                    key=lambda h: h[1],
                )
                c.qc_report.hairpin_pass = hp_pass
                c.qc_report.hairpin_dg = hp_dg
                c.hairpin_dg = hp_dg

                _validate_candidate(c, r, strategy, False)
                c.qc_warnings.extend(rule_misses)

                if enable_provenance:
                    c.provenance = ProvenanceMetadata(
                        app_version=APP_VERSION,
                        restraints_hash=r.compute_hash(),
                        restraints_profile_id=r.id,
                        restraints_version=r.version,
                        transcript_source="",
                        transcript_id=target.transcript_id,
                        design_timestamp=datetime.datetime.now(datetime.UTC).isoformat(),
                    )

                candidates.append(c)

        # The junction is fixed, so other arm lengths are the same probe: keep the best one per allele
        candidates = rank_candidates(candidates, r, top_n=1)
        all_candidates.extend(candidates)

    return all_candidates


def _junction_score(c: ProbeCandidate, strategy, r: RestraintsProfile) -> int:
    if not c.arm3 or not c.arm5:
        return 0
    # arm5[-1] = base before rN (probe 3' end), arm3[0] = base after 5'-P
    return int(strategy.score_junction(c.arm5[-1], c.arm3[0], r))
