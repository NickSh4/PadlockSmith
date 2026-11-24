"""REGRESSION: the rN must pair with the mRNA base at the ligation junction."""

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from core.pipeline import run_pipeline
from core.restraints import build_active
from core.sequence import mRNA_base_to_rN
from data.models import Protocol, RestraintsProfile


def test_rn_pairs_with_junction_base():
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(1500))
    active = build_active(
        RestraintsProfile(protocol=Protocol.KOD, tm_min=0, tm_max=100, tm_delta_max=100)
    )
    res = run_pipeline(["G"], active, Protocol.KOD, isoform_sequences={"G": {"T": seq}})
    assert res.candidates
    for c in res.candidates:
        assert c.rn_bases == mRNA_base_to_rN(seq[c.junction_pos])
