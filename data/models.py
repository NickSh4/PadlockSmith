"""Data models for padlock probe designer – Phase 2."""

from __future__ import annotations

import copy
import hashlib
import json
from dataclasses import asdict, dataclass, field
from enum import Enum

APP_VERSION = "1.0.0"


# ── Species Registry ────────────────────────────────────────
# Single source of truth for all species-specific data:
#   genome_build, common_name, housekeeping genes for controls.


@dataclass
class SpeciesInfo:
    """Metadata for a supported species."""

    scientific_name: str
    common_name: str
    genome_build: str
    housekeeping_genes: list[str] = field(default_factory=list)

    @property
    def display_name(self) -> str:
        return f"{self.scientific_name}  ({self.common_name})"


SPECIES_REGISTRY: dict[str, SpeciesInfo] = {
    "Homo sapiens": SpeciesInfo(
        scientific_name="Homo sapiens",
        common_name="Human",
        genome_build="GRCh38",
        housekeeping_genes=["ACTB", "GAPDH", "RPL13A", "B2M", "HPRT1"],
    ),
    "Mus musculus": SpeciesInfo(
        scientific_name="Mus musculus",
        common_name="Mouse",
        genome_build="GRCm39",
        housekeeping_genes=["Actb", "Gapdh", "Rpl13a", "B2m", "Hprt"],
    ),
    "Rattus norvegicus": SpeciesInfo(
        scientific_name="Rattus norvegicus",
        common_name="Rat",
        genome_build="mRatBN7.2",
        housekeeping_genes=["Actb", "Gapdh", "Rpl13a", "B2m", "Hprt1"],
    ),
    "Danio rerio": SpeciesInfo(
        scientific_name="Danio rerio",
        common_name="Zebrafish",
        genome_build="GRCz11",
        housekeeping_genes=["actb1", "gapdh", "rpl13a", "b2m", "hprt1"],
    ),
    "Drosophila melanogaster": SpeciesInfo(
        scientific_name="Drosophila melanogaster",
        common_name="Fruit fly",
        genome_build="BDGP6",
        housekeeping_genes=["Act5C", "Gapdh1", "RpL32", "alphaTub84B", "eEF1alpha1"],
    ),
    "Gallus gallus": SpeciesInfo(
        scientific_name="Gallus gallus",
        common_name="Chicken",
        genome_build="GRCg7b",
        housekeeping_genes=["ACTB", "GAPDH", "RPL13", "B2M", "HPRT1"],
    ),
    "Sus scrofa": SpeciesInfo(
        scientific_name="Sus scrofa",
        common_name="Pig",
        genome_build="Sscrofa11.1",
        housekeeping_genes=["ACTB", "GAPDH", "RPL13A", "B2M", "HPRT1"],
    ),
    "Macaca fascicularis": SpeciesInfo(
        scientific_name="Macaca fascicularis",
        common_name="Cynomolgus macaque",
        genome_build="Macaca_fascicularis_6.0",
        housekeeping_genes=["ACTB", "GAPDH", "RPL13A", "B2M", "HPRT1"],
    ),
    "Caenorhabditis elegans": SpeciesInfo(
        scientific_name="Caenorhabditis elegans",
        common_name="Nematode",
        genome_build="WBcel235",
        housekeeping_genes=["act-1", "gpd-2", "rpl-26", "cdc-42", "pmp-3"],
    ),
    "Xenopus laevis": SpeciesInfo(
        scientific_name="Xenopus laevis",
        common_name="African clawed frog",
        genome_build="Xenla10.1",
        housekeeping_genes=["actb.L", "gapdh.S", "rpl13a.L", "b2m.L", "hprt1.L"],
    ),
}


def get_species_names() -> list[str]:
    """Return sorted list of species scientific names from the registry."""
    return sorted(SPECIES_REGISTRY.keys())


def get_genome_build_for_species(species: str) -> str:
    """Look up genome build for a species, falling back to empty string."""
    info = SPECIES_REGISTRY.get(species)
    return info.genome_build if info else ""


def get_housekeeping_genes_for_species(species: str) -> list[str]:
    """Look up housekeeping genes for a species, falling back to empty list."""
    info = SPECIES_REGISTRY.get(species)
    return list(info.housekeeping_genes) if info else []


class Protocol(str, Enum):
    KOD = "KOD"
    T4RNL2 = "T4RNL2"
    SCRINSHOT = "SCRINSHOT"


class TranscriptSource(str, Enum):
    SEQREF = "SeqRef"
    NCBI = "NCBI_RefSeq"
    ENSEMBL = "Ensembl"
    LOCAL_FASTA = "Local_FASTA"


class IsoformPolicy(str, Enum):
    CANONICAL = "canonical"
    ALL = "all"
    LONGEST = "longest"
    SPECIFIC = "specific"


class StepStatus(str, Enum):
    NOT_STARTED = "not_started"
    IN_PROGRESS = "in_progress"
    COMPLETE = "complete"
    ERROR = "error"


# ── Scoring ──────────────────────────────────────────────────


@dataclass
class ScoringWeights:
    """User-editable weights for composite probe scoring (0-1 each)."""

    tm_balance: float = 0.30
    gc_content: float = 0.15
    junction_quality: float = 0.25
    specificity: float = 0.20
    structure: float = 0.10

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> ScoringWeights:
        known = {f.name for f in cls.__dataclass_fields__.values()}
        return cls(**{k: v for k, v in d.items() if k in known})


@dataclass
class ProbeScore:
    """Composite score breakdown for a probe candidate."""

    tm_balance: float = 0.0
    gc_content: float = 0.0
    junction_quality: float = 0.0
    specificity: float = 0.0
    structure: float = 0.0
    total: float = 0.0

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> ProbeScore:
        known = {f.name for f in cls.__dataclass_fields__.values()}
        return cls(**{k: v for k, v in d.items() if k in known})


# ── QC ───────────────────────────────────────────────────────


@dataclass
class QCResult:
    """Single QC check result."""

    check_name: str
    passed: bool
    message: str
    details: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> QCResult:
        return cls(**d)


@dataclass
class QCReport:
    """Full QC report for a probe candidate."""

    kmer_pass: bool | None = None
    kmer_hits_arm5: int = 0
    kmer_hits_arm3: int = 0
    blast_pass: bool | None = None
    blast_hits: int = 0  # off-targets of the whole site, both arms together
    hairpin_pass: bool | None = None
    hairpin_dg: float = 0.0
    results: list[QCResult] = field(default_factory=list)

    @property
    def all_pass(self) -> bool:
        if self.kmer_pass is False or self.blast_pass is False or self.hairpin_pass is False:
            return False
        return True

    def to_dict(self) -> dict:
        d = asdict(self)
        d["results"] = [r.to_dict() if isinstance(r, QCResult) else r for r in self.results]
        return d

    @classmethod
    def from_dict(cls, d: dict) -> QCReport:
        d = dict(d)
        d["results"] = [
            QCResult.from_dict(r) if isinstance(r, dict) else r for r in d.get("results", [])
        ]
        return cls(
            **{
                k: v
                for k, v in d.items()
                if k in {f.name for f in cls.__dataclass_fields__.values()}
            }
        )


# ── Provenance ───────────────────────────────────────────────


@dataclass
class ProvenanceMetadata:
    """Full audit trail for an exported probe."""

    app_version: str = APP_VERSION
    restraints_hash: str = ""
    restraints_profile_id: str = ""
    restraints_version: int = 1
    transcript_source: str = ""
    transcript_id: str = ""
    genome_build: str = ""
    blast_db_version: str = ""
    design_timestamp: str = ""
    scoring_weights_hash: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> ProvenanceMetadata:
        known = {f.name for f in cls.__dataclass_fields__.values()}
        return cls(**{k: v for k, v in d.items() if k in known})


# ── Control Probes ───────────────────────────────────────────


@dataclass
class ControlProbeConfig:
    """PNK control probe generation config."""

    enabled: bool = False
    housekeeping_genes: list[str] = field(default_factory=list)
    custom_genes: list[str] = field(default_factory=list)
    spike_in_sequences: list[str] = field(default_factory=list)
    num_per_gene: int = 2

    def get_all_genes(self, species: str = "Homo sapiens") -> list[str]:
        """Return combined custom + housekeeping genes (deduplicated).

        Housekeeping genes are sourced from the central SPECIES_REGISTRY
        unless explicitly overridden via self.housekeeping_genes.
        """
        genes = list(self.custom_genes)
        if self.housekeeping_genes:
            genes.extend(self.housekeeping_genes)
        else:
            genes.extend(get_housekeeping_genes_for_species(species))
        return list(dict.fromkeys(genes))  # deduplicate preserving order

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> ControlProbeConfig:
        d = dict(d)
        # Backward compat: remove old HOUSEKEEPING_BY_SPECIES if present in saved data
        d.pop("HOUSEKEEPING_BY_SPECIES", None)
        known = {f.name for f in cls.__dataclass_fields__.values()}
        return cls(**{k: v for k, v in d.items() if k in known})


# ── Restraints Profile (Phase 2) ─────────────────────────────


@dataclass
class RestraintsProfile:
    """Editable design constraint set. SOP values are defaults; user can override."""

    id: str = "sop_default"
    name: str = "SOP Default"
    description: str = ""
    protocol: Protocol = Protocol.KOD
    species_scope: str | None = None
    version: int = 1

    # Arm geometry
    arm_length_min: int = 15
    arm_length_max: int = 22
    arm_length_delta_max: int = 3
    target_window: int = 40

    # Junction
    junction_shift_min: int = -3
    junction_shift_max: int = 3

    # Thermodynamics (SantaLucia NN for 15-22 nt arms)
    tm_min: float = 50.0
    tm_max: float = 72.0
    tm_delta_max: float = 5.0

    # Buffer conditions used for the Tm calculation.
    #
    # These MUST match the hybridisation buffer the probes will actually be
    # used in — Tm thresholds are meaningless without them. A 20-mer at 50%
    # GC melts at ~56 C in 50 mM Na+ but ~64 C in 2xSSC (~300 mM Na+), so a
    # Tm window specified for one salt condition is unreachable in the other.
    # Previously these were undeclared and silently defaulted to 50 mM,
    # which made the SOP Tm/GC windows mutually unsatisfiable.
    na_conc: float = 0.05  # molar Na+ (0.30 ~= 2xSSC)
    mg_conc: float = 0.0  # molar Mg2+
    oligo_conc: float = 200e-9  # molar probe concentration
    k_conc: float = 0.0  # molar K+
    tris_conc: float = 0.0  # molar Tris
    formamide_pct: float = 0.0  # % v/v, lowers Tm 0.65 C per %
    dmso_pct: float = 0.0  # % v/v, lowers Tm 0.75 C per %

    # Composition
    gc_min: float = 0.30
    gc_max: float = 0.65
    homopolymer_max: int = 5

    # SCRINSHOT junction dinucleotide preferences
    junction_preferred: list[str] = field(default_factory=lambda: ["AT", "TA", "GA", "AG"])
    junction_neutral: list[str] = field(
        default_factory=lambda: ["TT", "CT", "CA", "TC", "AC", "CC", "TG", "AA"]
    )
    junction_nonpreferred: list[str] = field(default_factory=lambda: ["CG", "GT", "GG", "GC"])

    # KOD 3' end: "rna" = chimeric (3' ribonucleotide, default); "dna" = the same base as DNA.
    # Expression panels only; the variant design path ignores it.
    kod_3prime: str = "rna"

    # T4RNL2 specific (legacy — now uses single rN like KOD)
    t4rnl2_rna_tail_min: int = 1
    t4rnl2_rna_tail_max: int = 1

    # BLAST QC
    blast_identity_threshold: float = 85.0
    blast_min_aligned_length: int = 15
    # A hit is an off-target only if it covers this many nt of BOTH arms: a padlock
    # circularises only where both arms bind (whole-site BLAST, see _stage_blast_qc)
    blast_min_arm_overlap: int = 10
    blast_databases: list[str] = field(default_factory=lambda: ["refseq_mrna"])

    # Structure QC
    hairpin_dg_threshold: float = -5.0
    target_structure_dg_threshold: float = -30.0

    # Probe assembly
    lbar_length: int = 20
    backbone_length: int = 20
    total_probe_length_min: int = 70
    total_probe_length_max: int = 100

    # Phase 2: k-mer QC
    kmer_size: int = 15
    kmer_max_hits: int = 3

    # Phase 2: Scoring weights
    weights: ScoringWeights = field(default_factory=ScoringWeights)

    # Phase 2: Selection
    top_n_per_gene: int = 5
    max_candidates_per_target: int = 200

    def compute_hash(self) -> str:
        """SHA-256 hash of all design-affecting parameters (excludes id/name/description/version)."""
        d = self.to_dict()
        for key in ("id", "name", "description", "version"):
            d.pop(key, None)
        canonical = json.dumps(d, sort_keys=True, default=str)
        return hashlib.sha256(canonical.encode()).hexdigest()

    def diff_from(self, other: RestraintsProfile) -> dict[str, tuple]:
        """Return {field: (self_val, other_val)} for all differing fields."""
        diffs = {}
        d1, d2 = self.to_dict(), other.to_dict()
        all_keys = set(d1.keys()) | set(d2.keys())
        skip = {"id", "name", "description", "version"}
        for k in sorted(all_keys - skip):
            v1, v2 = d1.get(k), d2.get(k)
            if v1 != v2:
                diffs[k] = (v1, v2)
        return diffs

    def to_dict(self) -> dict:
        d = asdict(self)
        d["protocol"] = self.protocol.value
        if isinstance(d.get("weights"), dict):
            pass  # asdict already converts
        return d

    @classmethod
    def from_dict(cls, d: dict) -> RestraintsProfile:
        d = dict(d)
        if "protocol" in d:
            d["protocol"] = Protocol(d["protocol"])
        if "weights" in d and isinstance(d["weights"], dict):
            d["weights"] = ScoringWeights.from_dict(d["weights"])
        # Filter unknown keys
        known = {f.name for f in cls.__dataclass_fields__.values()}
        d = {k: v for k, v in d.items() if k in known}
        return cls(**d)

    def copy(self) -> RestraintsProfile:
        return copy.deepcopy(self)


@dataclass
class ActiveRestraints:
    """Resolved constraints = preset merged with user overrides."""

    base: RestraintsProfile
    overrides: dict = field(default_factory=dict)

    @property
    def profile(self) -> RestraintsProfile:
        p = self.base.copy()
        for k, v in self.overrides.items():
            if hasattr(p, k):
                setattr(p, k, v)
        return p

    def get(self, key: str):
        if key in self.overrides:
            return self.overrides[key]
        return getattr(self.base, key)

    def set_override(self, key: str, value):
        self.overrides[key] = value

    def reset(self):
        self.overrides.clear()

    def to_dict(self) -> dict:
        return {
            "base_id": self.base.id,
            "overrides": dict(self.overrides),
        }


# ── Fixed data ───────────────────────────────────────────────


@dataclass
class Anchor:
    name: str
    sequence: str


ANCHORS = {
    "Anchor1": Anchor("Anchor1", "TGCGTCTATTTAGTGGAGCC"),
    "AP2": Anchor("AP2/Anchor4", "CTGATTCCTTTGACTCACAT"),
}


# ── Probe Target & Candidate ────────────────────────────────


@dataclass
class ProbeTarget:
    gene_symbol: str
    transcript_id: str
    mrna_sequence: str
    target_start: int
    target_end: int
    variant_pos: int | None = None
    variant_ref: str | None = None
    variant_alt: str | None = None
    is_control: bool = False

    @property
    def target_seq(self) -> str:
        return self.mrna_sequence[self.target_start : self.target_end]


@dataclass
class ProbeCandidate:
    """A designed probe candidate."""

    target: ProbeTarget
    arm5: str
    arm3: str
    junction_pos: int
    junction_shift: int
    lbar_id: str = ""
    lbar_seq: str = ""
    anchor_name: str = "Anchor1"
    anchor_seq: str = ""
    rn_bases: str = ""
    rn_is_dna: bool = False  # all-DNA KOD probe: rn_bases keeps the base, written as DNA
    protocol: Protocol = Protocol.KOD

    # Computed
    arm5_tm: float = 0.0
    arm3_tm: float = 0.0
    arm5_gc: float = 0.0
    arm3_gc: float = 0.0
    full_sequence: str = ""
    idt_notation: str = ""
    total_length: int = 0

    # Phase 2: Scoring
    score: ProbeScore = field(default_factory=ProbeScore)

    # Phase 2: QC
    qc_report: QCReport = field(default_factory=QCReport)

    # Legacy QC (kept for backward compat)
    hairpin_dg: float | None = None
    qc_errors: list[str] = field(default_factory=list)
    qc_warnings: list[str] = field(default_factory=list)

    # Phase 2: Provenance
    provenance: ProvenanceMetadata | None = None

    @property
    def passes_qc(self) -> bool:
        return len(self.qc_errors) == 0

    @property
    def is_control(self) -> bool:
        return self.target.is_control


# ── Project ──────────────────────────────────────────────────


@dataclass
class ProjectData:
    """Full project state, serializable."""

    name: str = "Untitled Project"
    species: str = "Homo sapiens"
    transcript_source: TranscriptSource = TranscriptSource.NCBI
    isoform_policy: IsoformPolicy = IsoformPolicy.CANONICAL
    protocol: Protocol = Protocol.KOD
    restraints_profile_id: str = "kod_sop_default"
    restraints_overrides: dict = field(default_factory=dict)
    anchor_name: str = "Anchor1"
    lbar_sequences: dict = field(default_factory=dict)
    targets: list = field(default_factory=list)
    results: list = field(default_factory=list)
    strict_mode: bool = False
    local_fasta_path: str = ""

    # Phase 2
    control_config: ControlProbeConfig = field(default_factory=ControlProbeConfig)
    genome_build: str = "GRCh38"
    autosave_path: str = ""
    step_statuses: dict = field(
        default_factory=lambda: {
            "project": StepStatus.NOT_STARTED.value,
            "transcriptome": StepStatus.NOT_STARTED.value,
            "protocol": StepStatus.NOT_STARTED.value,
            "restraints": StepStatus.NOT_STARTED.value,
            "targets": StepStatus.NOT_STARTED.value,
            "run": StepStatus.NOT_STARTED.value,
            "results": StepStatus.NOT_STARTED.value,
            "export": StepStatus.NOT_STARTED.value,
        }
    )
