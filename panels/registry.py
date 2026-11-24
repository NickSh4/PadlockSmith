"""Panel registry: load cell-type signatures and build probe panels.

The registry reads category definitions and per-category YAML files from
the ``panels/`` directory tree.  The UI can query it for:

  1. All categories (icon, label, order) → render the icon bar.
  2. Cell types within a category → expand on icon click.
  3. Panel assembly → user checks cell types, registry merges markers
     and mutations into a deduplicated two-part panel ready for probe
     design (detection genes + SNV targets).

Directory layout
~~~~~~~~~~~~~~~~
panels/
  categories.yaml          ← icon/label definitions
  cell_types/
    immune.yaml            ← one file per category
    epithelial.yaml
    ...
  tissue_mutations/        ← optional mutation overlays per tissue
    esophagus.yaml
    lung.yaml
    ...
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

try:
    import yaml  # PyYAML
except ImportError:
    yaml = None  # graceful fallback: see _load_yaml


# ── Data classes ──────────────────────────────────────────────


@dataclass
class Category:
    """A top-level icon category (e.g. 'immune', 'epithelial')."""

    id: str
    icon: str
    label: str
    description: str = ""
    order: int = 99


@dataclass
class MutationTarget:
    """A single mutation to include in an SNV sub-panel."""

    gene: str
    transcript_id: str = ""  # resolved later by PanelResolver
    variant_pos: int | None = None
    variant_ref: str = ""
    variant_alt: str = ""
    cosmic_id: str = ""  # e.g. COSV99046718
    description: str = ""


@dataclass
class CellTypeSignature:
    """Marker + mutation signature for one cell type."""

    id: str
    label: str
    category: str
    species: str = "Homo sapiens"
    aliases: list[str] = field(default_factory=list)
    markers: list[str] = field(default_factory=list)  # gene symbols
    mutations: list[MutationTarget] = field(default_factory=list)


@dataclass
class PanelSpec:
    """Merged panel specification ready for the probe designer.

    Contains two parallel lists:
      detection_genes  – gene symbols for gene-detection probes
      mutation_targets – MutationTarget objects for SNV probes
    """

    detection_genes: list[str] = field(default_factory=list)
    mutation_targets: list[MutationTarget] = field(default_factory=list)
    source_cell_types: list[str] = field(default_factory=list)

    @property
    def total_genes(self) -> int:
        return len(self.detection_genes) + len({m.gene for m in self.mutation_targets})

    def summary(self) -> str:
        lines = [
            f"Panel: {len(self.detection_genes)} detection genes, "
            f"{len(self.mutation_targets)} mutation targets",
            f"Cell types: {', '.join(self.source_cell_types)}",
        ]
        return "\n".join(lines)


# ── YAML loader (handles missing PyYAML gracefully) ──────────


def _load_yaml(path: Path) -> dict:
    """Load a YAML file.  Falls back to a minimal parser if PyYAML
    is not installed (good enough for CI / quick testing)."""
    if yaml is not None:
        with open(path, encoding="utf-8") as f:
            return yaml.safe_load(f) or {}

    # Minimal fallback – only supports flat key: value
    import json

    # Try JSON first (some files may be JSON-compatible)
    text = path.read_text(encoding="utf-8")
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        raise ImportError(
            "PyYAML is required to load cell-type panels.  Install it with:  pip install pyyaml"
        )


# ── Registry ──────────────────────────────────────────────────


class PanelRegistry:
    """Central registry of cell-type categories and signatures.

    Usage
    -----
    >>> reg = PanelRegistry()                     # auto-discovers YAML files
    >>> cats = reg.categories                      # [{icon, label, ...}, ...]
    >>> cell_types = reg.cell_types_in("immune")   # [CellTypeSignature, ...]
    >>> panel = reg.build_panel(["cd4_t_cell", "fibroblast", "basal_epithelial"])
    """

    def __init__(self, panels_dir: str | Path | None = None):
        if panels_dir is None:
            panels_dir = Path(__file__).parent
        self._root = Path(panels_dir)
        self._categories: list[Category] = []
        self._cell_types: dict[str, CellTypeSignature] = {}  # id → sig
        self._by_category: dict[str, list[str]] = {}  # cat_id → [ct_id]
        self._loaded = False

    # ── Lazy loading ──────────────────────────────────────────

    def _ensure_loaded(self):
        if not self._loaded:
            self._load_categories()
            self._load_cell_types()
            self._loaded = True

    def _load_categories(self):
        cat_file = self._root / "categories.yaml"
        if not cat_file.exists():
            return
        data = _load_yaml(cat_file)
        for cid, info in data.get("categories", {}).items():
            self._categories.append(
                Category(
                    id=cid,
                    icon=info.get("icon", "📌"),
                    label=info.get("label", cid.title()),
                    description=info.get("description", ""),
                    order=info.get("order", 99),
                )
            )
        self._categories.sort(key=lambda c: c.order)

    def _load_cell_types(self):
        ct_dir = self._root / "cell_types"
        if not ct_dir.is_dir():
            return
        for fp in sorted(ct_dir.glob("*.yaml")):
            data = _load_yaml(fp)
            cat_id = data.get("category", fp.stem)
            species = data.get("species", "Homo sapiens")
            for ct_id, info in data.get("cell_types", {}).items():
                mutations = []
                for m in info.get("mutations", []):
                    if isinstance(m, dict):
                        mutations.append(
                            MutationTarget(
                                gene=m.get("gene", ""),
                                transcript_id=m.get("transcript_id", ""),
                                variant_pos=m.get("pos"),
                                variant_ref=m.get("ref", ""),
                                variant_alt=m.get("alt", ""),
                                cosmic_id=m.get("cosmic_id", ""),
                                description=m.get("description", ""),
                            )
                        )
                sig = CellTypeSignature(
                    id=ct_id,
                    label=info.get("label", ct_id.replace("_", " ").title()),
                    category=cat_id,
                    species=species,
                    aliases=info.get("aliases", []),
                    markers=info.get("markers", []),
                    mutations=mutations,
                )
                self._cell_types[ct_id] = sig
                self._by_category.setdefault(cat_id, []).append(ct_id)

    # ── Public API ────────────────────────────────────────────

    @property
    def categories(self) -> list[Category]:
        """All categories sorted by display order."""
        self._ensure_loaded()
        return list(self._categories)

    def cell_types_in(self, category_id: str) -> list[CellTypeSignature]:
        """Return all cell types belonging to *category_id*."""
        self._ensure_loaded()
        ids = self._by_category.get(category_id, [])
        return [self._cell_types[i] for i in ids if i in self._cell_types]

    def get_cell_type(self, cell_type_id: str) -> CellTypeSignature | None:
        """Look up a single cell type by its ID."""
        self._ensure_loaded()
        return self._cell_types.get(cell_type_id)

    def all_cell_types(self) -> list[CellTypeSignature]:
        """Return every registered cell type, sorted by category order then label."""
        self._ensure_loaded()
        cat_order = {c.id: c.order for c in self._categories}
        return sorted(
            self._cell_types.values(),
            key=lambda ct: (cat_order.get(ct.category, 99), ct.label),
        )

    def search(self, query: str) -> list[CellTypeSignature]:
        """Fuzzy-ish search over cell type labels, aliases, and marker genes."""
        self._ensure_loaded()
        q = query.strip().upper()
        if not q:
            return []
        results = []
        for ct in self._cell_types.values():
            if (
                q in ct.label.upper()
                or q in ct.id.upper()
                or any(q in a.upper() for a in ct.aliases)
                or any(q == g.upper() for g in ct.markers)
            ):
                results.append(ct)
        return results

    # ── Panel building ────────────────────────────────────────

    def build_panel(self, cell_type_ids: list[str]) -> PanelSpec:
        """Merge selected cell types into a deduplicated PanelSpec.

        Parameters
        ----------
        cell_type_ids : list[str]
            IDs of selected cell types (e.g. ["cd4_t_cell", "fibroblast"]).

        Returns
        -------
        PanelSpec
            Contains deduplicated detection_genes and mutation_targets.
        """
        self._ensure_loaded()

        seen_genes: set[str] = set()
        seen_mutations: set[str] = set()  # gene+pos+alt as dedup key
        det_genes: list[str] = []
        mut_targets: list[MutationTarget] = []
        source_cts: list[str] = []

        for ct_id in cell_type_ids:
            ct = self._cell_types.get(ct_id)
            if ct is None:
                continue
            source_cts.append(ct.label)

            # Detection markers
            for gene in ct.markers:
                if gene not in seen_genes:
                    seen_genes.add(gene)
                    det_genes.append(gene)

            # Mutation targets
            for mt in ct.mutations:
                key = f"{mt.gene}:{mt.variant_pos}:{mt.variant_alt}"
                if key not in seen_mutations:
                    seen_mutations.add(key)
                    mut_targets.append(mt)

        return PanelSpec(
            detection_genes=det_genes,
            mutation_targets=mut_targets,
            source_cell_types=source_cts,
        )

    # ── Tissue mutation overlay ───────────────────────────────

    def load_tissue_mutations(self, tissue_name: str) -> list[MutationTarget]:
        """Load tissue-specific mutation targets from an overlay file.

        These can be merged into a PanelSpec after cell-type selection
        to add clinically relevant SNVs for a specific tissue context.
        """
        mut_dir = self._root / "tissue_mutations"
        fp = mut_dir / f"{tissue_name}.yaml"
        if not fp.exists():
            return []
        data = _load_yaml(fp)
        mutations = []
        for m in data.get("mutations", []):
            if isinstance(m, dict):
                mutations.append(
                    MutationTarget(
                        gene=m.get("gene", ""),
                        transcript_id=m.get("transcript_id", ""),
                        variant_pos=m.get("pos"),
                        variant_ref=m.get("ref", ""),
                        variant_alt=m.get("alt", ""),
                        cosmic_id=m.get("cosmic_id", ""),
                        description=m.get("description", ""),
                    )
                )
        return mutations

    def add_mutations_to_panel(
        self, panel: PanelSpec, mutations: list[MutationTarget]
    ) -> PanelSpec:
        """Add extra mutations to an existing PanelSpec, deduplicating."""
        seen = {f"{m.gene}:{m.variant_pos}:{m.variant_alt}" for m in panel.mutation_targets}
        for mt in mutations:
            key = f"{mt.gene}:{mt.variant_pos}:{mt.variant_alt}"
            if key not in seen:
                seen.add(key)
                panel.mutation_targets.append(mt)
        return panel

    # ── Convenience ───────────────────────────────────────────

    def summary_table(self) -> str:
        """Return a human-readable summary of the registry contents."""
        self._ensure_loaded()
        lines = ["Category | Cell Types | Total Markers", "---------|------------|-------------"]
        for cat in self._categories:
            cts = self.cell_types_in(cat.id)
            n_markers = sum(len(ct.markers) for ct in cts)
            lines.append(f"{cat.icon} {cat.label} | {len(cts)} | {n_markers}")
        lines.append(f"\nTotal: {len(self._cell_types)} cell types")
        return "\n".join(lines)
