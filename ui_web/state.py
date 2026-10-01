"""Module-level singleton holding shared session state for the web UI.

This is a single-user desktop tool — no multi-tenant concerns — so a
plain module-level dataclass is the simplest fit. Pages read/write
through `state` and re-render after mutations.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Any, Optional

from data.models import ProjectData


@dataclass
class WebAppState:
    """Singleton holding everything the web UI needs across pages."""
    project: ProjectData = field(default_factory=ProjectData)
    gene_sequences: dict[str, dict[str, str]] = field(default_factory=dict)
    pipeline_result: Any = None        # PipelineResult, lazy-typed to avoid circular import
    log_lines: list[str] = field(default_factory=list)
    is_running: bool = False
    step_status: dict[str, str] = field(default_factory=lambda: {
        "setup": "pending", "panel": "pending", "params": "pending",
        "design": "pending", "results": "pending", "export": "pending",
    })
    # Active restraints rebuilt on each Design run (overrides applied)
    active: Any = None
    # Param overrides — populated by the Params page, consumed by Design
    param_overrides: dict = field(default_factory=dict)
    # Selected SOP preset id (matches protocol on the Setup page)
    preset_id: str = "kod_sop_default"

    # Genes that FAILED retrieval (rate limit / network / config).
    # Distinct from genes that are genuinely absent — these are retryable
    # and must be surfaced before the user orders an incomplete panel.
    genes_failed: dict[str, str] = field(default_factory=dict)
    genes_not_found: list[str] = field(default_factory=list)

    # Variant mode: HGVS specs entered on the Variants page. When
    # non-empty, Design runs run_variant_pipeline instead of run_pipeline.
    variants: list = field(default_factory=list)
    variant_mode: bool = False

    # Scoring weights (tm_balance, gc_content, junction_quality,
    # specificity, structure) — set on the Params page.
    scoring_weights: dict = field(default_factory=dict)


state = WebAppState()


def reset() -> None:
    """Clear all session state — used by the Cmd/Ctrl+N New Project handler."""
    global state
    state = WebAppState()
