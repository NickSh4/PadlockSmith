"""Project save/load (JSON) – Phase 2: supports new model fields."""
from __future__ import annotations
import json
from pathlib import Path
from dataclasses import asdict
from data.models import (
    ProjectData, Protocol, TranscriptSource, IsoformPolicy,
    ControlProbeConfig
)


def save_project(project: ProjectData, path: str | Path):
    d = asdict(project)
    d["protocol"] = project.protocol.value
    d["transcript_source"] = project.transcript_source.value
    d["isoform_policy"] = project.isoform_policy.value
    # ControlProbeConfig is handled by asdict, but clean up the class-level default
    if "control_config" in d:
        cc = d["control_config"]
        cc.pop("HOUSEKEEPING_BY_SPECIES", None)
    Path(path).write_text(json.dumps(d, indent=2, default=str))


def load_project(path: str | Path) -> ProjectData:
    d = json.loads(Path(path).read_text())
    d["protocol"] = Protocol(d["protocol"])
    d["transcript_source"] = TranscriptSource(d["transcript_source"])
    d["isoform_policy"] = IsoformPolicy(d["isoform_policy"])
    if "control_config" in d and isinstance(d["control_config"], dict):
        d["control_config"] = ControlProbeConfig.from_dict(d["control_config"])
    # Filter unknown keys for backward compat
    known = {f.name for f in ProjectData.__dataclass_fields__.values()}
    d = {k: v for k, v in d.items() if k in known}
    return ProjectData(**d)
