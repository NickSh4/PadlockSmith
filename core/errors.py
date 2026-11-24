"""Typed exception hierarchy for the padlock designer.

Motivation
----------
Before this module existed, every adapter caught bare ``Exception`` and
returned ``[]``. That made four very different situations look identical
to the pipeline:

    * the gene genuinely does not exist in the target genome
    * NCBI/Ensembl rate-limited us (HTTP 429)
    * the network is down / the host is unreachable
    * Biopython isn't installed

All four produced "gene not found". For a tool whose output gets
*ordered as physical oligos*, that is a correctness problem: a flaky
connection silently yields an incomplete panel, and the user has no
signal that anything went wrong.

The hierarchy below lets the pipeline separate "absent" from "failed to
retrieve", so the UI can tell the user which genes need a retry rather
than quietly dropping them.

Hierarchy
---------
    PadlockError
    ├── AdapterError
    │   ├── TranscriptNotFound      (expected: gene absent from source)
    │   ├── AdapterRateLimited      (transient: back off and retry)
    │   ├── AdapterUnavailable      (adapter cannot run at all)
    │   └── AdapterResponseError    (source replied with junk)
    ├── InvalidSequenceError        (non-ACGT/U bases reached us)
    ├── SafetyError                 (non-overridable design constraint)
    └── ExternalToolError
        └── BlastUnavailable        (blastn not on PATH)
"""

from __future__ import annotations


class PadlockError(Exception):
    """Base class for every error raised by this package."""


# ── Adapter / transcript retrieval ──────────────────────────


class AdapterError(PadlockError):
    """Base for transcript-source failures.

    Attributes:
        source: Which adapter raised this ("NCBI", "Ensembl", ...).
        identifier: The gene symbol or transcript id being fetched.
    """

    def __init__(self, message: str, *, source: str = "", identifier: str = ""):
        super().__init__(message)
        self.source = source
        self.identifier = identifier

    def __str__(self) -> str:
        base = super().__str__()
        if self.source and self.identifier:
            return f"[{self.source}] {self.identifier}: {base}"
        if self.source:
            return f"[{self.source}] {base}"
        return base


class TranscriptNotFound(AdapterError):
    """The source responded correctly and has no such gene/transcript.

    This is an *expected* outcome, not a malfunction — the gene may
    simply not exist in the chosen species. Distinct from the failure
    modes below, which mean "we could not find out".
    """


class AdapterRateLimited(AdapterError):
    """The source throttled us (typically HTTP 429).

    Transient. The caller should back off and retry rather than treat
    the gene as absent.

    Attributes:
        retry_after: Seconds to wait, if the source told us.
    """

    def __init__(
        self,
        message: str,
        *,
        source: str = "",
        identifier: str = "",
        retry_after: float | None = None,
    ):
        super().__init__(message, source=source, identifier=identifier)
        self.retry_after = retry_after


class AdapterUnavailable(AdapterError):
    """The adapter cannot operate at all.

    Covers: network unreachable, missing optional dependency (Biopython),
    a local FASTA path that doesn't exist, or auth failure. Affects every
    gene in the run, not just this one.
    """


class AdapterResponseError(AdapterError):
    """The source replied, but the payload was malformed or unparseable."""


# ── Sequence validation ─────────────────────────────────────


class InvalidSequenceError(PadlockError, ValueError):
    """A sequence contained characters outside the expected alphabet.

    Subclasses ValueError so that pre-existing ``except ValueError``
    handlers (and tests written against them) keep working.
    """

    def __init__(
        self, message: str, *, invalid_bases: set[str] | None = None, sequence_id: str = ""
    ):
        super().__init__(message)
        self.invalid_bases = invalid_bases or set()
        self.sequence_id = sequence_id


# ── Design constraints ──────────────────────────────────────


class SafetyError(PadlockError):
    """A non-overridable design constraint was violated.

    Defined here so the whole hierarchy lives in one place; re-exported
    from ``core.restraints`` for backwards compatibility.
    """


# ── External tools ──────────────────────────────────────────


class ExternalToolError(PadlockError):
    """A required external binary failed or is missing."""

    def __init__(self, message: str, *, tool: str = ""):
        super().__init__(message)
        self.tool = tool


class BlastUnavailable(ExternalToolError):
    """blastn is not installed or not on PATH."""

    def __init__(self, message: str = "blastn not found on PATH"):
        super().__init__(message, tool="blastn")


__all__ = [
    "PadlockError",
    "AdapterError",
    "TranscriptNotFound",
    "AdapterRateLimited",
    "AdapterUnavailable",
    "AdapterResponseError",
    "InvalidSequenceError",
    "SafetyError",
    "ExternalToolError",
    "BlastUnavailable",
]
