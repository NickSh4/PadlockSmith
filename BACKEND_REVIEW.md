# Backend Architecture Review — Padlock Probe Designer v3

**Date:** 2026-03-09
**Scope:** All backend modules (core/, data/, qc/, adapters/, export/, tests/)
**Overall Score:** 7.2 / 10 — Production-ready with caveats

---

## Scorecard

| Category | Score | Notes |
|----------|-------|-------|
| Type Hints | 9/10 | Excellent; Optional used correctly everywhere |
| Architecture | 9/10 | Clean strategy pattern, ABC interfaces, low coupling |
| Documentation | 8/10 | Docstrings present, inline comments adequate |
| Test Coverage | 8/10 | Good unit tests; missing integration & adapter tests |
| Performance | 8/10 | Bounded algorithms; BLAST is the bottleneck |
| Code Smells | 7/10 | Function-attribute side effects, magic numbers |
| Configuration | 6/10 | Hardcoded paths, genome build, some magic constants |
| Error Handling | 6/10 | Broad exceptions in adapters; missing input validation |
| Security | 6/10 | No DNA alphabet whitelist; trusts external sources |
| Thread Safety | 3/10 | No locks on cache, mutable globals, side-channel data |

---

## HIGH Priority Issues

### 1. Function-attribute side effects (designer.py → pipeline.py)

`design_probes()` stores diagnostics on itself:

```python
design_probes._last_diagnostics = _diag   # line 190
```

Pipeline then reads it back. This is fragile, non-thread-safe, and breaks if the
function is called from multiple threads or refactored.

**Fix:** Return diagnostics as part of the result:

```python
def design_probes(...) -> tuple[list[ProbeCandidate], dict]:
    ...
    return candidates, diagnostics
```

### 2. No thread safety on DiskCache (cache.py)

`_transcript_cache`, `_blast_cache`, `_kmer_cache` are global singletons with no
locking. Concurrent writes from the UI thread + worker thread can corrupt JSON.

**Fix:** Add `threading.Lock` per cache instance:

```python
class DiskCache:
    def __init__(self, ...):
        self._lock = threading.Lock()

    def put(self, key, value):
        with self._lock:
            ...
```

### 3. Bare `except Exception:` in adapters (ncbi.py, ensembl.py, blast.py)

All three adapters silently swallow errors. Rate limiting, auth failures, and
network issues are indistinguishable from "gene not found."

**Fix:** Catch specific exceptions and log the type:

```python
except urllib.error.HTTPError as e:
    if e.code == 429:
        log.warning(f"Rate limited by {source}, retrying...")
    else:
        log.error(f"{source} HTTP {e.code}: {e.reason}")
except urllib.error.URLError as e:
    log.error(f"{source} network error: {e}")
```

### 4. Missing input validation at module boundaries

No function validates that sequences contain only ACGT/U. A typo in a FASTA file
or HGVS input silently propagates through Tm calculation, GC content, and k-mer
indexing, producing wrong results rather than clear errors.

**Fix:** Add a validation function and call it at adapter output:

```python
_VALID_DNA = set("ACGTacgt")
_VALID_RNA = _VALID_DNA | set("Uu")

def validate_sequence(seq: str, alphabet: str = "dna") -> str:
    valid = _VALID_DNA if alphabet == "dna" else _VALID_RNA
    invalid = set(seq) - valid
    if invalid:
        raise ValueError(f"Invalid bases: {invalid}")
    return seq.upper()
```

### 5. No timeout on NCBI Entrez calls (ncbi.py)

The Entrez adapter has no timeout. If NCBI is slow or unresponsive, the entire
pipeline hangs indefinitely with the UI frozen.

**Fix:** Add `timeout=30` to all `Entrez.read()` / `Entrez.efetch()` calls, or
wrap in a signal-based timeout.

### 6. Hardcoded genome build "GRCh38" (pipeline.py lines 465, 726)

The genome build is baked into two places in the pipeline. If a user works with
mouse (GRCm39) or another organism, BLAST checks silently use the wrong build.

**Fix:** Move to `ProjectData` or `ActiveRestraints`:

```python
@dataclass
class ProjectData:
    genome_build: str = "GRCh38"
```

---

## MEDIUM Priority Issues

### 7. Hairpin prediction is a rough heuristic (structure.py)

The ΔG estimate uses −1.5 kcal/mol per stem base pair with a sliding-window
self-complementarity scan. This misses multi-branch structures, pseudoknots,
and overestimates stability for short stems.

**Fix (short-term):** Document the limitation prominently in the QC report.

**Fix (long-term):** Integrate RNAfold or Mfold via subprocess for accurate
secondary structure prediction.

### 8. Magic numbers in scoring (scoring.py)

Several scoring functions contain undocumented constants:

- `max_tolerable = 3` for k-mer off-target hits (line 57)
- Division by 10 for hit count normalization (line 62)
- Structure score multiplier 2.0 (line 78)

**Fix:** Move to `ScoringWeights` or `RestraintsProfile`:

```python
@dataclass
class ScoringWeights:
    kmer_max_tolerable: int = 3
    kmer_normalization: float = 10.0
    structure_sensitivity: float = 2.0
```

### 9. Cache grows without bounds (cache.py)

DiskCache uses TTL for lazy expiration but has no size limit. Long-running
projects accumulate cached BLAST results and transcripts without eviction.

**Fix:** Add a `max_entries` parameter and LRU eviction:

```python
def _evict_oldest(self):
    entries = sorted(self._dir.iterdir(), key=lambda p: p.stat().st_mtime)
    while len(entries) > self.max_entries:
        entries.pop(0).unlink()
```

### 10. HGVS parser only handles SNVs (variants.py)

The regex patterns only match single-nucleotide substitutions (`c.35G>A`).
Insertions (`c.35_36insT`), deletions (`c.35delG`), and multi-base variants
are silently rejected.

**Fix (short-term):** Document this clearly in the UI help text.

**Fix (long-term):** Extend regex patterns:

```python
_RE_INDEL = re.compile(
    r"c\.(\d+)(?:_(\d+))?(del|ins|dup)([ACGT]*)",
    re.IGNORECASE,
)
```

---

## LOW Priority Issues

### 11. No rate limiting for Entrez API (ncbi.py)

NCBI's policy limits requests to 3/second. Fetching 50+ genes in rapid
succession may trigger IP blocks.

**Fix:** Add `time.sleep(0.34)` between Entrez calls or use batch endpoints.

### 12. Naive gene symbol matching in LocalFasta adapter

`adapters/local_fasta.py` uses substring matching to find genes:

```python
if gene.lower() in record_id.lower():  # overly permissive
```

This matches "VIM" inside "VIMENTIN" and "ACT" inside "ACTA2."

**Fix:** Use word-boundary matching or exact ID lookup.

### 13. Logger box width is hardcoded (logger.py)

Box-drawing uses `width=62`. If gene names or messages exceed this, output
breaks visually.

**Fix:** Calculate width dynamically from content, or use `textwrap`.

### 14. No schema versioning in project files (project_io.py)

`save_project()` / `load_project()` have no version field. Adding new fields
to `ProjectData` breaks backward compatibility silently.

**Fix:** Add a `schema_version` field:

```python
def save_project(project, path):
    data = project.to_dict()
    data["_schema_version"] = 3
    json.dump(data, ...)
```

---

## Test Coverage Gaps

| Module | Has Tests | Missing |
|--------|-----------|---------|
| core/designer.py | ✅ 13 tests | Variant design path untested |
| core/sequence.py | ✅ 6 tests | — |
| core/tm.py | ✅ 5 tests | Edge: non-ACGT input |
| core/scoring.py | ✅ 9 tests | — |
| core/restraints.py | ✅ 20 tests | — |
| core/cache.py | ✅ 7 tests | Concurrent access |
| qc/kmer.py | ✅ 8 tests | — |
| core/pipeline.py | ❌ | Integration test needed |
| core/variants.py | ❌ | HGVS parsing, CDS mapping |
| core/protocols.py | ❌ | Assembly, IDT notation |
| core/regions.py | ❌ | Consensus with edge cases |
| adapters/*.py | ❌ | Mock-based adapter tests |
| qc/blast.py | ❌ | Mock subprocess |
| qc/structure.py | ❌ | Hairpin edge cases |
| export/*.py | ❌ | Output format validation |

**Recommended new tests (by priority):**

1. `test_variants.py` — HGVS parsing, CDS→mRNA mapping, edge cases
2. `test_protocols.py` — Probe assembly for KOD/T4RNL2/SCRINSHOT
3. `test_pipeline_integration.py` — End-to-end with mock adapters
4. `test_regions.py` — Consensus finding, single isoform, empty input
5. `test_export.py` — CSV/IDT output format validation

---

## Architecture Strengths

The codebase does several things very well:

- **Strategy pattern for protocols** — KOD, T4RNL2, SCRINSHOT each have clean
  ABC implementations that encapsulate chemistry differences
- **Restraints system** — Profile-based with presets, overrides, safety
  validation, versioning, and diffing. This is well-designed.
- **Structured logging** — PipelineLogger with dual output (file + callback)
  using box-drawing formatting is excellent for debugging
- **Type hints throughout** — Nearly all functions have proper return types,
  Optional usage, and enum types
- **Scoring normalization** — All sub-scores return [0, 1], weighted
  compositing with configurable weights

---

## Suggested Refactoring Order

If you want to improve the backend incrementally:

1. **Add `validate_sequence()` guard** at adapter boundaries (1 hour)
2. **Fix `_last_diagnostics` anti-pattern** — return tuple from `design_probes` (30 min)
3. **Add threading locks to DiskCache** (30 min)
4. **Write `test_variants.py`** and `test_protocols.py` (2 hours)
5. **Replace bare exceptions** in adapters with specific types (1 hour)
6. **Add timeouts** to NCBI adapter (15 min)
7. **Move magic numbers** to RestraintsProfile (1 hour)
8. **Add project schema versioning** (30 min)
