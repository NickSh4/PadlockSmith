# ChatGPT Workforce Prompts

Copy-paste these into parallel ChatGPT sessions to speed up development.

---

## Prompt 1: Unit Tests for Restraints Merging + Persistence

```
Write Python pytest unit tests for a "RestraintsProfile" system:
- RestraintsProfile is a dataclass with fields: arm_length_min(int), arm_length_max(int), tm_min(float), tm_max(float), gc_min(float), gc_max(float), homopolymer_max(int), t4rnl2_rna_tail_max(int), blast_identity_threshold(float), protocol(Enum: KOD/T4RNL2/SCRINSHOT).
- ActiveRestraints wraps a base RestraintsProfile + dict of overrides. profile property returns base with overrides applied. get(key) checks overrides first. reset() clears overrides.
- Serialization: to_dict() converts enum to string; from_dict() reconstructs.
- Safety rules: T4RNL2 tail_max must be <=3 (SafetyError). arm_length_min >=10. blast_identity >=50.
Write 12+ tests covering: default values, override application, reset, serialization round-trip, safety violations (3 cases), consistency warnings when tm_min >= tm_max, preset loading from JSON files, saving user presets.
```

---

## Prompt 2: Verify Tm Function vs Reference Values

```
I have a nearest-neighbor Tm calculator (SantaLucia 1998) in Python. Verify it against known reference values. The function signature is: calc_tm(seq: str, na_conc: float = 0.05, oligo_conc: float = 200e-9) -> float.

Known reference Tm values (50 mM NaCl, 200 nM oligo):
- "AGGCACTCTTGCCTACGCCA" (20-mer, 60% GC): expect ~62-68°C
- "CTTGTGGTAGTTGGAGCTGA" (20-mer, 50% GC): expect ~56-62°C
- "GCGCGCGCGCGCGCGCGCGC" (20-mer, 100% GC): expect ~75-85°C
- "AAAATTTTAAAATTTTAAA" (19-mer, 0% GC): expect ~30-40°C
- "ATGCATGC" (8-mer): expect ~20-30°C

Create a test suite with pytest that:
1. Checks each sequence is within ±5°C of expected range
2. Verifies GC-rich > AT-rich for same length
3. Verifies longer oligos have higher Tm than shorter (same GC%)
4. Verifies salt correction: higher [Na+] → higher Tm
5. Verifies determinism: same input → same output
6. Cross-validates against Biopython MeltingTemp.Tm_NN if available
```

---

## Prompt 3: Qt Table Filtering/Sorting

```
Using PySide6, implement a ProbeResultsTable widget that:
- Displays probe design results in a QTableWidget with columns: Gene, 5'Arm, 5'Tm, 5'GC%, 3'Arm, 3'Tm, 3'GC%, ΔTm, JunctionPos, Shift, rN, TotalLen, QCPass, Errors, Warnings.
- Supports column sorting (click header).
- Has a "Show only passing QC" checkbox filter.
- Has a gene name text filter (QLineEdit).
- Numeric columns should sort numerically, not lexicographically.
- Alternating row colors for readability.
- Selected row emits a signal with the full probe data.
Provide complete PySide6 code, no external dependencies beyond PySide6.
```

---

## Prompt 4: BLAST Wrapper Robustness

```
Write a robust Python wrapper for NCBI BLAST+ (blastn) CLI tool for checking padlock probe arm specificity. Requirements:
- Input: DNA sequence (15-25 nt), database name, identity threshold, min aligned length.
- Output: list of BlastHit dataclass (subject_id, identity%, aligned_length, mismatches, evalue, strand).
- Handle: BLAST+ not installed (return empty + warning), timeout (120s), malformed output, empty results, temporary file cleanup.
- Support both local DB and -remote flag.
- Function check_arm_specificity(arm_seq, target_transcript_id, threshold, min_aligned, databases) that returns (pass: bool, messages: list[str]). Pass=True if no off-target hits above threshold (excluding target transcript).
- Add retry logic for remote BLAST (max 2 retries, 30s backoff).
- Use subprocess, tempfile, shutil. No external Python deps.
Write the module + 8 unit tests (mock subprocess for testing).
```

---

## Prompt 5: Generate SOP Default Preset JSONs

```
Generate 3 JSON preset files for a padlock probe design tool, encoding these SOP defaults:

KOD Ligase (cDNA-HybISS):
arm_length: 15-20nt, Tm: 65-75°C, GC: 40-60%, ΔTm<3°C, homopolymer≤5, purine at -1 preferred, total probe: 75-100nt, BLAST identity: 85%/15nt

T4 RNA Ligase 2 (dRNA-HybISS):
arm_length: 15-20nt, Tm: 60-70°C, GC: 40-60%, ΔTm<3°C, RNA tail: 2-3 bases (max 3 for phi29), same BLAST, total: 75-100nt

SCRINSHOT (SplintR):
arm_length: 15-25nt (default 20), Tm: ~70°C (65-75), GC: 50-65%, homopolymer≤3, junction dinucleotides preferred: AT/TA/GA/AG, neutral: TT/CT/CA/TC/AC/CC/TG/AA, non-preferred: CG/GT/GG/GC, no rN, total: 70-90nt

Each JSON should have: id, name, description, protocol, all numeric fields. Include field-level comments as a separate "field_descriptions" key.
```

---

## Prompt 6: Golden Test Sequence Expectations

```
I'm building a padlock probe designer. Create golden test data for the KRAS G12D mutation (c.35G>A) using this mRNA region:

5'-...TGGCGTAGGCAAGAGTGCCT [G|A] TCAGCTCCAACTACCACAAG...-3'

For each of 3 protocols (KOD, T4RNL2, SCRINSHOT), compute:
1. The correct 3' arm (complement of mRNA upstream of junction, 20nt)
2. The correct 5' arm (complement of mRNA downstream of junction, 20nt)
3. The discriminatory rN (KOD/T4RNL2 only): complement of mRNA variant base
4. The chimeric RNA segment notation (T4RNL2: last 2-3 bases of 3' arm as rN)
5. Full IDT ordering notation: /5Phos/[5'arm][Lbar_placeholder][Anchor1][3'arm] [rN]
6. GC content of each arm
7. Expected Tm range at 50mM NaCl
8. Junction dinucleotide for SCRINSHOT
9. Whether the junction is preferred/neutral/non-preferred
10. Verify: arms are RC of mRNA (not identical)

Output as a Python dict suitable for parameterized pytest.
```
