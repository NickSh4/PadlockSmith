# Variant-Aware Design

Padlock Probe Designer can design probes that discriminate specific point mutations, enabling genotyping applications with in-situ sequencing.

## How It Works

In standard padlock probe design, the discriminatory ribonucleotide (rN) at the ligation junction matches the wild-type mRNA sequence. In variant mode, the rN is designed to match the **mutant** allele instead, so ligation only occurs when the mutation is present.

```
mRNA (mutant):  5'──...ACGT[A]GCTT...──3'
                          ↑ mutation site

Probe:          3'arm──rU──5'arm
                       ↑ rN matches mutant A → rU (complement)
```

The probe circularizes (ligates) only on the mutant allele. On wild-type mRNA, the mismatch at the rN position prevents ligation.

## HGVS Notation

Variants are specified using HGVS coding DNA notation:

```
GENE c.POSITION REF>ALT
```

Examples:

| HGVS String | Gene | CDS Position | Change | Protein Effect |
|-------------|------|-------------|--------|----------------|
| `KRAS c.35G>A` | KRAS | 35 | G → A | G12D |
| `TP53 c.742C>T` | TP53 | 742 | C → T | R248W |
| `BRAF c.1799T>A` | BRAF | 1799 | T → A | V600E |
| `EGFR c.2573T>G` | EGFR | 2573 | T → G | L858R |

The `c.` prefix indicates CDS (coding sequence) coordinates, counted from the first base of the start codon.

## Coordinate Mapping

The tool automatically maps CDS coordinates to mRNA positions:

1. **Fetch transcript** from NCBI RefSeq or Ensembl
2. **Identify CDS boundaries** (start codon position on the mRNA)
3. **Map** `mRNA_pos = CDS_start + c.position - 1`
4. **Design probes** with the junction centered on the variant position

This mapping handles the 5' UTR offset so you don't need to know the mRNA coordinate — just the CDS position from the mutation database (e.g., ClinVar, COSMIC).

## CLI Usage

```bash
# Single variant
python cli.py variant --variants "KRAS c.35G>A" --output kras_g12d.csv

# Multiple variants
python cli.py variant \
  --variants "KRAS c.35G>A,TP53 c.742C>T,BRAF c.1799T>A" \
  --output oncogene_variants.csv

# With BLAST QC
python cli.py variant \
  --variants "EGFR c.2573T>G" \
  --blast \
  --output egfr_l858r.csv
```

## Output

Variant-specific probes include additional columns:

| Column | Description |
|--------|-------------|
| `variant_hgvs` | Original HGVS string |
| `variant_pos` | Position within target window |
| `variant_ref` | Reference allele |
| `variant_alt` | Alternate (mutant) allele |
| `rn_bases` | rN matching the mutant allele |

## Design Considerations

**Allele specificity depends on the rN.** The discriminatory power comes from the single ribonucleotide mismatch at the ligation site. This works well for substitutions (SNVs) but is not designed for insertions or deletions.

**Choose your protocol carefully.** Both KOD and T4RNL2 support variant discrimination (they both use an rN). SCRINSHOT does not — it has no discriminatory ribonucleotide, so it cannot distinguish alleles at the junction.

**Supported variant types:**

- Single nucleotide variants (SNVs): `c.35G>A` — fully supported
- Insertions and deletions: not currently supported
- Multi-nucleotide variants: not currently supported

## Pairing with Wild-Type Probes

For genotyping experiments, you typically need two probes per variant:

1. **Mutant probe** — rN matches the mutant allele (designed with `variant` subcommand)
2. **Wild-type probe** — rN matches the reference allele (designed with `design` subcommand targeting the same gene)

The mutant probe only ligates on mutant mRNA. The wild-type probe only ligates on reference mRNA. Together, they enable allele-specific detection in the same tissue section.
