# Quick Start

This guide walks through the three main workflows: gene panel design, variant-specific probes, and batch processing.

## 1. Gene Panel Design

Design padlock probes for a list of genes using default KOD protocol settings:

```bash
python cli.py design \
  --genes KRAS,TP53,EGFR \
  --output probes.csv
```

This will:

1. Fetch mRNA transcripts from NCBI RefSeq
2. Build designable regions using isoform consensus
3. Enumerate candidate probes across all junction positions
4. Filter by Tm, GC content, homopolymer runs, and arm length
5. Score candidates on six criteria and rank them
6. Export the top 5 probes per gene to CSV

### Changing the Protocol

```bash
python cli.py design \
  --genes KRAS,TP53 \
  --protocol SCRINSHOT \
  --output scrinshot_probes.csv
```

### Changing the Species

```bash
python cli.py design \
  --genes Actb,Gapdh \
  --species "Mus musculus" \
  --output mouse_probes.csv
```

### Using Ensembl Instead of NCBI

```bash
python cli.py design \
  --genes MYC \
  --source Ensembl \
  --output myc.csv
```

### Using a Local FASTA File

```bash
python cli.py design \
  --genes KRAS \
  --source Local_FASTA \
  --fasta-path my_transcripts.fa \
  --output kras.csv
```

## 2. Variant-Specific Probes

Design probes that discriminate a specific point mutation using HGVS notation:

```bash
python cli.py variant \
  --variants "KRAS c.35G>A,TP53 c.742C>T" \
  --output variant_probes.csv
```

The tool parses the HGVS string, maps the CDS coordinate to the mRNA position, and designs probes where the discriminatory ribonucleotide (rN) sits at the mutation site. This means the probe will ligate on the mutant allele but not the wild-type.

See [Variant-Aware Design](../guide/variant-design.md) for full details.

## 3. Batch Processing

For large gene panels, use the batch subcommand with a gene list file:

```bash
# Create a gene list (one gene per line)
cat > genes.txt << 'EOF'
KRAS
TP53
EGFR
MYC
ACTB
GAPDH
EOF

# Run batch design with 8 parallel workers
python cli.py batch \
  --gene-list genes.txt \
  --output-dir ./results \
  --parallel 8
```

Each gene gets its own output file in the `--output-dir`.

## 4. GUI Mode

Launch the graphical interface:

```bash
python main.py
```

The GUI provides a six-step wizard:

1. **Protocol Setup** — Choose protocol (KOD/T4RNL2/SCRINSHOT), species, and transcript source
2. **Gene Input** — Enter gene symbols or paste a list
3. **Variant Input** — (Optional) Enter HGVS variant strings
4. **Parameters** — Tune restraints: Tm range, GC range, arm lengths, scoring weights
5. **Design** — Run the pipeline with a live progress log
6. **Results & Export** — View, sort, and export probes as CSV, TSV, IDT, or FASTA

## Output Format

The CSV output includes 30+ columns per probe candidate:

| Column | Description |
|--------|-------------|
| `gene_symbol` | Target gene |
| `rank` | Rank within gene (1 = best) |
| `score_total` | Composite score (0–1) |
| `arm5` | 5' arm sequence (DNA) |
| `arm3` | 3' arm sequence (DNA) |
| `rn_bases` | Discriminatory rN bases (IDT notation) |
| `arm5_tm` / `arm3_tm` | Melting temperatures (°C) |
| `arm5_gc` / `arm3_gc` | GC fractions |
| `junction_category` | preferred / neutral / nonpreferred |
| `kmer_pass` | K-mer uniqueness check |
| `blast_pass` | BLAST specificity check |
| `hairpin_dg` | Hairpin free energy (kcal/mol) |
| `full_probe_idt` | Complete probe in IDT ordering format |

## Next Steps

- [CLI Reference](../guide/cli-reference.md) — Full option documentation
- [Protocols](../guide/protocols.md) — How KOD, T4RNL2, and SCRINSHOT differ
- [Scoring & QC](../guide/scoring.md) — How probes are ranked
- [Custom Presets](../guide/presets.md) — Tuning design parameters
