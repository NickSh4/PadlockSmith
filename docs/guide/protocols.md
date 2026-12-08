# Protocols

Padlock Probe Designer supports three ligation protocols, each implemented as a `ProtocolStrategy` class with protocol-specific junction logic, arm construction, and IDT assembly.

## Overview

| Feature | KOD | T4RNL2 | SCRINSHOT |
|---------|-----|--------|-----------|
| Ligase | KOD1Rnl (KOD ligase) | T4 RNA Ligase 2 | SplintR ligase |
| Discriminatory rN | 1 rN at 3' end (chimeric), or the same base as DNA (all-DNA expression panels) | 1 rN at 3' end | None |
| Junction logic | Not scored | Not scored | Dinucleotide classification |
| Probe format (IDT) | `/5Phos/[5'arm][lbar][anchor][3'arm] rN` | `/5Phos/[5'arm][lbar][anchor][3'arm] rN` | `/5Phos/[5'arm][lbar][anchor][3'arm]` |
| Use case | Direct RNA: expression and mutations | Direct RNA: expression only | Single-cell resolution |
| Published source | None: unpublished Nilsson-lab protocol | Krzywkowski 2019 (chimeric probes) | Sountoulidis 2020 |

Full references are under [Sources](#sources).

## KOD Protocol

Direct-RNA padlocks (KODFISH): the arms bind the mRNA itself, with no reverse transcription, and KOD1Rnl seals the rN to the 5′-P end.

KOD is the Nilsson lab's own protocol and is **unpublished**: there is no peer-reviewed source for it yet. Its design rules come from the lab's protocol notes and the configuration files cited below.

**Probe chemistry:** a KOD expression panel can order its probes in two forms, set per panel in the project's Design tab (**3′ end**):

- **Chimeric** (default): the 3′ base is a ribonucleotide (rN). 2 h ligation at 45 °C in the lab's KODFISH notes.
- **All DNA**: the same probe with that 3′ base as DNA (rU becomes T). Arms, length and Tm don't change. The lab's notes give 24 h ligation at 45 °C instead of 2 h. The order needs no RNA synthesis.

Mutation and genotyping panels stay chimeric, because their allele discrimination relies on the rN. A change takes effect on the next design run.

**Junction logic:** not scored. The ligated pair is the rN and the first base after the 5′-P. KOD1Rnl's bias at that pair is still being measured, so the designer neither prefers nor penalises a junction. The probe table's Junction column shows each probe's pair, so a panel can spread its junctions.

**Discriminatory ribonucleotide:** A single rN is appended after the 3' arm. This rN is the complement of the mRNA base at the ligation junction. In variant mode, the rN matches the mutant allele, enabling SNP discrimination.

**Probe structure:**

```
5' ──[5' arm]──[L-barcode]──[Anchor]──[3' arm]── 3'  rN
     ←reads mRNA→                      ←reads mRNA→  ↑
                                                 discriminator
```

**Default restraints (from `kod_sop_default.json`):**

- Arm length: 15 + 15 nt (Moldia PLP_directRNA_design_V2)
- Tm: no filter; reported in 1× KOD ligation buffer (60 mM NaCl, 10 mM MgCl₂, 10% DMSO) with RNA/DNA parameters
- GC: 50–65% over both arms
- Homopolymer max: 2
- Junction shift: -3 to +3 from center

## T4RNL2 Protocol

T4 RNA Ligase 2 protocol for RNA-templated ligation.

**Junction logic:** not scored, as for KOD.

**Discriminatory ribonucleotide:** Single rN at the 3' end, same as KOD. T4RNL2 ligates across a mismatched rN, so it is for expression panels only; use KOD to detect mutations.

**When to use:** When your experimental protocol uses T4 RNA Ligase 2 instead of KOD1Rnl. The probe design is identical, but selecting the correct protocol ensures the output metadata and preset defaults match your workflow.

## SCRINSHOT Protocol

SCRINSHOT (Single Cell Resolution IN Situ Hybridization On Tissues) protocol using SplintR ligase.

**Junction logic:** Uses dinucleotide classification at the ligation junction. The two bases flanking the junction (last base of 3' arm + first base of 5' arm) are classified as:

- **Preferred:** AT, TA, GA, AG (highest ligation efficiency)
- **Neutral:** TT, CT, CA, TC, AC, CC, TG, AA
- **Non-preferred:** CG, GT, GG, GC (lowest ligation efficiency)

**No discriminatory rN:** SCRINSHOT probes do not have a ribonucleotide tail. The junction is DNA–DNA.

**Probe structure:**

```
5' ──[5' arm]──[L-barcode]──[Anchor]──[3' arm]── 3'
     ←reads mRNA→                      ←reads mRNA→
```

**When to use:** For SCRINSHOT experiments or any SplintR-based padlock protocol.

## Probe Assembly

All protocols share the same core probe structure:

```
[5' Phosphorylation] [5' arm] [L-barcode] [Anchor sequence] [3' arm] [optional rN]
```

The 5' arm and 3' arm are reverse complements of adjacent mRNA segments. When the probe circularizes on its mRNA target, the arms hybridize and the ligase seals the nick, creating a circular DNA molecule that can be amplified by rolling circle amplification (RCA).

### Anchor Sequences

The anchor sequence is a 20-nt bridge between the L-barcode and the 3' arm. Padlock Probe Designer includes a built-in anchor library. The default anchor ("Anchor1") is used unless overridden.

### L-Barcodes

The L-barcode (ligation barcode) is a 20-nt sequence used for multiplexed detection. By default, a placeholder (`N×20`) is used. In production, each gene gets a unique barcode from the experiment's barcode library.

## Adding a Custom Protocol

To add a new ligation protocol:

1. Subclass `ProtocolStrategy` in `core/protocols.py`
2. Implement all abstract methods: `build_rn_suffix`, `assemble_probe`, `assemble_idt`, `validate_junction`
3. Add the new protocol to the `Protocol` enum in `data/models.py`
4. Register the strategy in `PROTOCOL_STRATEGIES` dict
5. Create a default preset JSON in `presets/default_presets/`
6. Add tests in `tests/test_protocols.py`

```python
class ProtocolCustom(ProtocolStrategy):
    protocol = Protocol.CUSTOM

    def build_rn_suffix(self, target, arm3_seq, r):
        # Your rN logic here
        ...

    def assemble_probe(self, c, r):
        # Your probe assembly here
        ...

    def assemble_idt(self, c, r):
        # Your IDT notation here
        ...

    def validate_junction(self, arm3_last_base, arm5_first_base, r):
        # Your junction quality logic here
        ...
```

## Sources

Each DOI below was checked against its PubMed record on 2026-12-07.

**KOD:** unpublished protocol of the Nilsson lab (Stockholm University / SciLifeLab). No peer-reviewed source yet.

### Padlock probes and rolling-circle amplification

- Nilsson M et al. (1994). Padlock probes: circularizing oligonucleotides for localized DNA detection. *Science*. doi:10.1126/science.7522346
- Nilsson M et al. (1997). Padlock probes reveal single-nucleotide differences, parent of origin and in situ distribution of centromeric sequences in human chromosomes 13 and 21. *Nat Genet*. doi:10.1038/ng0797-252
- Banér J et al. (1998). Signal amplification of padlock probes by rolling circle replication. *Nucleic Acids Res*. doi:10.1093/nar/26.22.5073
- Lizardi PM et al. (1998). Mutation detection and single-molecule counting using isothermal rolling-circle amplification. *Nat Genet*. doi:10.1038/898

### In situ sequencing and the barcode and anchor layout

The tool assembles `[5' arm][L-barcode][anchor][3' arm]`, the HybISS layout: a gene barcode plus an anchor, read by bridge and readout probes.

- Larsson C et al. (2010). In situ detection and genotyping of individual mRNA molecules. *Nat Methods*. doi:10.1038/nmeth.1448
- Ke R et al. (2013). In situ sequencing for RNA analysis in preserved tissue and cells. *Nat Methods*. doi:10.1038/nmeth.2563
- Gyllborg D et al. (2020). Hybridization-based in situ sequencing (HybISS) for spatially resolved transcriptomics in human and mouse brain tissue. *Nucleic Acids Res*. doi:10.1093/nar/gkaa792 (a correction exists, doi:10.1093/nar/gkab630, not checked against PubMed)
- Magoulopoulou A et al. (2023). Padlock probe-based targeted in situ sequencing: overview of methods and applications. *Annu Rev Genomics Hum Genet*. doi:10.1146/annurev-genom-102722-092013
- Lee H et al. (2024). Open-source, high-throughput targeted in situ transcriptomics for developmental and tissue biology. *Development*. doi:10.1242/dev.202448

### Direct-RNA padlocks: T4 RNA ligase 2 and chimeric probes

- Ho CK, Shuman S (2002). Bacteriophage T4 RNA ligase 2 (gp24.1) exemplifies a family of RNA ligases found in all phylogenetic domains. *Proc Natl Acad Sci USA*. doi:10.1073/pnas.192184699
- Nandakumar J et al. (2004). RNA substrate specificity and structure-guided mutational analysis of bacteriophage T4 RNA ligase 2. *J Biol Chem*. doi:10.1074/jbc.M402394200
- Krzywkowski T et al. (2019). Chimeric padlock and iLock probes for increased efficiency of targeted RNA detection. *RNA* 25:82-89. doi:10.1261/rna.066753.118 (3' RNA / 5' DNA chimeric probes with PBCV-1 ligase and T4 Rnl2; the basis of the single 3' rN design)
- Krzywkowski T et al. (2018). Limited reverse transcriptase activity of phi29 DNA polymerase. *Nucleic Acids Res*. doi:10.1093/nar/gky190 (why only one rN: phi29 stalls on RNA in the circle)
- Lee H et al. (2022). Direct RNA targeted in situ sequencing for transcriptomic profiling in tissue. *Sci Rep* 12:7976. doi:10.1038/s41598-022-11534-9 (benchmarks the CARTANA High Sensitivity kit; it does not describe KOD)

### SCRINSHOT and SplintR (PBCV-1) ligase

- Sountoulidis A et al. (2020). SCRINSHOT enables spatial mapping of cell states in tissue sections with single-cell resolution. *PLoS Biol*. doi:10.1371/journal.pbio.3000675
- Lohman GJS et al. (2014). Efficient DNA ligation in DNA-RNA hybrid helices by Chlorella virus DNA ligase. *Nucleic Acids Res*. doi:10.1093/nar/gkt1032
- Krzywkowski T, Nilsson M (2017). Fidelity of RNA templated end-joining by chlorella virus DNA ligase and a novel iLock assay with improved direct RNA detection accuracy. *Nucleic Acids Res* 45:e161. doi:10.1093/nar/gkx708 (PBCV-1 ligase tolerates junction mismatches on RNA, which is why SCRINSHOT scores junction pairs)

### Melting temperature (`core/tm.py`)

Arm Tm uses Biopython `Tm_NN` with the Owczarzy 2008 salt correction, then formamide and DMSO corrections. KOD and T4RNL2 arms use the Sugimoto 1995 RNA/DNA table; SCRINSHOT arms use Biopython's `DNA_NN3` table (Allawi & SantaLucia 1997). The quick buffer-free estimate `calc_tm` uses SantaLucia 1998.

- Sugimoto N et al. (1995). Thermodynamic parameters to predict stability of RNA/DNA hybrid duplexes. *Biochemistry*. doi:10.1021/bi00035a029
- Allawi HT, SantaLucia J Jr (1997). Thermodynamics and NMR of internal G.T mismatches in DNA. *Biochemistry*. doi:10.1021/bi962590c
- SantaLucia J Jr (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc Natl Acad Sci USA*. doi:10.1073/pnas.95.4.1460
- Owczarzy R et al. (2008). Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. *Biochemistry*. doi:10.1021/bi702363u
- Blake RD, Delcourt SG (1996). Thermodynamic effects of formamide on DNA stability. *Nucleic Acids Res*. doi:10.1093/nar/24.11.2095 (the 0.65 °C per % formamide correction)
- von Ahsen N et al. (2001). Oligonucleotide melting temperatures under PCR conditions: nearest-neighbor corrections for Mg2+, deoxynucleotide triphosphate, and dimethyl sulfoxide concentrations with comparison to alternative empirical formulas. *Clin Chem*. PMID 11673362; PubMed lists no DOI (the 0.75 °C per % DMSO default)
- Cock PJA et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. doi:10.1093/bioinformatics/btp163

### BLAST and alignment

- Altschul SF et al. (1990). Basic local alignment search tool. *J Mol Biol*. doi:10.1016/S0022-2836(05)80360-2
- Camacho C et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*. doi:10.1186/1471-2105-10-421
- Langmead B, Salzberg SL (2012). Fast gapped-read alignment with Bowtie 2. *Nat Methods*. doi:10.1038/nmeth.1923 (only for the optional `qc/bowtie.py`)

### Design rules without a peer-reviewed source

- KOD and T4RNL2 arm rules (15 + 15 nt) come from Moldia's `PLP_directRNA_design_V2` configuration, and the SCRINSHOT window from the Oligo Designer Toolsuite's `scrinshot_probe_designer.yaml`. Neither has a paper on PubMed; cite them as configuration sources.
- KOD ligation times (2 h chimeric, 24 h all DNA, at 45 °C) come from the lab's KODFISH protocol notes.
