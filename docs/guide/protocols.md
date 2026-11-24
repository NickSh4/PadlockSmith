# Protocols

Padlock Probe Designer supports three ligation protocols, each implemented as a `ProtocolStrategy` class with protocol-specific junction logic, arm construction, and IDT assembly.

## Overview

| Feature | KOD | T4RNL2 | SCRINSHOT |
|---------|-----|--------|-----------|
| Ligase | KOD1Rnl (KOD ligase) | T4 RNA Ligase 2 | SplintR ligase |
| Discriminatory rN | 1 rN at 3' end | 1 rN at 3' end | None |
| Junction logic | Not scored | Not scored | Dinucleotide classification |
| Probe format (IDT) | `/5Phos/[5'arm][lbar][anchor][3'arm] rN` | `/5Phos/[5'arm][lbar][anchor][3'arm] rN` | `/5Phos/[5'arm][lbar][anchor][3'arm]` |
| Use case | Direct RNA: expression and mutations | Direct RNA: expression only | Single-cell resolution |

## KOD Protocol

Direct-RNA padlocks (KODFISH): the arms bind the mRNA itself, with no reverse transcription, and KOD1Rnl seals the rN to the 5′-P end.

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

- **Preferred:** AT, TA, GA, AG — highest ligation efficiency
- **Neutral:** TT, CT, CA, TC, AC, CC, TG, AA
- **Non-preferred:** CG, GT, GG, GC — lowest ligation efficiency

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
