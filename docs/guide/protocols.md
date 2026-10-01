# Protocols

Padlock Probe Designer supports three ligation protocols, each implemented as a `ProtocolStrategy` class with protocol-specific junction logic, arm construction, and IDT assembly.

## Overview

| Feature | KOD | T4RNL2 | SCRINSHOT |
|---------|-----|--------|-----------|
| Ligase | KOD polymerase | T4 RNA Ligase 2 | SplintR ligase |
| Discriminatory rN | 1 rN at 3' end | 1 rN at 3' end | None |
| Junction logic | Purine preference at -1 | Purine preference at -1 | Dinucleotide classification |
| Probe format (IDT) | `/5Phos/[5'arm][lbar][anchor][3'arm] rN` | `/5Phos/[5'arm][lbar][anchor][3'arm] rN` | `/5Phos/[5'arm][lbar][anchor][3'arm]` |
| Use case | Standard HybISS | RNA-templated ligation | Single-cell resolution |

## KOD Protocol

The default protocol for cDNA-based HybISS (Hybridization-based In Situ Sequencing).

**Junction logic:** The last base of the 3' arm (the "-1 position") is checked for purine content. Purines (A, G) at this position are preferred because they improve ligation efficiency with KOD polymerase.

**Discriminatory ribonucleotide:** A single rN is appended after the 3' arm. This rN is the complement of the mRNA base at the ligation junction. In variant mode, the rN matches the mutant allele, enabling SNP discrimination.

**Probe structure:**

```
5' ──[5' arm]──[L-barcode]──[Anchor]──[3' arm]── 3'  rN
     ←reads mRNA→                      ←reads mRNA→  ↑
                                                 discriminator
```

**Default restraints (from `kod_sop_default.json`):**

- Arm length: 15–20 nt, max delta 2
- Tm: 65–75 °C, max arm delta 3 °C
- GC: 40–60%
- Homopolymer max: 5
- Junction shift: -3 to +3 from center

## T4RNL2 Protocol

T4 RNA Ligase 2 protocol for RNA-templated ligation.

**Junction logic:** Identical to KOD — purine preference at the -1 position.

**Discriminatory ribonucleotide:** Single rN at the 3' end, same as KOD. The design logic is identical; the only difference from KOD is the ligase enzyme used in the wet-lab experiment.

**When to use:** When your experimental protocol uses T4 RNA Ligase 2 instead of KOD polymerase. The probe design is identical, but selecting the correct protocol ensures the output metadata and preset defaults match your workflow.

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
