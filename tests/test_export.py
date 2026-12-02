"""Tests for export functionality (CSV, TSV, IDT)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import csv
import tempfile
from pathlib import Path

from data.models import (
    ProbeCandidate,
    ProbeScore,
    ProbeTarget,
    Protocol,
    ProvenanceMetadata,
    QCReport,
)
from export.csv_export import COLUMNS, export_csv, export_tsv
from export.idt_export import barcode_problems, closest_pair, export_idt_order

# One barcode per gene: the IDT export refuses two probes that share one, because
# their signals could not be told apart after synthesis.
_GENE_BARCODES = {
    "KRAS": "CCCCCCCCCCCC",
    "TP53": "AAAACCCCGGGG",
    "EGFR": "TTTTCCCCGGGG",
    "BRCA1": "GGGGCCCCAAAA",
}


def _make_test_candidate(protocol=Protocol.KOD, gene="KRAS", lbar_seq=None):
    """Create a test ProbeCandidate."""
    target = ProbeTarget(
        gene_symbol=gene,
        transcript_id="NM_001",
        mrna_sequence="ATGATGATGATGATGATGATGATGATG",
        target_start=0,
        target_end=28,
        variant_pos=5,
        variant_ref="G",
        variant_alt="A",
        is_control=False,
    )
    return ProbeCandidate(
        target=target,
        arm5="ATCGATCGATCG",
        arm3="GATCGATCGATC",
        junction_pos=20,
        junction_shift=0,
        lbar_id="LBar1",
        lbar_seq=lbar_seq or _GENE_BARCODES.get(gene, "CCCCCCCCCCCC"),
        anchor_name="Anchor1",
        anchor_seq="AGATCTGACTGA",
        rn_bases="rA" if protocol != Protocol.SCRINSHOT else "",
        protocol=protocol,
        arm5_tm=58.5,
        arm3_tm=59.2,
        arm5_gc=0.5,
        arm3_gc=0.5,
        full_sequence="GATCGATCGATCCCCCCCCCCCCCAGATCTGACTGAATCGATCGATCG",
        idt_notation="/5Phos/GATCGATCGATCCCCCCCCCCCCCAGATCTGACTGAATCGATCGATCG rA"
        if protocol != Protocol.SCRINSHOT
        else "/5Phos/GATCGATCGATCCCCCCCCCCCCCAGATCTGACTGAATCGATCGATCG",
        total_length=50,
        score=ProbeScore(
            tm_balance=0.9,
            gc_content=0.8,
            junction_quality=0.85,
            specificity=0.7,
            structure=0.75,
            total=0.81,
        ),
        qc_report=QCReport(
            kmer_pass=True,
            kmer_hits_arm5=0,
            kmer_hits_arm3=0,
            blast_pass=True,
            blast_hits=0,
            hairpin_pass=True,
            hairpin_dg=-2.5,
        ),
        provenance=ProvenanceMetadata(
            app_version="2.0.0",
            restraints_hash="abc123",
            restraints_profile_id="kod_sop",
            design_timestamp="2026-03-16T12:00:00Z",
        ),
    )


class TestCSVExport:
    """Test CSV export functionality."""

    def test_export_csv_creates_file(self):
        """export_csv should create a file."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]
            path = Path(tmpdir) / "test.csv"

            export_csv(candidates, path)

            assert path.exists(), "CSV file should be created"
            assert path.stat().st_size > 0, "CSV file should not be empty"

    def test_export_csv_has_header(self):
        """CSV should start with header row."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]
            path = Path(tmpdir) / "test.csv"

            export_csv(candidates, path)

            with open(path) as f:
                reader = csv.reader(f)
                header = next(reader)
                assert header == COLUMNS, f"Header mismatch. Expected {COLUMNS}, got {header}"

    def test_export_csv_expected_columns(self):
        """CSV should have all expected columns."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]
            path = Path(tmpdir) / "test.csv"

            export_csv(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                # Check that key columns exist
                assert "gene" in row
                assert "arm5_seq" in row
                assert "arm3_seq" in row
                assert "idt_notation" in row
                assert "score_total" in row

    def test_export_csv_candidate_data(self):
        """CSV rows should contain candidate data."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(gene="TP53")
            candidates = [candidate]
            path = Path(tmpdir) / "test.csv"

            export_csv(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                assert row["gene"] == "TP53"
                assert row["arm5_seq"] == "ATCGATCGATCG"
                assert row["arm3_seq"] == "GATCGATCGATC"
                assert "KOD" in row["protocol"]

    def test_export_csv_multiple_candidates(self):
        """CSV should handle multiple candidates."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [
                _make_test_candidate(gene="KRAS"),
                _make_test_candidate(gene="TP53", protocol=Protocol.T4RNL2),
                _make_test_candidate(gene="EGFR", protocol=Protocol.SCRINSHOT),
            ]
            path = Path(tmpdir) / "test.csv"

            export_csv(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                rows = list(reader)
                assert len(rows) == 3, f"Should have 3 data rows, got {len(rows)}"
                assert rows[0]["gene"] == "KRAS"
                assert rows[1]["gene"] == "TP53"
                assert rows[2]["gene"] == "EGFR"

    def test_export_csv_empty_candidates(self):
        """CSV with empty candidates should only have header."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = []
            path = Path(tmpdir) / "test.csv"

            export_csv(candidates, path)

            with open(path) as f:
                reader = csv.reader(f)
                header = next(reader)
                assert header == COLUMNS
                # No more rows
                assert next(reader, None) is None


def test_fasta_keeps_the_rn_as_a_readable_base(tmp_path):
    """REGRESSION: the CLI's FASTA dropped the 3' rN, and the app's wrote "ACGT rG", which
    FASTA readers turn into "ACGTrG": two bases, the first an ambiguous R."""
    from Bio import SeqIO

    from export.csv_export import export_fasta

    kod = [_make_test_candidate(Protocol.KOD), _make_test_candidate(Protocol.KOD)]
    scr = _make_test_candidate(Protocol.SCRINSHOT)
    path = tmp_path / "p.fa"
    export_fasta(kod + [scr], path)
    recs = list(SeqIO.parse(path, "fasta"))
    rn = kod[0].rn_bases
    assert rn and recs[0].description.endswith(f"|3prime={rn}")
    assert str(recs[0].seq) == kod[0].full_sequence + rn[1]  # one base, the probe's real 3' end
    assert str(recs[2].seq) == scr.full_sequence and "3prime" not in recs[2].description
    assert len({r.id for r in recs}) == 3  # two probes of one gene still get two names


class TestTSVExport:
    """Test TSV export functionality."""

    def test_export_tsv_uses_tab_separator(self):
        """TSV should use tab separator instead of comma."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]
            path = Path(tmpdir) / "test.tsv"

            export_tsv(candidates, path)

            with open(path) as f:
                first_line = f.readline()
                # Should have tabs
                assert "\t" in first_line, "TSV should have tab separators"
                # Should NOT have comma as main separator
                assert first_line.count("\t") >= 10, "Should have many tab-separated columns"

    def test_export_tsv_same_columns_as_csv(self):
        """TSV should have same columns as CSV."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]

            csv_path = Path(tmpdir) / "test.csv"
            tsv_path = Path(tmpdir) / "test.tsv"

            export_csv(candidates, csv_path)
            export_tsv(candidates, tsv_path)

            with open(csv_path) as f:
                csv_header = next(csv.reader(f))
            with open(tsv_path) as f:
                tsv_header = next(csv.reader(f, delimiter="\t"))

            assert csv_header == tsv_header, "CSV and TSV should have same columns"

    def test_export_tsv_preserves_data(self):
        """TSV should preserve candidate data correctly."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(gene="BRCA1")
            candidates = [candidate]
            path = Path(tmpdir) / "test.tsv"

            export_tsv(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f, delimiter="\t")
                row = next(reader)
                assert row["gene"] == "BRCA1"


class TestIDTExport:
    """Test IDT order sheet export."""

    def test_export_idt_order_creates_file(self):
        """export_idt_order should create a file."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            assert path.exists(), "IDT order file should be created"
            assert path.stat().st_size > 0, "IDT order file should not be empty"

    def test_export_idt_order_has_expected_columns(self):
        """IDT order should have Name, Sequence, Scale, Purification, Product Type."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [_make_test_candidate()]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                expected_keys = {
                    "Name",
                    "Sequence",
                    "Scale",
                    "Purification",
                    "Product Type",
                    "Is Control",
                }
                actual_keys = set(row.keys())
                assert expected_keys.issubset(actual_keys), (
                    f"Missing columns. Expected {expected_keys}, got {actual_keys}"
                )

    def test_export_idt_order_kod_protocol(self):
        """KOD protocol should be "Ultramer RNA Oligo"."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(protocol=Protocol.KOD)
            candidates = [candidate]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                assert row["Product Type"] == "Ultramer RNA Oligo", (
                    f"KOD should be RNA Oligo, got {row['Product Type']}"
                )

    def test_export_idt_order_t4rnl2_protocol(self):
        """T4RNL2 protocol should be "Ultramer RNA Oligo"."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(protocol=Protocol.T4RNL2)
            candidates = [candidate]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                assert row["Product Type"] == "Ultramer RNA Oligo", (
                    f"T4RNL2 should be RNA Oligo, got {row['Product Type']}"
                )

    def test_export_idt_order_scrinshot_protocol(self):
        """SCRINSHOT protocol should be "DNA Ultramer"."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(protocol=Protocol.SCRINSHOT)
            candidates = [candidate]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                assert row["Product Type"] == "DNA Ultramer", (
                    f"SCRINSHOT should be DNA Ultramer, got {row['Product Type']}"
                )

    def test_export_idt_order_kod_has_5phos_prefix(self):
        """KOD sequence should have /5Phos/ prefix."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(protocol=Protocol.KOD)
            candidates = [candidate]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                sequence = row["Sequence"]
                assert sequence.startswith("/5Phos/"), (
                    f"KOD sequence should start with /5Phos/, got {sequence[:20]}"
                )

    def test_export_idt_order_scrinshot_has_5phos_prefix(self):
        """SCRINSHOT sequence should have /5Phos/ prefix."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidate = _make_test_candidate(protocol=Protocol.SCRINSHOT)
            candidates = [candidate]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                sequence = row["Sequence"]
                assert sequence.startswith("/5Phos/"), (
                    f"SCRINSHOT sequence should start with /5Phos/, got {sequence[:20]}"
                )

    def test_export_idt_order_control_naming(self):
        """Control probes should have CTRL_ prefix in name."""
        with tempfile.TemporaryDirectory() as tmpdir:
            # Create a control candidate
            target = ProbeTarget(
                gene_symbol="GAPDH",
                transcript_id="NM_001",
                mrna_sequence="ATGATGATGATGATGATGATGATGATG",
                target_start=0,
                target_end=28,
                is_control=True,
            )
            candidate = ProbeCandidate(
                target=target,
                arm5="ATCGATCGATCG",
                arm3="GATCGATCGATC",
                junction_pos=20,
                junction_shift=0,
                protocol=Protocol.KOD,
                score=ProbeScore(total=0.85),
                qc_report=QCReport(),
            )
            candidates = [candidate]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                row = next(reader)
                assert row["Name"].startswith("CTRL_"), (
                    f"Control probe name should start with CTRL_, got {row['Name']}"
                )
                assert row["Is Control"] == "True"

    def test_export_idt_order_multiple_candidates(self):
        """IDT order should handle multiple candidates."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = [
                _make_test_candidate(gene="KRAS", protocol=Protocol.KOD),
                _make_test_candidate(gene="TP53", protocol=Protocol.T4RNL2),
                _make_test_candidate(gene="EGFR", protocol=Protocol.SCRINSHOT),
            ]
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                rows = list(reader)
                assert len(rows) == 3, f"Should have 3 rows, got {len(rows)}"
                assert "KRAS" in rows[0]["Name"]
                assert "TP53" in rows[1]["Name"]
                assert "EGFR" in rows[2]["Name"]

    def test_export_idt_order_empty_candidates(self):
        """IDT order with empty candidates should only have header."""
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates = []
            path = Path(tmpdir) / "idt_order.csv"

            export_idt_order(candidates, path)

            with open(path) as f:
                reader = csv.DictReader(f)
                rows = list(reader)
                assert len(rows) == 0, "Empty candidate list should have no data rows"


def test_barcode_problems_each_kind():
    got = barcode_problems(
        [
            ("A", "ACGTACGTAC"),
            ("B", ""),
            ("C", "ACGTNCGTAC"),
            ("D", "ACGTACGT"),
            ("E", "ACGTACGTAC"),
            ("F", "TTTTTTTTTT"),
        ]
    )
    assert got["B"] == "Empty"
    assert got["C"] == "Only A, C, G, T allowed"
    assert got["D"] == "Length 8, others 10"
    assert got["A"] == "Duplicate of E"
    assert got["E"] == "Duplicate of A"
    assert got["F"] == ""


def test_barcode_problems_empty_input():
    assert barcode_problems([]) == {}
    assert barcode_problems([("A", "")]) == {"A": "Empty"}


def test_closest_pair():
    seqs = {"A": "AAAA", "B": "AAAT", "C": "TTTT", "D": "", "E": "AA"}
    assert closest_pair(seqs) == (1, "A", "B")
    assert closest_pair({"A": "AAAA"}) is None
    assert closest_pair({"A": "AAAA", "B": "AA", "C": ""}) is None
