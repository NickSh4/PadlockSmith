"""Local FASTA file adapter."""
from __future__ import annotations
from pathlib import Path
from adapters.base import TranscriptAdapter, TranscriptRecord


class LocalFastaAdapter(TranscriptAdapter):
    def __init__(self, fasta_path: str = ""):
        self.fasta_path = fasta_path
        self._records: dict[str, TranscriptRecord] | None = None

    def _load(self):
        if self._records is not None:
            return
        self._records = {}
        if not self.fasta_path or not Path(self.fasta_path).exists():
            return
        path = Path(self.fasta_path)
        current_id = ""
        current_desc = ""
        current_seq = []
        for line in path.read_text().splitlines():
            line = line.strip()
            if line.startswith(">"):
                if current_id and current_seq:
                    self._records[current_id] = TranscriptRecord(
                        transcript_id=current_id,
                        gene_symbol=current_id.split("|")[0] if "|" in current_id else current_id,
                        species="",
                        sequence="".join(current_seq),
                        source="Local_FASTA",
                        description=current_desc,
                    )
                parts = line[1:].split(None, 1)
                current_id = parts[0] if parts else ""
                current_desc = parts[1] if len(parts) > 1 else ""
                current_seq = []
            else:
                current_seq.append(line.upper())
        if current_id and current_seq:
            self._records[current_id] = TranscriptRecord(
                transcript_id=current_id,
                gene_symbol=current_id.split("|")[0] if "|" in current_id else current_id,
                species="",
                sequence="".join(current_seq),
                source="Local_FASTA",
                description=current_desc,
            )

    def fetch_by_gene(self, gene_symbol: str, species: str = "") -> list[TranscriptRecord]:
        self._load()
        return [r for r in self._records.values()
                if gene_symbol.upper() in r.gene_symbol.upper() or
                gene_symbol.upper() in r.transcript_id.upper()]

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        self._load()
        return self._records.get(transcript_id)

    def is_available(self) -> bool:
        return bool(self.fasta_path) and Path(self.fasta_path).exists()
