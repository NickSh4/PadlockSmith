"""Base adapter interface for transcript retrieval."""
from __future__ import annotations
from abc import ABC, abstractmethod
from dataclasses import dataclass


@dataclass
class TranscriptRecord:
    transcript_id: str
    gene_symbol: str
    species: str
    sequence: str  # mRNA 5'->3'
    source: str  # e.g. "NCBI", "Ensembl"
    description: str = ""


class TranscriptAdapter(ABC):
    @abstractmethod
    def fetch_by_gene(self, gene_symbol: str, species: str = "Homo sapiens") -> list[TranscriptRecord]:
        ...

    @abstractmethod
    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        ...

    @abstractmethod
    def is_available(self) -> bool:
        ...
