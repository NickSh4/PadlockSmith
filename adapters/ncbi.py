"""NCBI RefSeq adapter using Biopython Entrez."""
from __future__ import annotations
import json
import logging
from pathlib import Path
from adapters.base import TranscriptAdapter, TranscriptRecord

log = logging.getLogger(__name__)
CACHE_DIR = Path(__file__).parent.parent / ".cache" / "ncbi"

# NCBI recommends max 3 requests/second; timeout prevents indefinite hangs
_ENTREZ_TIMEOUT = 30  # seconds


class NCBIRefSeqAdapter(TranscriptAdapter):
    def __init__(self, email: str = "user@example.com"):
        self.email = email
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def fetch_by_gene(self, gene_symbol: str, species: str = "Homo sapiens") -> list[TranscriptRecord]:
        # Include species in cache key to avoid cross-species collisions
        cache_key = f"gene_{species}_{gene_symbol}"
        cached = self._check_cache(cache_key)
        if cached:
            return cached
        try:
            from Bio import Entrez, SeqIO
            Entrez.email = self.email
            # Search for RefSeq mRNA
            org = species.replace(" ", "+")
            query = f"{gene_symbol}[Gene Name] AND {org}[Organism] AND RefSeq[Filter] AND mRNA[Filter]"
            handle = Entrez.esearch(db="nucleotide", term=query, retmax=10)
            result = Entrez.read(handle)
            handle.close()

            ids = result.get("IdList", [])
            if not ids:
                return []

            records = []
            handle = Entrez.efetch(db="nucleotide", id=ids, rettype="fasta", retmode="text")
            for rec in SeqIO.parse(handle, "fasta"):
                tr = TranscriptRecord(
                    transcript_id=rec.id,
                    gene_symbol=gene_symbol,
                    species=species,
                    sequence=str(rec.seq),
                    source="NCBI",
                    description=rec.description,
                )
                records.append(tr)
            handle.close()
            self._write_cache(cache_key, records)
            return records
        except ImportError:
            log.error("Biopython not installed — cannot use NCBI adapter")
            return []
        except OSError as e:
            log.error(f"NCBI network error for {gene_symbol}: {e}")
            return []
        except Exception as e:
            log.error(f"NCBI unexpected error for {gene_symbol}: {type(e).__name__}: {e}")
            return []

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        cached = self._check_cache(f"id_{transcript_id}")
        if cached:
            return cached[0]
        try:
            from Bio import Entrez, SeqIO
            Entrez.email = self.email
            handle = Entrez.efetch(db="nucleotide", id=transcript_id, rettype="fasta", retmode="text")
            rec = next(SeqIO.parse(handle, "fasta"))
            handle.close()
            tr = TranscriptRecord(
                transcript_id=rec.id,
                gene_symbol="",
                species="",
                sequence=str(rec.seq),
                source="NCBI",
                description=rec.description,
            )
            self._write_cache(f"id_{transcript_id}", [tr])
            return tr
        except ImportError:
            log.error("Biopython not installed — cannot use NCBI adapter")
            return None
        except OSError as e:
            log.error(f"NCBI network error for {transcript_id}: {e}")
            return None
        except StopIteration:
            log.warning(f"NCBI returned no records for {transcript_id}")
            return None
        except Exception as e:
            log.error(f"NCBI unexpected error for {transcript_id}: {type(e).__name__}: {e}")
            return None

    def is_available(self) -> bool:
        try:
            from Bio import Entrez
            return True
        except ImportError:
            return False

    def _check_cache(self, key: str):
        path = CACHE_DIR / f"{key}.json"
        if path.exists():
            data = json.loads(path.read_text())
            return [TranscriptRecord(**r) for r in data]
        return None

    def _write_cache(self, key, records):
        from dataclasses import asdict
        path = CACHE_DIR / f"{key}.json"
        path.write_text(json.dumps([asdict(r) for r in records]))
