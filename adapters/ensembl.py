"""Ensembl REST API adapter."""
from __future__ import annotations
import json
import logging
import urllib.error
import urllib.request
from pathlib import Path
from adapters.base import TranscriptAdapter, TranscriptRecord

log = logging.getLogger(__name__)
CACHE_DIR = Path(__file__).parent.parent / ".cache" / "ensembl"


class EnsemblAdapter(TranscriptAdapter):
    BASE_URL = "https://rest.ensembl.org"

    def __init__(self):
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def fetch_by_gene(self, gene_symbol: str, species: str = "Homo sapiens") -> list[TranscriptRecord]:
        # Include species in cache key to avoid cross-species collisions
        cache_key = f"gene_{species}_{gene_symbol}"
        cached = self._check_cache(cache_key)
        if cached:
            return cached
        try:
            sp = species.lower().replace(" ", "_")
            url = f"{self.BASE_URL}/lookup/symbol/{sp}/{gene_symbol}?expand=1;content-type=application/json"
            req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=15) as resp:
                data = json.loads(resp.read())

            records = []
            for t in data.get("Transcript", []):
                tid = t.get("id", "")
                # Fetch sequence
                seq_url = f"{self.BASE_URL}/sequence/id/{tid}?type=cdna;content-type=application/json"
                req2 = urllib.request.Request(seq_url, headers={"Content-Type": "application/json"})
                with urllib.request.urlopen(req2, timeout=15) as resp2:
                    seq_data = json.loads(resp2.read())
                records.append(TranscriptRecord(
                    transcript_id=tid,
                    gene_symbol=gene_symbol,
                    species=species,
                    sequence=seq_data.get("seq", ""),
                    source="Ensembl",
                    description=t.get("display_name", ""),
                ))
            self._write_cache(cache_key, records)
            return records
        except urllib.error.HTTPError as e:
            if e.code == 429:
                log.warning(f"Ensembl rate limited for {gene_symbol}, try again later")
            else:
                log.error(f"Ensembl HTTP {e.code} for {gene_symbol}: {e.reason}")
            return []
        except urllib.error.URLError as e:
            log.error(f"Ensembl network error for {gene_symbol}: {e}")
            return []
        except (json.JSONDecodeError, KeyError) as e:
            log.error(f"Ensembl response parse error for {gene_symbol}: {e}")
            return []
        except Exception as e:
            log.error(f"Ensembl unexpected error for {gene_symbol}: {type(e).__name__}: {e}")
            return []

    def fetch_by_id(self, transcript_id: str) -> TranscriptRecord | None:
        cached = self._check_cache(f"id_{transcript_id}")
        if cached:
            return cached[0]
        try:
            url = f"{self.BASE_URL}/sequence/id/{transcript_id}?type=cdna;content-type=application/json"
            req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=15) as resp:
                data = json.loads(resp.read())
            tr = TranscriptRecord(
                transcript_id=transcript_id,
                gene_symbol="",
                species="",
                sequence=data.get("seq", ""),
                source="Ensembl",
            )
            self._write_cache(f"id_{transcript_id}", [tr])
            return tr
        except urllib.error.HTTPError as e:
            if e.code == 429:
                log.warning(f"Ensembl rate limited for {transcript_id}")
            else:
                log.error(f"Ensembl HTTP {e.code} for {transcript_id}: {e.reason}")
            return None
        except urllib.error.URLError as e:
            log.error(f"Ensembl network error for {transcript_id}: {e}")
            return None
        except (json.JSONDecodeError, KeyError) as e:
            log.error(f"Ensembl parse error for {transcript_id}: {e}")
            return None
        except Exception as e:
            log.error(f"Ensembl unexpected error for {transcript_id}: {type(e).__name__}: {e}")
            return None

    def is_available(self) -> bool:
        return True  # REST API, no local deps

    def _check_cache(self, key):
        path = CACHE_DIR / f"{key}.json"
        if path.exists():
            from dataclasses import asdict
            data = json.loads(path.read_text())
            return [TranscriptRecord(**r) for r in data]
        return None

    def _write_cache(self, key, records):
        from dataclasses import asdict
        path = CACHE_DIR / f"{key}.json"
        path.write_text(json.dumps([asdict(r) for r in records]))
