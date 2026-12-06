"""Load the bundled culturomics library and resolve synonyms to one record."""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from grokbiome.names import genus_of, name_keys

DATA_DIR = Path(__file__).resolve().parent / "data"
SPECIES_PATH = DATA_DIR / "culturomics" / "species.jsonl"


@dataclass(frozen=True)
class CulturomicsLibrary:
    records: tuple[dict, ...]
    by_name: dict[str, dict]
    index: dict[str, str]

    def get(self, name: str) -> dict | None:
        keys = name_keys(name)
        hits = {self.index[key] for key in keys if key in self.index}
        if not hits:
            return None
        if len(hits) == 1:
            return self.by_name[next(iter(hits))]
        for key in keys:
            if key in self.by_name:
                return self.by_name[key]
        return self.by_name[sorted(hits)[0]]

    def is_culturomics(self, name: str) -> bool:
        return self.get(name) is not None

    def canonical(self, name: str) -> str | None:
        record = self.get(name)
        return None if record is None else str(record["name"])


def load_library(path: Path | None = None) -> CulturomicsLibrary:
    species_path = path or SPECIES_PATH
    records = []
    with species_path.open() as handle:
        for line in handle:
            line = line.strip()
            if line:
                records.append(json.loads(line))
    by_name = {}
    index: dict[str, str] = {}
    for record in records:
        canonical = str(record["name"])
        by_name[canonical.casefold()] = record
        labels = [canonical, record.get("basonym"), record.get("seed_name"), *(record.get("synonyms") or [])]
        for label in labels:
            if not label:
                continue
            for key in name_keys(str(label)):
                index.setdefault(key, canonical.casefold())
        genus = record.get("genus") or genus_of(canonical)
        if genus:
            record["genus"] = genus
    return CulturomicsLibrary(tuple(records), by_name, index)


@lru_cache(maxsize=1)
def default_library() -> CulturomicsLibrary:
    return load_library()
