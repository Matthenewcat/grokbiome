"""Local trait table. Missing traits stay unknown; nothing is inferred."""

from __future__ import annotations

import json
from pathlib import Path

from grokbiome.names import name_keys

DATA_PATH = Path(__file__).resolve().parent / "data" / "traits" / "traits.jsonl"
TRAIT_FIELDS = (
    "gram_stain",
    "oxygen_tolerance",
    "habitat_human",
    "pathogenicity",
    "scfa",
    "spore_forming",
    "motility",
)


def load_traits(path: Path | None = None) -> dict[str, dict]:
    trait_path = path or DATA_PATH
    if not trait_path.exists():
        return {}
    index: dict[str, dict] = {}
    with trait_path.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            record = json.loads(line)
            for key in name_keys(record["name"]):
                index[key] = record
    return index


def trait_view(name: str, index: dict[str, dict]) -> dict[str, str]:
    record = None
    for key in name_keys(name):
        if key in index:
            record = index[key]
            break
    view = {}
    for field in TRAIT_FIELDS:
        value = None if record is None else record.get(field)
        view[field] = "unknown" if value in (None, "") else str(value)
    view["provenance"] = "unknown" if record is None else str(record.get("provenance") or "unknown")
    view["source_url"] = "unknown" if record is None else str(record.get("source_url") or "unknown")
    return view
