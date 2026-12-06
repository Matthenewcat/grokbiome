"""Normalize taxonomic labels from profiles, synonyms, and NCBI names."""

from __future__ import annotations

import re

_CANDIDATUS = re.compile(r"^(?:candidatus|ca\.)\s+", re.IGNORECASE)
_EX_AUTHOR = re.compile(r"\s*\(ex\b[^)]*\)\s*$", re.IGNORECASE)
_STRAIN = re.compile(
    r"\s+(?:strain|dsm|csur|atcc|jcm|cect|nctc|lmg|cip|ccug|nbrc)\b.*$",
    re.IGNORECASE,
)
_BINOMIAL_WORD = re.compile(r"[A-Za-z][A-Za-z0-9-]*$")


def normalize_name(name: str) -> str:
    """Return a cleaned label, still possibly longer than a binomial."""
    raw = name.strip()
    if "|" in raw or re.search(r"(?:^|[|])[kpcofgs]__", raw):
        species = ""
        for part in raw.split("|"):
            part = part.strip()
            if part.startswith("s__") or part.startswith("t__"):
                species = part.split("__", 1)[1]
        if species:
            raw = species
    elif "__" in raw:
        raw = raw.split("__", 1)[-1]
    text = raw.replace("_", " ").replace("[", "").replace("]", "")
    text = text.strip().strip("\"'`")
    text = _EX_AUTHOR.sub("", text)
    text = _STRAIN.sub("", text)
    text = re.sub(r"\s+", " ", text).strip(" ,;")
    return text


def binomial(name: str) -> str:
    """Genus plus species epithet, without a Candidatus prefix."""
    text = _CANDIDATUS.sub("", normalize_name(name))
    parts = text.split()
    if len(parts) >= 2 and _BINOMIAL_WORD.match(parts[0]) and _BINOMIAL_WORD.match(parts[1]):
        return f"{parts[0]} {parts[1]}"
    return text


def name_keys(name: str) -> set[str]:
    """Case-folded keys used to match synonyms, Candidatus labels, and binomials."""
    raw = normalize_name(name)
    keys: set[str] = set()
    if raw:
        keys.add(raw.casefold())
    bare = _CANDIDATUS.sub("", raw)
    if bare:
        keys.add(bare.casefold())
        bino = binomial(bare)
        if bino:
            keys.add(bino.casefold())
    return {key for key in keys if key}


def genus_of(name: str) -> str | None:
    parts = binomial(name).split()
    if len(parts) >= 2:
        return parts[0]
    return None
