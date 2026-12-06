"""Rank authors of IHUMI culturomics species descriptions.

A species is in scope when team is IHUMI and culturomics_flag is yes. For each
species, announcement and full-description papers are taken from the Europe
PMC cache. When the current name is not in a title, the basonym, binomial
synonyms, and the stored protologue DOI are searched as well. Validation lists
are not counted.

First and last author are the ends of each paper's author list. A person is
counted once per species. A single-author paper counts as both positions.
Accents, hyphens, and initials are folded (Lagier J.-C. and Jean-Christophe
Lagier become Lagier JC). A shorter initials form is merged only when exactly
one longer form of that surname begins with it.
"""

from __future__ import annotations

import csv
import json
import re
import sys
import time
import unicodedata
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from verify_species_articles import classify, journal_of, plain  # noqa: E402

CACHE = ROOT / "data" / "teams" / ".cache" / "verify"
EXTRA = ROOT / "data" / "teams" / ".cache" / "author_extra"
SPECIES_TSV = ROOT / "data" / "teams" / "culturomics_species_by_team.tsv"
LIB = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
OUT = ROOT / "data" / "teams" / "ihumi_top_authors.tsv"
NOTE = ROOT / "data" / "teams" / "ihumi_top_authors_note.txt"
UA = {"User-Agent": "grokbiome/0.1 (IHUMI author ranking; https://github.com/Matthenewcat/grokbiome)"}
PARTICLES = {"de", "di", "du", "la", "le", "van", "von", "da", "del", "della"}
# Europe PMC swapped lastName and firstName on a few SIGS records
# ("Didier R" with firstName Raoult). Only these surnames are corrected.
KNOWN_SURNAMES = {
    "raoult", "fournier", "lagier", "million", "khelaifia", "fenollar",
    "dubourg", "desnues", "sokhna", "cadoret", "mediannikov", "lo",
}
# Spellings confirmed against the type strain in the protologue.
SPELLING = {
    "halopiger goleimassiliensis": ["Halopiger goleamassiliensis"],
    "bacillus massiligabonensis": ["Bacillus massiliogabonensis"],
}


def fold(text: str) -> str:
    text = unicodedata.normalize("NFKD", text or "")
    text = "".join(char for char in text if not unicodedata.combining(char))
    text = text.replace("-", " ").replace(".", " ").replace("'", " ")
    return re.sub(r"\s+", " ", text).strip()


def nice_surname(surname: str) -> str:
    parts = []
    for index, token in enumerate(surname.split()):
        low = token.casefold()
        if index and low in PARTICLES:
            parts.append(low)
        else:
            parts.append(low[:1].upper() + low[1:])
    return " ".join(parts)


def canonical(name: str) -> str:
    tokens = fold(name).split()
    initials: list[str] = []
    while len(tokens) > 1 and tokens[-1].isalpha() and tokens[-1] == tokens[-1].upper() and len(tokens[-1]) <= 4:
        initials.append(tokens.pop())
    initials_s = "".join(reversed(initials))
    if initials_s and tokens:
        return f"{nice_surname(' '.join(tokens))} {initials_s.upper()}"
    if len(tokens) >= 2 and any(char.islower() for char in tokens[-1]):
        surname = tokens[-1]
        given = "".join(token[0].upper() for token in tokens[:-1] if token[:1].isalpha())
        if given:
            return f"{nice_surname(surname)} {given}"
    return nice_surname(" ".join(tokens))


def split_authors(author_string: str) -> list[str]:
    parts = [part.strip() for part in (author_string or "").split(",")]
    return [part for part in parts if part and "et al" not in part.casefold()]


def _person(item: dict) -> str:
    last = plain(item.get("lastName"))
    first = plain(item.get("firstName"))
    initials = plain(item.get("initials"))
    if first and last and first.split()[0].casefold() in KNOWN_SURNAMES and last.casefold() not in KNOWN_SURNAMES:
        surname = first.split()[-1]
        given = "".join(part[0] for part in last.split() if part[:1].isalpha())
        return f"{surname} {given.upper()}" if given else surname
    if last and initials:
        return f"{last} {initials}"
    return plain(item.get("fullName"))


def authors_of(hit: dict) -> str:
    listing = (hit.get("authorList") or {}).get("author") or []
    if isinstance(listing, dict):
        listing = [listing]
    if listing and all(item.get("lastName") and item.get("fullName") for item in listing):
        names = [_person(item) for item in listing]
        names = [name for name in names if name]
        if names:
            return ", ".join(names)
    return plain(hit.get("authorString") or hit.get("authors"))


def slug_of(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", name.casefold()).strip("-")


def binomial(name: str) -> str:
    name = re.sub(r"\s*\(ex\b.*", "", name or "").strip()
    name = name.replace("[", "").replace("]", "")
    name = re.sub(r"^Candidatus\s+", "", name, flags=re.I).strip()
    return re.sub(r"\s+", " ", name)


def is_binomial(name: str) -> bool:
    words = (name or "").split()
    if len(words) != 2:
        return False
    if any(token.casefold() in {"sp.", "sp", "bacterium"} for token in words):
        return False
    if words[0].startswith("s__") or words[0][:1].islower():
        return False
    return words[1][:1].islower() or words[1][:1].isalpha()


def _get(url: str) -> bytes:
    delay = 1.0
    last: Exception | None = None
    for _ in range(4):
        try:
            request = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(request, timeout=40) as response:
                return response.read()
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(delay)
            delay *= 2
    raise RuntimeError(str(last))


def paper_from_hit(hit: dict) -> dict:
    return {
        "doi": hit.get("doi") or "",
        "pmid": hit.get("pmid") or "",
        "year": hit.get("pubYear") or "",
        "date": (hit.get("firstPublicationDate") or "")[:10],
        "title": plain(hit.get("title")),
        "journal": journal_of(hit),
        "authors": authors_of(hit),
        "class": classify(hit),
    }


def search_name(name: str) -> list[dict]:
    query = (
        f'"{name}" AND ("sp. nov" OR "sp nov" OR "genome sequence and description" '
        'OR "new bacterial species" OR "new species" OR taxonogenom)'
    )
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
        + urllib.parse.quote(query)
        + "&format=json&pageSize=20&resultType=core"
    )
    payload = json.loads(_get(url))
    hits = payload.get("resultList", {}).get("result", [])
    token = name.casefold()
    kept = []
    for hit in hits:
        title = plain(hit.get("title")).casefold()
        if token not in title:
            continue
        kept.append(paper_from_hit(hit))
    return kept


def search_doi(doi: str) -> list[dict]:
    if not doi or doi.startswith("10.21203"):
        return []
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
        + urllib.parse.quote(f"DOI:{doi}")
        + "&format=json&pageSize=1&resultType=core"
    )
    payload = json.loads(_get(url))
    hits = payload.get("resultList", {}).get("result", [])
    return [paper_from_hit(hit) for hit in hits[:1]]


def load_library() -> dict[str, dict]:
    records = {}
    for line in LIB.read_text(encoding="utf-8").splitlines():
        if line.strip():
            item = json.loads(line)
            records[item["name"]] = item
    return records


def load_rows() -> list[dict]:
    with SPECIES_TSV.open(encoding="utf-8") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row.get("team") == "IHUMI"]


def candidate_names(species: str, record: dict) -> list[str]:
    names = [binomial(species), species]
    basonym = record.get("basonym") or ""
    if basonym:
        names.append(binomial(basonym))
    for key in list(names):
        names.extend(SPELLING.get(key.casefold(), []))
    for synonym in record.get("synonyms") or []:
        if is_binomial(binomial(synonym)):
            names.append(binomial(synonym))
    seen = []
    for name in names:
        cleaned = name.strip()
        if cleaned and cleaned.casefold() not in {item.casefold() for item in seen}:
            seen.append(cleaned)
    return seen


def cached_papers(species: str) -> list[dict]:
    path = CACHE / f"IHUMI--{slug_of(species)}.json"
    if not path.exists():
        return []
    return json.loads(path.read_text(encoding="utf-8")).get("papers") or []


def title_has(title: str, name: str) -> bool:
    return re.search(r"(?<![A-Za-z])" + re.escape(name) + r"(?![A-Za-z])", title, flags=re.I) is not None


def rejected_title(title: str) -> bool:
    folded = (title or "").casefold()
    return "expression of concern" in folded or "replacement name" in folded


def usable(papers: list[dict], names: list[str]) -> list[dict]:
    kept = []
    seen = set()
    for paper in papers:
        if paper.get("class") not in {"announcement", "full"}:
            continue
        if (paper.get("doi") or "").startswith("10.21203"):
            continue
        if not paper.get("authors") or rejected_title(paper.get("title") or ""):
            continue
        title = paper.get("title") or ""
        if not any(title_has(title, name) for name in names):
            continue
        key = paper.get("doi") or paper.get("title")
        if key in seen:
            continue
        seen.add(key)
        kept.append(paper)
    return kept


def protologue_dois(species_row: dict, record: dict) -> list[str]:
    dois = [
        record.get("protologue_doi") or "",
        record.get("basonym_protologue_doi") or "",
        species_row.get("reference_doi") or "",
    ]
    seen = []
    for doi in dois:
        doi = (doi or "").strip()
        if doi and doi not in seen:
            seen.append(doi)
    return seen


def fetch_one(task: tuple[str, list[str], list[str]]) -> str:
    species, names, dois = task
    path = EXTRA / f"{slug_of(species)}.json"
    if path.exists() and path.stat().st_size > 20:
        return species
    papers: list[dict] = []
    errors = []
    for name in names:
        if name.casefold() == species.casefold():
            continue
        try:
            papers.extend(search_name(name))
        except RuntimeError as exc:
            errors.append(str(exc))
    for doi in dois:
        try:
            papers.extend(search_doi(doi))
        except RuntimeError as exc:
            errors.append(str(exc))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"species": species, "papers": papers, "errors": errors}), encoding="utf-8")
    return species


def needs_extra(species: str, names: list[str]) -> bool:
    return not usable(cached_papers(species), names)


def description_papers(species: str, names: list[str], dois: list[str]) -> list[dict]:
    papers = usable(cached_papers(species), names)
    extra_path = EXTRA / f"{slug_of(species)}.json"
    extra = []
    if extra_path.exists():
        extra = json.loads(extra_path.read_text(encoding="utf-8")).get("papers") or []
    # A stored protologue DOI is a description even when the title uses an older spelling.
    by_doi = {paper.get("doi"): paper for paper in extra if paper.get("doi")}
    for doi in dois:
        paper = by_doi.get(doi)
        if paper and paper.get("class") in {"announcement", "full"} and paper.get("authors") and not rejected_title(paper.get("title") or "") and not (paper.get("doi") or "").startswith("10.21203"):
            if not any((item.get("doi") or item.get("title")) == (paper.get("doi") or paper.get("title")) for item in papers):
                papers.append(paper)
    for paper in usable(extra, names):
        if not any((item.get("doi") or item.get("title")) == (paper.get("doi") or paper.get("title")) for item in papers):
            papers.append(paper)
    return papers


def merge_prefix_variants(names: set[str]) -> dict[str, str]:
    by_surname: dict[str, set[str]] = defaultdict(set)
    mapping: dict[str, str] = {}
    for name in names:
        surname, _, initials = name.rpartition(" ")
        if not surname or not initials.isalpha() or initials != initials.upper():
            mapping[name] = name
            continue
        by_surname[surname].add(initials)
    for surname, forms in by_surname.items():
        ordered = sorted(forms, key=len)
        for short in ordered:
            longer = [item for item in ordered if item != short and item.startswith(short)]
            chosen = longer[0] if len(longer) == 1 else short
            mapping[f"{surname} {short}"] = f"{surname} {chosen}"
    return mapping


def main() -> None:
    library = load_library()
    rows = load_rows()
    tasks = []
    meta = []
    for row in rows:
        if row.get("culturomics_flag") != "yes":
            continue
        record = library.get(row["species"], {})
        names = candidate_names(row["species"], record)
        dois = protologue_dois(row, record)
        meta.append((row, names, dois))
        if needs_extra(row["species"], names):
            tasks.append((row["species"], names, dois))
    print("extra lookups", len(tasks), flush=True)
    if tasks:
        done = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            futures = [pool.submit(fetch_one, task) for task in tasks]
            for future in as_completed(futures):
                future.result()
                done += 1
                if done % 20 == 0:
                    print("extra", done, flush=True)
        print("extra complete", done, flush=True)

    any_pos: dict[str, set[str]] = defaultdict(set)
    first: dict[str, set[str]] = defaultdict(set)
    last: dict[str, set[str]] = defaultdict(set)
    examples: dict[str, str] = {}
    used = []
    omitted = []
    for row, names, dois in meta:
        papers = description_papers(row["species"], names, dois)
        if not papers:
            omitted.append(row["species"])
            continue
        used.append(row["species"])
        for paper in papers:
            authors = [canonical(name) for name in split_authors(paper.get("authors") or "")]
            authors = [name for name in authors if name]
            if not authors:
                continue
            for name in dict.fromkeys(authors):
                any_pos[name].add(row["species"])
                examples.setdefault(name, row["species"])
            first[authors[0]].add(row["species"])
            last[authors[-1]].add(row["species"])

    mapping = merge_prefix_variants(set(any_pos) | set(first) | set(last))
    merged_pairs = sorted({(src, dst) for src, dst in mapping.items() if src != dst})

    def remap(bucket: dict[str, set[str]]) -> dict[str, set[str]]:
        merged: dict[str, set[str]] = defaultdict(set)
        for name, species in bucket.items():
            merged[mapping.get(name, name)].update(species)
        return merged

    any_pos, first, last = remap(any_pos), remap(first), remap(last)
    examples = {mapping.get(name, name): species for name, species in examples.items()}
    ranked = sorted(any_pos, key=lambda name: (-len(any_pos[name]), -len(last[name]), -len(first[name]), name))
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["author", "n_species_any_position", "n_first_author", "n_last_author", "example_species"])
        for name in ranked:
            writer.writerow([name, len(any_pos[name]), len(first[name]), len(last[name]), examples.get(name, "")])
    ambiguous = sum(1 for row in rows if row.get("culturomics_flag") == "ambiguous")
    not_cult = sum(1 for row in rows if row.get("culturomics_flag") == "no")
    lines = [
        f"IHUMI culturomics_flag yes: {len(meta)}",
        f"species with a description paper used in the counts: {len(used)}",
        f"culturomics species omitted because no announcement or full description was found: {len(omitted)}",
        f"ambiguous (undated) IHUMI species excluded from the counts: {ambiguous}",
        f"culturomics_flag no excluded: {not_cult}",
        "Counts are a lower bound for any author of an omitted species.",
        "Omitted species:",
        "; ".join(sorted(omitted)),
        "Name merges:",
        "; ".join(f"{src} -> {dst}" for src, dst in merged_pairs) or "(none)",
    ]
    NOTE.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines[:6]))
    print("authors", len(ranked))
    for name in ranked[:12]:
        print(f"{name}\t{len(any_pos[name])}\t{len(first[name])}\t{len(last[name])}\t{examples.get(name, '')}")


if __name__ == "__main__":
    main()
