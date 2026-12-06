"""Finish the article-by-article check of every species in the team catalogue.

Uses the Europe PMC cache, open full text when PMC has it, the parsed IJSEM
lists, and NCBI/ENA for species that still have no 16S date. LPSN HTML is not
downloaded. A stored field is changed only when the article or INSDC supports
the new value. Culturomics flags move only for IHUMI rows that were undated
and now have a deposit date, using the existing 2011-12-02 cutoff.
"""

from __future__ import annotations

import csv
import html
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ihumi_top_authors import binomial, candidate_names, protologue_dois  # noqa: E402
from verify_species_articles import TEAM_SIGNALS, classify, ena_dates, journal_of, plain  # noqa: E402

TEAMS = ROOT / "data" / "teams"
SPECIES_TSV = TEAMS / "culturomics_species_by_team.tsv"
LIB = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
INDEX = ROOT / "data" / "validation_lists" / "ijsem_validation_index.tsv"
CACHE = TEAMS / ".cache" / "verify"
EXTRA = TEAMS / ".cache" / "author_extra"
MORE = TEAMS / ".cache" / "verify_more"
XML_DIR = TEAMS / ".cache" / "fulltext"
PMC_PATH = TEAMS / ".cache" / "pmc_ids.json"
NCBI_DIR = TEAMS / ".cache" / "ncbi_16s"
UA = {"User-Agent": "grokbiome/0.1 (species verification; https://github.com/Matthenewcat/grokbiome)"}
CUTOFF = "2011-12-02"
ORDER = ["IHUMI", "CLAVEL", "WANG", "SOMMER", "HONDA", "FISCHBACH", "SEOUL", "BGI", "LAWLEY", "POYET", "LIU", "BAE", "KRIBB"]
LABELS = {
    "IHUMI": "IHUMI",
    "CLAVEL": "Clavel (Aachen)",
    "WANG": "Wang (Columbia)",
    "SOMMER": "Sommer (DTU)",
    "HONDA": "Honda (Keio/RIKEN)",
    "FISCHBACH": "Fischbach (Stanford)",
    "SEOUL": "Seoul (Huh/Park/Yeo)",
    "BGI": "BGI (Zou/Xiao/Kristiansen)",
    "LAWLEY": "Lawley/Forster (Sanger)",
    "POYET": "Poyet (BIO-ML)",
    "LIU": "Liu (hGMB)",
    "BAE": "Bae (Kyung Hee)",
    "KRIBB": "KRIBB/KCTC",
}
COLL_RE = re.compile(
    r"\b(CSUR|DSM|JCM|KCTC|CGMCC|CCUG|CIP|CECT|NBRC|ATCC)(?![A-Za-z])\s*([A-Z]?\s*\d+(?:\.\d+)?)",
    re.I,
)
ACC_RE = re.compile(r"\b([A-Z]{1,2}\d{5,8})\b")
STRAIN_RE = re.compile(r"\bstrain\s+([A-Z][A-Za-z0-9'’.\-]{1,24})")


def _get(url: str, timeout: int = 40) -> bytes:
    delay = 1.0
    last: Exception | None = None
    for _ in range(4):
        try:
            request = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return response.read()
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(delay)
            delay *= 2
    raise RuntimeError(str(last))


def slug(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", name.casefold()).strip("-")


def title_has(title: str, name: str) -> bool:
    return re.search(r"(?<![A-Za-z])" + re.escape(name) + r"(?![A-Za-z])", title or "", flags=re.I) is not None


def rejected(title: str) -> bool:
    folded = (title or "").casefold()
    return "expression of concern" in folded or "replacement name" in folded


def load_json(path: Path) -> dict:
    if not path.exists() or path.stat().st_size < 20:
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def cache_papers(team: str, species: str) -> list[dict]:
    papers = []
    for path in (
        CACHE / f"{team}--{slug(species)}.json",
        EXTRA / f"{slug(species)}.json",
        MORE / f"{team}--{slug(species)}.json",
    ):
        item = load_json(path)
        papers.extend(item.get("papers") or [])
    return papers


def paper_from_hit(hit: dict) -> dict:
    return {
        "doi": hit.get("doi") or "",
        "pmid": hit.get("pmid") or "",
        "pmcid": (hit.get("pmcid") or "").replace("PMC", ""),
        "year": str(hit.get("pubYear") or ""),
        "date": (hit.get("firstPublicationDate") or "")[:10],
        "title": plain(hit.get("title")),
        "journal": journal_of(hit),
        "authors": plain(hit.get("authorString")),
        "affiliation": plain(hit.get("affiliation")),
        "abstract": plain(hit.get("abstractText")),
        "class": classify(hit),
    }


def search_name(name: str) -> list[dict]:
    query = (
        f'"{name}" AND ("sp. nov" OR "sp nov" OR "genome sequence and description" '
        'OR "new bacterial species" OR "new species" OR taxonogenom OR "isolated from")'
    )
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
        + urllib.parse.quote(query)
        + "&format=json&pageSize=15&resultType=core"
    )
    payload = json.loads(_get(url))
    hits = payload.get("resultList", {}).get("result", [])
    kept = []
    for hit in hits:
        title = plain(hit.get("title"))
        abstract = plain(hit.get("abstractText"))
        if name.casefold() not in f"{title} {abstract}".casefold():
            continue
        kept.append(paper_from_hit(hit))
    return kept


def strain_tokens(record: dict) -> list[str]:
    tokens = []
    for item in record.get("type_strain") or []:
        if re.search(r"Marseille-P\d+|CSUR\s*P?\d+|SIT\d+", str(item), re.I):
            tokens.append(re.sub(r"\s+", " ", str(item)).strip())
    return tokens[:3]


def discover_one(task: tuple[str, str, list[str], list[str]]) -> str:
    team, species, names, strains = task
    path = MORE / f"{team}--{slug(species)}.json"
    if path.exists() and path.stat().st_size > 20:
        return species
    papers: list[dict] = []
    errors = []
    queries = [name for name in names if name.casefold() != species.casefold()]
    queries += [binomial(species)]
    if species.casefold().startswith("candidatus "):
        queries.append(species)
    seen = []
    for name in queries:
        if name and name.casefold() not in {item.casefold() for item in seen}:
            seen.append(name)
    for name in seen[:6]:
        try:
            papers.extend(search_name(name))
        except RuntimeError as exc:
            errors.append(str(exc))
    for token in strains:
        try:
            papers.extend(search_name(token)[:3])
        except RuntimeError as exc:
            errors.append(str(exc))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"species": species, "papers": papers, "errors": errors}), encoding="utf-8")
    return species


def discover(rows: list[dict], library: dict[str, dict]) -> None:
    tasks = []
    for row in rows:
        record = library.get(row["species"], {})
        names = candidate_names(row["species"], record)
        papers = [paper for paper in cache_papers(row["team"], row["species"]) if not rejected(paper.get("title") or "")]
        if any(title_has(paper.get("title") or "", name) for paper in papers for name in names):
            continue
        if any(paper.get("doi") and paper.get("doi") in protologue_dois(row, record) for paper in papers):
            continue
        tasks.append((row["team"], row["species"], names, strain_tokens(record)))
    print("discover", len(tasks), flush=True)
    if not tasks:
        return
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(discover_one, task) for task in tasks]
        for future in as_completed(futures):
            future.result()
            done += 1
            if done % 25 == 0:
                print("discover", done, flush=True)
    print("discover complete", done, flush=True)


def description_dois(rows: list[dict], library: dict[str, dict]) -> list[str]:
    found = []
    seen = set()
    for row in rows:
        record = library.get(row["species"], {})
        names = candidate_names(row["species"], record)
        for paper in cache_papers(row["team"], row["species"]):
            if paper.get("class") not in {"announcement", "full"}:
                continue
            if rejected(paper.get("title") or ""):
                continue
            doi = paper.get("doi") or ""
            if not doi or doi.startswith("10.21203") or doi in seen:
                continue
            titled = any(title_has(paper.get("title") or "", name) for name in names)
            if titled or doi in protologue_dois(row, record):
                seen.add(doi)
                found.append(doi)
    return found


def map_pmc(dois: list[str]) -> dict[str, str]:
    known = {}
    if PMC_PATH.exists():
        known = json.loads(PMC_PATH.read_text(encoding="utf-8"))
    missing = [doi for doi in dois if doi not in known]
    print("pmc missing", len(missing), "of", len(dois), flush=True)
    for start in range(0, len(missing), 100):
        chunk = missing[start : start + 100]
        url = (
            "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?format=json&tool=grokbiome&email=grokbiome@example.com&ids="
            + urllib.parse.quote(",".join(chunk))
        )
        try:
            payload = json.loads(_get(url, timeout=60))
        except RuntimeError as exc:
            print("pmc batch failed", exc, flush=True)
            continue
        returned = {record.get("doi") or record.get("requested-id"): record for record in payload.get("records") or []}
        for doi in chunk:
            record = returned.get(doi) or {}
            pmcid = (record.get("pmcid") or "").replace("PMC", "")
            known[doi] = pmcid
        PMC_PATH.parent.mkdir(parents=True, exist_ok=True)
        PMC_PATH.write_text(json.dumps(known), encoding="utf-8")
        time.sleep(0.3)
    return known


def download_one(task: tuple[str, str]) -> str:
    doi, pmcid = task
    path = XML_DIR / f"PMC{pmcid}.xml"
    if path.exists() and path.stat().st_size > 500:
        return doi
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/PMC{pmcid}/fullTextXML"
    try:
        data = _get(url, timeout=50)
    except RuntimeError:
        return doi
    if data[:1] != b"<" and b"<article" not in data[:500] and b"<html" in data[:300].casefold():
        return doi
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return doi


def download_xml(pmc: dict[str, str], dois: list[str]) -> None:
    tasks = [(doi, pmc[doi]) for doi in dois if pmc.get(doi)]
    pending = [task for task in tasks if not (XML_DIR / f"PMC{task[1]}.xml").exists()]
    print("xml pending", len(pending), "of", len(tasks), flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=5) as pool:
        futures = [pool.submit(download_one, task) for task in pending]
        for future in as_completed(futures):
            future.result()
            done += 1
            if done % 25 == 0:
                print("xml", done, flush=True)
    print("xml complete", done, flush=True)


def body_text(xml: str) -> str:
    xml = re.sub(r"<back\b[\s\S]*</back>", " ", xml, count=1)
    xml = re.sub(r"<ref-list\b[\s\S]*?</ref-list>", " ", xml)
    text = re.sub(r"<[^>]+>", " ", xml)
    text = html.unescape(text)
    return re.sub(r"\s+", " ", text).strip()


def text_of(paper: dict, pmc: dict[str, str]) -> str:
    parts = [paper.get("title") or "", paper.get("abstract") or ""]
    pmcid = pmc.get(paper.get("doi") or "") or (paper.get("pmcid") or "")
    path = XML_DIR / f"PMC{pmcid}.xml" if pmcid else None
    if path and path.exists() and path.stat().st_size > 500:
        parts.append(body_text(path.read_text(encoding="utf-8", errors="replace"))[:20000])
    return "\n".join(parts)


def type_sentence(text: str) -> str:
    sentences = re.split(r"(?<=\.)\s+", text)
    for sentence in sentences:
        folded = sentence.casefold()
        if "type strain" in folded or ("strain" in folded and "csur" in folded):
            return sentence
    return ""


def about_species(sentence: str, species: str) -> bool:
    name = binomial(species)
    parts = name.split()
    folded = sentence.casefold()
    if len(parts) < 2:
        return name.casefold() in folded
    genus, epithet = parts[0], parts[1]
    return f"{genus} {epithet}".casefold() in folded or f"{genus[0]}. {epithet}".casefold() in folded


def collections_in(text: str, species: str) -> list[str]:
    chosen = ""
    for sentence in re.split(r"(?<=\.)\s+", text):
        if not about_species(sentence, species):
            continue
        if "type strain" not in sentence.casefold():
            continue
        chosen = sentence
        if COLL_RE.search(sentence):
            break
    if not chosen:
        return []
    found = []
    for match in COLL_RE.finditer(chosen):
        number = re.sub(r"\s+", "", match.group(2))
        token = f"{match.group(1).upper()} {number}"
        if token not in found:
            found.append(token)
    if len(found) > 4:
        return []
    return found


def ena_record(accession: str) -> dict:
    cache = TEAMS / ".cache" / "ena_records.json"
    known = json.loads(cache.read_text(encoding="utf-8")) if cache.exists() else {}
    if accession in known:
        return known[accession]
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/search?result=sequence&format=tsv&fields=accession,description,first_public&query="
        + urllib.parse.quote(f'accession="{accession}"')
    )
    record = {"date": "", "description": ""}
    try:
        request = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(request, timeout=15) as response:
            text = response.read().decode("utf-8", "replace")
        lines = [line for line in text.splitlines() if line and not line.startswith("accession")]
        if lines:
            parts = lines[0].split("\t")
            record["description"] = parts[1] if len(parts) > 1 else ""
            record["date"] = parts[2] if len(parts) > 2 and parts[2] != "null" else ""
    except Exception:
        record = {"date": "", "description": ""}
    known[accession] = record
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(known), encoding="utf-8")
    return record


def accessions_for_species(text: str, species: str) -> list[str]:
    epithet = binomial(species).split()[-1]
    found = []
    for match in ACC_RE.finditer(text):
        token = match.group(1)
        if token.startswith(("NR", "NZ", "NM", "XM", "XP", "WP")):
            continue
        start = max(0, match.start() - 80)
        end = min(len(text), match.end() + 40)
        nearby = text[start:end].casefold()
        if epithet.casefold() not in nearby:
            continue
        if any(word in nearby for word in ("contig", "scaffold", "wgs")):
            continue
        if token not in found:
            found.append(token)
    return found


def source_phrase(text: str) -> str:
    match = re.search(r"isolated from (?:the )?([^.]{8,140})", text, re.I)
    if not match:
        return ""
    phrase = re.sub(r"\s+", " ", match.group(1)).strip(" ,;")
    return phrase[:140]


def cultured_whole(text: str) -> str:
    folded = text.casefold()
    if "culturomic" in folded or "multiple culture condition" in folded or "18 culture" in folded:
        return "yes"
    return "not_stated"


def coll_key(token: str) -> tuple[str, str]:
    compact = re.sub(r"[^A-Za-z0-9]", "", token).upper()
    match = re.match(r"([A-Z]+?)(\d+)$", compact)
    if not match:
        return compact, ""
    prefix, number = match.group(1), match.group(2)
    if prefix.startswith("CSURP"):
        prefix = "CSUR"
    return prefix, number.lstrip("0")


def team_ok(team: str, paper: dict) -> bool:
    blob = f"{paper.get('affiliation','')} {paper.get('authors','')}".casefold()
    return any(signal in blob for signal in TEAM_SIGNALS.get(team, ()))


def choose_primary(papers: list[dict], names: list[str], dois: list[str], team: str) -> dict | None:
    usable = []
    for paper in papers:
        if paper.get("class") not in {"announcement", "full"} or rejected(paper.get("title") or ""):
            continue
        if (paper.get("doi") or "").startswith("10.21203"):
            continue
        titled = any(title_has(paper.get("title") or "", name) for name in names)
        if titled or (paper.get("doi") and paper.get("doi") in dois):
            usable.append(paper)
    if not usable:
        return None
    usable.sort(key=lambda paper: (0 if team_ok(team, paper) else 1, 0 if paper.get("class") == "full" else 1, paper.get("date") or "9999"))
    return usable[0]


def load_validation() -> dict[str, list[dict]]:
    grouped: dict[str, list[dict]] = defaultdict(list)
    if not INDEX.exists():
        return grouped
    with INDEX.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            grouped[row["name"].casefold()].append(row)
    return grouped


def ncbi_one(name: str) -> dict:
    path = NCBI_DIR / f"{slug(name)}.json"
    if path.exists() and path.stat().st_size > 20:
        return json.loads(path.read_text(encoding="utf-8"))
    queries = [binomial(name), name]
    if name.casefold().startswith("candidatus "):
        queries.append(name)
    ids: list[str] = []
    for query_name in queries:
        term = urllib.parse.quote(f'"{query_name}"[Title] AND (16S[Title] OR ribosomal[Title])')
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&retmode=json&retmax=8&sort=pub+date&tool=grokbiome&email=grokbiome@example.com&term="
            + term
        )
        try:
            payload = json.loads(_get(url))
        except RuntimeError:
            continue
        ids.extend(payload.get("esearchresult", {}).get("idlist") or [])
        time.sleep(0.35)
        if ids:
            break
    records = []
    if ids:
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&retmode=json&tool=grokbiome&email=grokbiome@example.com&id="
            + ",".join(dict.fromkeys(ids))
        )
        try:
            payload = json.loads(_get(url, timeout=50))
            for uid in payload.get("result", {}).get("uids") or []:
                rec = payload["result"][uid]
                records.append(
                    {
                        "accession": (rec.get("accessionversion") or "").split(".")[0],
                        "title": rec.get("title") or "",
                        "createdate": (rec.get("createdate") or "").replace("/", "-"),
                        "extra": rec.get("extra") or "",
                    }
                )
        except RuntimeError:
            records = []
        time.sleep(0.35)
    result = {"species": name, "records": records}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result), encoding="utf-8")
    return result


def ncbi_dates(names: list[str]) -> dict[str, dict]:
    pending = [name for name in names if not (NCBI_DIR / f"{slug(name)}.json").exists()]
    print("ncbi pending", len(pending), flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [pool.submit(ncbi_one, name) for name in pending]
        for future in as_completed(futures):
            future.result()
            done += 1
            if done % 20 == 0:
                print("ncbi", done, flush=True)
    found = {}
    for name in names:
        path = NCBI_DIR / f"{slug(name)}.json"
        if path.exists():
            found[name] = json.loads(path.read_text(encoding="utf-8"))
    print("ncbi complete", len(found), flush=True)
    return found


def epithet_in_title(species: str, title: str) -> bool:
    name = binomial(species)
    parts = name.split()
    if len(parts) < 2:
        return name.casefold() in title.casefold()
    genus, epithet = parts[0], parts[1]
    folded = title.casefold()
    if epithet.casefold() not in folded:
        return False
    return genus.casefold() in folded or "candidatus" in species.casefold()


def strain_in_title(title: str, strains: list) -> bool:
    folded = re.sub(r"[^a-z0-9]", "", (title or "").casefold())
    for token in strains or []:
        compact = re.sub(r"[^a-z0-9]", "", str(token).casefold())
        if len(compact) < 4:
            continue
        start = 0
        while True:
            index = folded.find(compact, start)
            if index < 0:
                break
            end = index + len(compact)
            longer_number = end < len(folded) and folded[end].isdigit() and compact[-1].isdigit()
            if not longer_number:
                return True
            start = index + 1
    return False


def pick_nucleotide(species: str, payload: dict, strains: list | None = None, require_marseille: bool = False) -> dict | None:
    matches = []
    for record in payload.get("records") or []:
        accession = record.get("accession") or ""
        if not accession or accession.startswith(("NR", "NZ", "NM", "XM", "XP")):
            continue
        if not epithet_in_title(species, record.get("title") or ""):
            continue
        title = record.get("title") or ""
        library_strains = strains or []
        if library_strains and not strain_in_title(title, library_strains):
            continue
        if require_marseille and not library_strains and "marseille" not in title.casefold() and "csur" not in title.casefold():
            continue
        extra = record.get("extra") or ""
        primary = accession
        match = re.search(r"REF_SSU16S\|([A-Z]{1,2}\d+)", extra) or re.search(r"\|gb\|([A-Z]{1,2}\d+)", extra)
        if match:
            primary = match.group(1)
        matches.append({**record, "primary": primary})
    if not matches:
        return None
    matches.sort(key=lambda item: item.get("createdate") or "9999")
    return matches[0]


def genome_date(accession: str) -> str:
    if not accession:
        return ""
    cache = TEAMS / ".cache" / "genome_dates.json"
    known = json.loads(cache.read_text(encoding="utf-8")) if cache.exists() else {}
    if accession in known:
        return known[accession]
    term = urllib.parse.quote(f"{accession}[Assembly Accession]")
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&retmode=json&retmax=1&tool=grokbiome&email=grokbiome@example.com&term="
        + term
    )
    try:
        payload = json.loads(_get(url))
        ids = payload.get("esearchresult", {}).get("idlist") or []
        if not ids:
            return ""
        time.sleep(0.34)
        summary = json.loads(
            _get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&retmode=json&tool=grokbiome&email=grokbiome@example.com&id="
                + ids[0]
            )
        )
    except RuntimeError:
        return ""
    rec = summary.get("result", {}).get(ids[0], {})
    when = ""
    for key in ("asmreleasedate_genbank", "seqreleasedate"):
        value = rec.get(key) or ""
        if value and value != "na":
            when = value[:10].replace("/", "-")
            break
    known[accession] = when
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(known), encoding="utf-8")
    return when


def standing(species: str, record: dict, validation: dict[str, list[dict]]) -> str:
    hits = validation.get(species.casefold()) or validation.get(binomial(species).casefold()) or []
    if hits:
        item = hits[0]
        label = " ".join(part for part in (item.get("list_type"), item.get("list_number")) if part)
        return f"validly published; parsed IJSEM {label} {item.get('list_date') or ''}; LPSN HTML not re-read".strip()
    status = record.get("validation_status") or "not recorded in the parsed IJSEM lists"
    return f"{status}; LPSN HTML not re-read"


def years(paper: dict | None) -> str:
    if not paper:
        return ""
    return str(paper.get("year") or (paper.get("date") or "")[:4])


def renumber(rows: list[dict]) -> list[tuple]:
    changes = []
    by = defaultdict(list)
    for row in rows:
        by[row["team"]].append(row)
    for code in ORDER:
        dated = [row for row in by[code] if row.get("date_certain") == "yes" and row.get("date_16S_deposit")]
        dated.sort(key=lambda row: (row["date_16S_deposit"], row.get("16S_accession") or "", row["species"]))
        for index, row in enumerate(dated, start=1):
            new = f"{code}-{index:04d}"
            if row.get("id_all") != new:
                changes.append((code, row["species"], "id_all", row.get("id_all") or "", new))
                row["id_all"] = new
            row["team_number"] = new
        for row in by[code]:
            if row not in dated and row.get("id_all"):
                changes.append((code, row["species"], "id_all", row.get("id_all") or "", ""))
                row["id_all"] = ""
                row["team_number"] = ""
        cult = [row for row in dated if row.get("culturomics_flag") == "yes"]
        cult_ids = {id(row) for row in cult}
        for index, row in enumerate(cult, start=1):
            new = f"{code}-C-{index:04d}"
            if row.get("id_culturomics") != new:
                changes.append((code, row["species"], "id_culturomics", row.get("id_culturomics") or "", new))
                row["id_culturomics"] = new
        for row in dated:
            if id(row) not in cult_ids and row.get("id_culturomics"):
                changes.append((code, row["species"], "id_culturomics", row.get("id_culturomics") or "", ""))
                row["id_culturomics"] = ""
    return changes


def doi_meta(doi: str) -> dict:
    path = TEAMS / ".cache" / "doi_meta" / f"{slug(doi)}.json"
    if path.exists() and path.stat().st_size > 20:
        return json.loads(path.read_text(encoding="utf-8"))
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
        + urllib.parse.quote(f"DOI:{doi}")
        + "&format=json&pageSize=1&resultType=core"
    )
    paper = {"doi": doi, "title": "", "authors": "", "affiliation": "", "abstract": "", "year": "", "date": "", "class": "full"}
    try:
        payload = json.loads(_get(url))
        hits = payload.get("resultList", {}).get("result") or []
        if hits:
            paper = paper_from_hit(hits[0])
            paper["class"] = "full"
    except RuntimeError:
        paper["error"] = "lookup failed"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(paper), encoding="utf-8")
    return paper


def assemble(rows: list[dict], library: dict[str, dict], pmc: dict[str, str], ncbi: dict[str, dict], validation: dict[str, list[dict]]) -> tuple[list[dict], list[tuple]]:
    corrections = []
    # Confirm candidate 16S accessions in one ENA pass.
    candidates = []
    for row in rows:
        if row.get("date_certain") == "yes" and row.get("date_16S_deposit"):
            continue
        picked = pick_nucleotide(row["species"], ncbi.get(row["species"]) or {}, (library.get(row["species"]) or {}).get("type_strain") or [], row["team"] == "IHUMI")
        if picked:
            candidates.append(picked["primary"])
    print("ena candidates", len(set(candidates)), flush=True)
    ena = ena_dates(sorted(set(candidates)))
    owned = {}
    for row in rows:
        acc = (row.get("16S_accession") or "").split(".")[0]
        if acc and row.get("date_certain") == "yes":
            owned.setdefault(acc, row["species"])
    report = []
    for row in rows:
        record = library.get(row["species"], {})
        names = candidate_names(row["species"], record)
        dois = protologue_dois(row, record)
        papers = cache_papers(row["team"], row["species"])
        # Pull effective-publication DOIs from the parsed lists when search missed them.
        for item in validation.get(row["species"].casefold()) or []:
            doi = item.get("effective_publication_doi") or ""
            if doi and doi not in {paper.get("doi") for paper in papers}:
                papers.append(
                    {
                        "doi": doi,
                        "year": (item.get("list_date") or "")[:4],
                        "date": "",
                        "title": row["species"],
                        "authors": item.get("authors") or "",
                        "affiliation": "",
                        "abstract": "",
                        "class": "other",
                    }
                )
        reference = (row.get("reference_doi") or "").strip()
        if reference and not reference.startswith("10.21203"):
            papers = [paper for paper in papers if paper.get("doi") != reference]
            papers.append(doi_meta(reference))
            if reference not in dois:
                dois.append(reference)
        primary = choose_primary(papers, names, dois, row["team"])
        named_in_title = bool(primary and any(title_has(primary.get("title") or "", name) for name in names))
        text = text_of(primary, pmc) if primary and named_in_title else ((primary or {}).get("abstract") or "")
        epithet = binomial(row["species"]).split()[-1]
        collections = collections_in(text, row["species"]) if text else []
        quoted = accessions_for_species(text, row["species"]) if text else []
        source = source_phrase(text) if text else ""
        whole = cultured_whole(text) if text else "not_stated"
        notes = []
        changed = False
        blocked = False
        if not primary:
            notes.append("no protologue found in Europe PMC, the parsed IJSEM lists, or the stored DOI")
        elif not team_ok(row["team"], primary):
            notes.append("description affiliation or authors do not match the assigned team")
            blocked = True
        elif not named_in_title:
            notes.append("named in a multi-species collection paper; no single-species protologue was found")
        stored = (row.get("16S_accession") or "").split(".")[0]
        article_acc = ""
        if stored and stored in quoted:
            article_acc = stored
        elif quoted:
            article_acc = quoted[0]
        if article_acc and stored and article_acc != stored:
            described = epithet.casefold() in (ena_record(article_acc).get("description") or "").casefold()
            if described:
                notes.append(f"article quotes {article_acc} beside the name; table has {stored}")
                blocked = True
            else:
                article_acc = stored
        elif article_acc and not stored:
            owner = owned.get(article_acc)
            record_ena = ena_record(article_acc)
            described = epithet.casefold() in (record_ena.get("description") or "").casefold()
            if owner and owner.casefold() != row["species"].casefold():
                notes.append(f"article quotes {article_acc}, already stored on {owner}; not copied")
            elif not described:
                notes.append(f"article token {article_acc} is not an INSDC record of this species; not stored")
                article_acc = ""
            else:
                corrections.append((row["team"], row["species"], "16S accession", "", article_acc, "quoted beside the species name"))
                row["16S_accession"] = article_acc
                stored = article_acc
                owned[article_acc] = row["species"]
                changed = True
        filled_from = "article" if article_acc and stored == article_acc and changed else ""
        if (
            not stored
            and not (row.get("date_certain") == "yes" and row.get("date_16S_deposit"))
            and named_in_title
            and primary
            and team_ok(row["team"], primary)
        ):
            picked = pick_nucleotide(row["species"], ncbi.get(row["species"]) or {}, record.get("type_strain") or [], row["team"] == "IHUMI")
            if picked:
                primary_acc = picked["primary"]
                when = ena.get(primary_acc) or picked.get("createdate") or ""
                paper_year = int(years(primary) or 0)
                too_early = (
                    row["team"] != "IHUMI"
                    and paper_year
                    and when[:4].isdigit()
                    and int(when[:4]) < paper_year - 5
                )
                owner = owned.get(primary_acc)
                if owner and owner.casefold() != row["species"].casefold():
                    notes.append(f"NCBI {primary_acc} is already stored on {owner}; not copied")
                elif when and not too_early:
                    source_label = f"ENA first_public of {primary_acc}" if ena.get(primary_acc) else f"NCBI CreateDate of {primary_acc}"
                    corrections.append((row["team"], row["species"], "16S accession", "", primary_acc, picked.get("title") or ""))
                    corrections.append((row["team"], row["species"], "16S date", row.get("date_16S_deposit") or "", when, source_label))
                    row["16S_accession"] = primary_acc
                    row["date_16S_deposit"] = when
                    row["date_source"] = source_label + "; title strain matches the library or a Marseille/CSUR designation"
                    row["date_certain"] = "yes"
                    stored = primary_acc
                    owned[primary_acc] = row["species"]
                    filled_from = "ncbi"
                    changed = True
                    notes.append(f"16S {primary_acc} dated {when}; {picked.get('title') or ''}"[:240])
                elif too_early:
                    notes.append(f"NCBI {primary_acc} {when} is more than 5 years before the naming paper; not used")
        if not row.get("date_16S_deposit") and not stored:
            genome = record.get("genome_assembly_accession") or row.get("genome_accession") or ""
            if genome:
                notes.append(f"no 16S INSDC record; genome assembly on file is {genome}")
        if row["team"] == "IHUMI" and row.get("culturomics_flag") == "ambiguous" and row.get("date_certain") == "yes" and row.get("date_16S_deposit"):
            new_flag = "yes" if row["date_16S_deposit"] >= CUTOFF else "no"
            corrections.append((row["team"], row["species"], "culturomics_flag", "ambiguous", new_flag, row.get("date_source") or ""))
            row["culturomics_flag"] = new_flag
            row["culturomics_justification"] = (
                f"Dated {row['date_16S_deposit']} ({row.get('date_source')}). "
                f"Placed with the existing cutoff of Oceanobacillus massiliensis HQ586877 ({CUTOFF})."
            )
            changed = True
        # Type strain: append article collections when they do not conflict.
        article_strain = "; ".join(collections)
        table_tokens = [part.strip() for part in (row.get("type_strain") or "").split(";") if part.strip()]
        table_keys = {coll_key(part) for part in table_tokens}
        conflict = False
        extra_tokens = []
        by_prefix = defaultdict(set)
        for token in collections:
            prefix, number = coll_key(token)
            if prefix and number:
                by_prefix[prefix].add((number, token))
        for prefix, pairs in by_prefix.items():
            numbers = {number for number, _token in pairs}
            table_numbers = {number for item_prefix, number in table_keys if item_prefix == prefix and number}
            if table_numbers and numbers.isdisjoint(table_numbers):
                conflict = True
                notes.append(f"article also prints {prefix} {', '.join(sorted(numbers))}")
            elif not table_numbers:
                for _number, token in pairs:
                    extra_tokens.append(token)
        if extra_tokens and not table_tokens and not conflict and "type strain" in text.casefold():
            merged = "; ".join(extra_tokens)
            corrections.append((row["team"], row["species"], "type strain", "", merged, "type-strain sentence; table was empty"))
            row["type_strain"] = merged
            changed = True
        elif extra_tokens or conflict:
            shown = "; ".join(collections)
            if shown:
                notes.append(f"article prints {shown}; catalogue strain list left unchanged")
        if article_acc and stored:
            comparison = "match" if article_acc == stored else "differs"
        elif filled_from == "ncbi":
            comparison = "filled_from_ncbi"
        elif filled_from == "article":
            comparison = "filled_from_article"
        else:
            comparison = "not_quoted"
        if comparison == "differs":
            blocked = True
        if blocked:
            status = "unresolved"
        elif not primary:
            status = "corrected" if changed else "unresolved"
        elif changed:
            status = "corrected"
        else:
            status = "verified"
        ann = [paper for paper in papers if paper.get("class") == "announcement" and not rejected(paper.get("title") or "")]
        full = [paper for paper in papers if paper.get("class") == "full" and not rejected(paper.get("title") or "")]
        validation_papers = [paper for paper in papers if paper.get("class") == "validation"]
        for item in validation.get(row["species"].casefold()) or []:
            doi = item.get("list_doi") or ""
            if doi and doi not in {paper.get("doi") for paper in validation_papers}:
                validation_papers.append({"doi": doi, "year": (item.get("list_date") or "")[:4], "date": item.get("list_date") or "", "class": "validation"})
        used = set()
        def take(group: list[dict]) -> dict | None:
            choices = [paper for paper in group if paper.get("doi") and paper.get("doi") not in used and not (paper.get("doi") or "").startswith("10.21203")]
            if not choices:
                return None
            choices.sort(key=lambda paper: paper.get("date") or paper.get("year") or "9999")
            used.add(choices[0]["doi"])
            return choices[0]
        ann_p, full_p, val_p = take(ann), take(full), take(validation_papers)
        others = []
        for paper in papers:
            doi = paper.get("doi") or ""
            if doi and doi not in used and not doi.startswith("10.21203") and not rejected(paper.get("title") or ""):
                others.append(f"{doi} ({paper.get('year') or (paper.get('date') or '')[:4]})")
                used.add(doi)
        dates = [paper.get("date") for paper in (ann_p, full_p) if paper and paper.get("date")]
        if not dates:
            dates = [paper.get("date") for paper in papers if paper.get("date") and paper.get("class") != "validation"]
        first_article = min(dates) if dates else ((val_p or {}).get("date") or "")
        row["doi_announcement"] = (ann_p or {}).get("doi") or ""
        row["year_announcement"] = years(ann_p)
        row["doi_full_description"] = (full_p or {}).get("doi") or ""
        row["year_full_description"] = years(full_p)
        row["doi_validation_list"] = (val_p or {}).get("doi") or ""
        row["year_validation_list"] = years(val_p)
        row["doi_other"] = "; ".join(others)
        row["first_article_date"] = first_article
        row["article_title"] = (primary or {}).get("title") or ""
        row["article_journal"] = (primary or {}).get("journal") or ""
        row["article_pmid"] = (primary or {}).get("pmid") or ""
        row["affiliation"] = (primary or {}).get("affiliation") or ""
        row["article_16s_accession"] = article_acc
        row["article_type_strain"] = article_strain
        row["accession_comparison"] = comparison
        row["sample_source"] = source
        row["whole_sample_cultured"] = whole
        row["lpsn_standing"] = standing(row["species"], record, validation)
        row["ena_first_public"] = row.get("date_16S_deposit") if (row.get("date_source") or "").startswith("ENA") else (ena.get(stored) or "")
        row["verification_status"] = status
        row["verification_note"] = "; ".join(notes)
        report.append(row)
    corrections.extend(renumber(report))
    return report, corrections


def write_tables(rows: list[dict], corrections: list[tuple]) -> None:
    extra = [
        "doi_announcement", "year_announcement", "doi_full_description", "year_full_description",
        "doi_validation_list", "year_validation_list", "doi_other", "first_article_date",
        "article_title", "article_journal", "article_pmid", "affiliation",
        "article_type_strain", "article_16s_accession", "accession_comparison",
        "sample_source", "whole_sample_cultured", "lpsn_standing",
        "ena_first_public", "verification_status", "verification_note",
    ]
    # Preserve original column order, then new fields.
    original = []
    with SPECIES_TSV.open(encoding="utf-8") as handle:
        original = list(csv.DictReader(handle, delimiter="\t").fieldnames or [])
    fields = original + [field for field in extra if field not in original]
    by = defaultdict(list)
    for row in rows:
        by[row["team"]].append(row)
    for path in (SPECIES_TSV, TEAMS / "species_verification.tsv"):
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            for code in ORDER:
                block = by[code]
                block.sort(key=lambda row: (row.get("id_all") == "", row.get("id_all") or "zzz", row["species"]))
                writer.writerows(block)
    with (TEAMS / "VERIFICATION_CHANGELOG.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["team", "species", "field", "old", "new", "evidence"])
        writer.writerows(corrections)


def write_chronology(rows: list[dict]) -> bool:
    ocean = next(row for row in rows if row["species"] == "Oceanobacillus massiliensis" and row["team"] == "IHUMI")
    ocean_date = datetime.fromisoformat(ocean["date_16S_deposit"])
    lines = []
    changed = False
    previous = {}
    chrono = TEAMS / "team_chronology.tsv"
    if chrono.exists():
        previous = {row["team"]: row for row in csv.DictReader(chrono.open(encoding="utf-8"), delimiter="\t")}
    for code in ORDER:
        block = [row for row in rows if row["team"] == code]
        dated = [row for row in block if row.get("date_certain") == "yes" and row.get("date_16S_deposit")]
        dated.sort(key=lambda row: (row["date_16S_deposit"], row.get("16S_accession") or "", row["species"]))
        cult = [row for row in dated if row.get("culturomics_flag") == "yes"]
        ambiguous = [row for row in block if row.get("culturomics_flag") == "ambiguous"]
        not_cult = [row for row in block if row.get("culturomics_flag") == "no"]
        undated = [row for row in block if not (row.get("date_certain") == "yes" and row.get("date_16S_deposit"))]
        first = dated[0] if dated else None
        first_c = cult[0] if cult else None

        def gap(when: str) -> str:
            if not when:
                return ""
            return f"{(datetime.fromisoformat(when) - ocean_date).days / 365.25:.2f}"

        note = (previous.get(code) or {}).get("note") or ""
        if code == "IHUMI" and first and first_c:
            note = (
                f"All-species order starts at {first['species']} {first.get('16S_accession')} ({first['date_16S_deposit']}). "
                f"Culturomics order starts at {first_c['species']} {first_c.get('16S_accession')} ({first_c['date_16S_deposit']})."
            )
        line = {
            "team": code,
            "team_label": LABELS[code],
            "n_all_dated": len(dated),
            "n_all_undated": len(undated),
            "first_all_id": (first or {}).get("id_all") or "",
            "first_all_species": (first or {}).get("species") or "",
            "first_all_date": (first or {}).get("date_16S_deposit") or "",
            "first_all_accession": (first or {}).get("16S_accession") or "",
            "years_after_oceanobacillus_all": gap((first or {}).get("date_16S_deposit") or ""),
            "n_culturomics": len(cult),
            "n_ambiguous": len(ambiguous),
            "n_not_culturomics": len(not_cult),
            "first_cult_id": (first_c or {}).get("id_culturomics") or "",
            "first_cult_species": (first_c or {}).get("species") or "",
            "first_cult_date": (first_c or {}).get("date_16S_deposit") or "",
            "first_cult_accession": (first_c or {}).get("16S_accession") or "",
            "years_after_oceanobacillus_cult": gap((first_c or {}).get("date_16S_deposit") or "") if first_c else "",
            "date_certain_cult": "yes" if first_c else "no",
            "note": note,
        }
        old = previous.get(code) or {}
        if any(str(line[key]) != str(old.get(key) or "") for key in ("n_all_dated", "n_culturomics", "n_ambiguous", "first_all_species", "first_cult_species", "first_all_date", "first_cult_date")):
            changed = True
        lines.append(line)
    with chrono.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(lines[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(lines)
    return changed


def draw(rows: list[dict]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    colors = {
        "IHUMI": "#9a3412", "CLAVEL": "#1d4e89", "BGI": "#0f766e", "LAWLEY": "#7c3aed",
        "LIU": "#b45309", "BAE": "#0369a1", "KRIBB": "#be185d", "SEOUL": "#15803d",
    }
    chrono = list(csv.DictReader((TEAMS / "team_chronology.tsv").open(encoding="utf-8"), delimiter="\t"))
    fig = plt.figure(figsize=(13.333, 7.5), dpi=160)
    grid = fig.add_gridspec(1, 2, left=0.06, right=0.98, top=0.88, bottom=0.28, wspace=0.18)
    panels = (
        (fig.add_subplot(grid[0, 0]), "All novel species", False),
        (fig.add_subplot(grid[0, 1]), "Culturomics collections only", True),
    )
    ref = datetime.fromisoformat(CUTOFF)
    for axis, title, cult_only in panels:
        axis.axvline(ref, color="#9a3412", linestyle="--", linewidth=1)
        for row in chrono:
            code = row["team"]
            series = [
                item for item in rows
                if item["team"] == code and item.get("date_certain") == "yes" and item.get("date_16S_deposit")
                and (not cult_only or item.get("culturomics_flag") == "yes")
            ]
            series.sort(key=lambda item: item["date_16S_deposit"])
            if not series:
                continue
            xs = [datetime.fromisoformat(item["date_16S_deposit"]) for item in series]
            ys = list(range(1, len(series) + 1))
            first = series[0]
            short = " ".join(part[0] + "." if index == 0 else part for index, part in enumerate(first["species"].split()[:2]))
            label = f"{LABELS[code].split()[0]} n={len(series)} {short} {first['date_16S_deposit'][:4]}"
            axis.step(xs, ys, where="post", color=colors.get(code, "#334155"), linewidth=2.2 if code == "IHUMI" else 1.3, label=label)
        axis.set_title(title)
        axis.set_xlabel("16S deposit date")
        axis.set_ylabel("Cumulative species")
        axis.xaxis.set_major_locator(mdates.YearLocator(4))
        axis.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        axis.grid(color="#e2e8f0")
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.legend(fontsize=7, frameon=False, loc="upper left")
    fig.suptitle("Novel species by centre: all descriptions versus culturomics collections", fontsize=14)
    ihumi = next(row for row in chrono if row["team"] == "IHUMI")
    fig.text(0.06, 0.18, "Dashed line: Oceanobacillus massiliensis, 2 Dec 2011 (HQ586877), IHUMI-C-0001. Legend gives each curve's first species and year.", color="#9a3412", fontsize=8)
    fig.text(0.06, 0.12, ihumi["note"], fontsize=8, color="#334155")
    fig.text(0.06, 0.07, "No dated culturomics-collection species: Wang, Sommer, Honda, Fischbach, Poyet.", fontsize=8, color="#64748b")
    fig.text(0.06, 0.03, "Bae and KRIBB/KCTC are one-off protologues (id_all only). BGI and Seoul stay ambiguous and are not given a C number.", fontsize=8, color="#64748b")
    fig.savefig(TEAMS / "team_chronology.png")
    fig.savefig(TEAMS / "team_chronology.svg")
    print("figure written", flush=True)


def write_summary(rows: list[dict], corrections: list[tuple]) -> None:
    from collections import Counter
    counts = Counter((row["team"], row.get("verification_status")) for row in rows)
    substantive = [item for item in corrections if item[2] not in {"id_all", "id_culturomics"}]
    lines = ["# Species verification", ""]
    lines.append("| team | verified | corrected | unresolved |")
    lines.append("|---|---:|---:|---:|")
    for code in ORDER:
        lines.append(f"| {code} | {counts[(code, 'verified')]} | {counts[(code, 'corrected')]} | {counts[(code, 'unresolved')]} |")
    lines.append("")
    lines.append(f"Substantive field changes: {len(substantive)}. Identifier updates from renumbering: {len(corrections) - len(substantive)}.")
    lines.append("")
    lines.append("## Corrections")
    lines.append("")
    for item in substantive:
        lines.append(f"- {item[0]} {item[1]}: {item[2]} {item[3] or '(blank)'} → {item[4]}. {item[5]}")
    lines.append("")
    lines.append("## Unresolved, no protologue and no 16S date")
    lines.append("")
    for row in rows:
        if row.get("verification_status") == "unresolved" and not row.get("doi_announcement") and not row.get("doi_full_description") and not (row.get("date_certain") == "yes" and row.get("date_16S_deposit")):
            lines.append(f"- {row['team']} {row['species']}: {row.get('verification_note') or 'unresolved'}")
    (TEAMS / "VERIFICATION_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    for key in sorted(counts):
        print(key, counts[key], flush=True)
    print("substantive", len(substantive), "id changes", len(corrections) - len(substantive), flush=True)


def main() -> None:
    rows = list(csv.DictReader(SPECIES_TSV.open(encoding="utf-8"), delimiter="\t"))
    library = {}
    for line in LIB.read_text(encoding="utf-8").splitlines():
        if line.strip():
            item = json.loads(line)
            library[item["name"]] = item
    validation = load_validation()
    discover(rows, library)
    dois = description_dois(rows, library)
    pmc = map_pmc(dois)
    download_xml(pmc, dois)
    need = [row["species"] for row in rows if not (row.get("date_certain") == "yes" and row.get("date_16S_deposit"))]
    ncbi = ncbi_dates(need)
    refs = sorted({(row.get("reference_doi") or "").strip() for row in rows if (row.get("reference_doi") or "").strip() and not (row.get("reference_doi") or "").startswith("10.21203")})
    missing_refs = [doi for doi in refs if not (TEAMS / ".cache" / "doi_meta" / f"{slug(doi)}.json").exists()]
    print("doi meta", len(missing_refs), flush=True)
    if missing_refs:
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(doi_meta, missing_refs))
    report, corrections = assemble(rows, library, pmc, ncbi, validation)
    # Oceanobacillus must remain the first culturomics species if its date is unchanged.
    ocean = next(row for row in report if row["team"] == "IHUMI" and row["species"] == "Oceanobacillus massiliensis")
    if ocean.get("date_16S_deposit") != CUTOFF or ocean.get("16S_accession") != "HQ586877":
        raise SystemExit(f"Oceanobacillus date changed unexpectedly: {ocean.get('16S_accession')} {ocean.get('date_16S_deposit')}")
    write_tables(report, corrections)
    changed = write_chronology(report)
    if changed:
        draw(report)
    write_summary(report, corrections)
    print("chronology_changed", changed, flush=True)


if __name__ == "__main__":
    main()
