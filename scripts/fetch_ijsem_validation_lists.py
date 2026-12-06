"""Discover IJSEM Validation Lists and Notification Lists and parse the open ones.

The Microbiology Society site answers automated clients with a Cloudflare
challenge (HTTP 403, cf-mitigated: challenge). This script does not bypass
that. Full text is taken only from Europe PMC, which deposits open articles.
Lists with no Europe PMC full text are recorded in the manifest as blocked
or unavailable. Names are never guessed from a DOI or from a missing PDF.

Rebuild:

    python scripts/fetch_ijsem_validation_lists.py
    python scripts/fetch_ijsem_validation_lists.py --cross-check
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "validation_lists"
CACHE = OUT / ".cache"
INDEX_PATH = OUT / "ijsem_validation_index.tsv"
MANIFEST_PATH = OUT / "ijsem_lists_manifest.tsv"
STATUS_PATH = OUT / "species_validation_status.tsv"
SPECIES_PATH = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"

UA = "grokbiome/0.1 (IJSEM validation harvest; https://github.com/Matthenewcat/grokbiome)"
RETRIEVED = "2026-12-06"

TITLE_OK = re.compile(
    r"validation list|list of new names and new combinations|"
    r"valid publication of new names|notification that new names|notification list",
    re.I,
)
NUMBER_RE = re.compile(r"(?:validation|notification)\s+list\s+no\.?\s*(\d+)", re.I)
ACT_RE = re.compile(r"\b(gen\.?\s*nov\.?|sp\.?\s*nov\.?|comb\.?\s*nov\.?|nom\.?\s*nov\.?|subsp\.?\s*nov\.?)\b", re.I)
STRAIN_RE = re.compile(
    r"\b((?:CSUR|DSM|CECT|ATCC|JCM|LMG|CIP|CCUG|NCTC)\s*[A-Z]*\d+(?:\.\d+)?|Marseille-[A-Z]*\d+)\b",
    re.I,
)
BINOMIAL_RE = re.compile(r"^[A-Z][a-z]+(?:\s+[a-z][a-z-]{2,})+$")

INDEX_FIELDS = [
    "list_type",
    "list_number",
    "list_doi",
    "list_date",
    "list_pmcid",
    "name",
    "nomenclatural_act",
    "authors",
    "type_strain",
    "effective_publication_doi",
    "reference_label",
    "source",
]
MANIFEST_FIELDS = [
    "list_type",
    "list_number",
    "doi",
    "date",
    "volume",
    "issue",
    "title",
    "pmcid",
    "open_access",
    "parse_status",
    "fulltext_source",
    "n_names",
    "note",
]
STATUS_FIELDS = [
    "name",
    "seed_curator_validation_status",
    "previous_validation_status",
    "ijsem_crosscheck_status",
    "matched_name",
    "matched_act",
    "type_strain_note",
    "validation_list_number",
    "validation_list_doi",
    "validation_list_date",
    "list_type",
    "change_versus_october_seed",
]


def _request(url: str, timeout: int = 90, attempts: int = 5) -> bytes:
    delay = 2.0
    last: Exception | None = None
    for _ in range(attempts):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json, application/xml, */*"})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as response:
                return response.read()
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code not in {429, 500, 502, 503, 504}:
                raise
            time.sleep(delay)
            delay = min(delay * 2, 60)
        except (urllib.error.URLError, TimeoutError) as exc:
            last = exc
            time.sleep(delay)
            delay = min(delay * 2, 60)
    raise RuntimeError(f"failed {url}: {last}")


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def discover_europepmc() -> list[dict]:
    queries = [
        (
            "validation",
            'JOURNAL:"Int J Syst Evol Microbiol" AND (TITLE:"Validation List" OR '
            'TITLE:"List of new names and new combinations" OR TITLE:"valid publication of new names") '
            "AND FIRST_PDATE:[2009-01-01 TO 2026-12-31]",
        ),
        (
            "notification",
            'JOURNAL:"Int J Syst Evol Microbiol" AND (TITLE:"Notification that new names" OR '
            'TITLE:"Notification list") AND FIRST_PDATE:[2009-01-01 TO 2026-12-31]',
        ),
        (
            "validation",
            '(ISSN:1466-5026 OR ISSN:1466-5034) AND (TITLE:"Validation List" OR '
            'TITLE:"List of new names and new combinations") AND FIRST_PDATE:[2009-01-01 TO 2026-12-31]',
        ),
        (
            "notification",
            "(ISSN:1466-5026 OR ISSN:1466-5034) AND TITLE:\"Notification that new names\" "
            "AND FIRST_PDATE:[2009-01-01 TO 2026-12-31]",
        ),
    ]
    found: dict[str, dict] = {}
    for default_type, query in queries:
        cursor = "*"
        while True:
            url = (
                "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
                + urllib.parse.quote(query)
                + "&format=json&pageSize=100&resultType=core&cursorMark="
                + urllib.parse.quote(cursor)
            )
            payload = json.loads(_request(url))
            hits = payload.get("resultList", {}).get("result", [])
            if not hits:
                break
            for hit in hits:
                title = _clean_title(hit.get("title") or "")
                if not TITLE_OK.search(title):
                    continue
                doi = (hit.get("doi") or "").lower() or None
                pmcid = hit.get("pmcid") or None
                key = doi or pmcid or title
                row = found.get(key, {})
                row.update(
                    {
                        "doi": doi or row.get("doi"),
                        "pmcid": pmcid or row.get("pmcid"),
                        "title": title,
                        "date": hit.get("firstPublicationDate") or row.get("date"),
                        "year": hit.get("pubYear") or row.get("year"),
                        "volume": hit.get("journalVolume") or hit.get("volume") or row.get("volume"),
                        "issue": hit.get("issue") or row.get("issue"),
                        "open_access": hit.get("isOpenAccess") or row.get("open_access"),
                        "list_type": _list_type(title, default_type),
                    }
                )
                found[key] = row
            nxt = payload.get("nextCursorMark")
            if not nxt or nxt == cursor:
                break
            cursor = nxt
            time.sleep(0.3)
    return list(found.values())


def discover_crossref() -> list[dict]:
    jobs = [
        ("1466-5034", "Validation List"),
        ("1466-5034", "List of new names and new combinations previously effectively"),
        ("1466-5034", "Notification that new names"),
        ("1466-5026", "Validation List"),
        ("1466-5026", "List of new names and new combinations previously effectively"),
        ("1466-5026", "Notification that new names"),
    ]
    found: dict[str, dict] = {}
    for issn, query in jobs:
        cursor = "*"
        while True:
            params = urllib.parse.urlencode(
                {
                    "query.bibliographic": query,
                    "filter": f"issn:{issn},from-pub-date:2009-01-01,until-pub-date:2026-12-31",
                    "rows": "100",
                    "cursor": cursor,
                    "select": "DOI,title,issued,volume,issue,page,license",
                }
            )
            url = "https://api.crossref.org/works?" + params
            try:
                payload = json.loads(_request(url))
            except RuntimeError as exc:
                print("crossref gave up", issn, query, exc, flush=True)
                break
            message = payload.get("message", {})
            items = message.get("items", [])
            if not items:
                break
            for item in items:
                title = _clean_title(" ".join(item.get("title") or []))
                if not TITLE_OK.search(title):
                    continue
                doi = (item.get("DOI") or "").lower()
                if not doi:
                    continue
                issued = item.get("issued", {}).get("date-parts", [[None]])[0]
                date = "-".join(str(part).zfill(2) if index else str(part) for index, part in enumerate(issued) if part)
                found[doi] = {
                    "doi": doi,
                    "title": title,
                    "date": date or None,
                    "volume": item.get("volume"),
                    "issue": item.get("issue"),
                    "list_type": _list_type(title, "validation"),
                    "pmcid": None,
                    "open_access": None,
                }
            nxt = message.get("next-cursor")
            if not nxt or nxt == cursor:
                break
            cursor = nxt
            time.sleep(1.1)
    return list(found.values())


def _clean_title(title: str) -> str:
    title = re.sub(r"<[^>]+>", "", title)
    title = title.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")
    title = re.sub(r"<[^>]+>", "", title)
    return re.sub(r"\s+", " ", title).strip()


def _list_type(title: str, default: str) -> str:
    folded = title.casefold()
    if "corrigend" in folded:
        return "corrigendum"
    if "notification" in folded:
        return "notification"
    if "validation" in folded or "list of new names" in folded or "valid publication" in folded:
        return "validation"
    return default


def _list_number(title: str, xml_text: str | None = None) -> str | None:
    match = NUMBER_RE.search(title or "")
    if match:
        return match.group(1)
    if xml_text:
        head = re.sub(r"<[^>]+>", " ", xml_text[:8000])
        match = NUMBER_RE.search(head)
        if match:
            return match.group(1)
    return None


def lookup_pmcid(doi: str) -> dict:
    query = urllib.parse.quote(f'DOI:"{doi}"')
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
        + query
        + "&format=json&pageSize=1&resultType=core"
    )
    payload = json.loads(_request(url, timeout=25, attempts=3))
    hits = payload.get("resultList", {}).get("result", [])
    if not hits:
        return {}
    hit = hits[0]
    return {
        "pmcid": hit.get("pmcid"),
        "open_access": hit.get("isOpenAccess"),
        "date": hit.get("firstPublicationDate"),
        "title": _clean_title(hit.get("title") or ""),
    }


def download_fulltext(pmcid: str) -> str | None:
    path = CACHE / "xml" / f"{pmcid}.xml"
    if path.exists() and path.stat().st_size > 200:
        return path.read_text(encoding="utf-8", errors="replace")
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
    try:
        body = _request(url, timeout=120)
    except (RuntimeError, urllib.error.HTTPError):
        return None
    if b"<article" not in body[:4000] and b"<article" not in body[:20000]:
        return None
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(body)
    return body.decode("utf-8", errors="replace")


def _cell_text(cell: ET.Element) -> str:
    text = "".join(cell.itertext())
    return re.sub(r"\s+", " ", text).strip()


def _italic_names(cell: ET.Element) -> list[str]:
    """Join consecutive italic runs so a split genus + epithet stays one binomial."""
    chunks: list[tuple[str, str]] = []

    def walk(node: ET.Element, italic: bool) -> None:
        if node.text:
            chunks.append(("i" if italic else "t", node.text))
        for child in list(node):
            walk(child, italic or _local(child.tag) == "italic")
            if child.tail:
                chunks.append(("i" if italic else "t", child.tail))

    walk(cell, False)
    names: list[str] = []
    buffer: list[str] = []

    def flush() -> None:
        if not buffer:
            return
        text = re.sub(r"\s+", " ", "".join(buffer)).strip(" ,.;")
        if text and "et al" not in text.casefold():
            names.append(text)
        buffer.clear()

    for kind, text in chunks:
        if kind == "i":
            buffer.append(text)
        elif text.strip():
            flush()
        elif buffer:
            # Keep whitespace that sits between italic words of one name.
            buffer.append(text)
    flush()
    return names


def _pick_name(italics: list[str]) -> str | None:
    for text in italics:
        words = text.split()
        if len(words) >= 2 and words[0][:1].isupper() and words[1][:1].islower():
            return " ".join(words[:2]) if len(words) > 2 and words[2][:1].isupper() else text
        if len(words) == 1 and words[0][:1].isupper() and words[0][:1].isalpha():
            return words[0]
    return italics[0] if italics else None


def _authors_after_name(cell_text: str, name: str | None) -> str:
    if not name:
        return ""
    index = cell_text.find(name)
    rest = cell_text[index + len(name) :] if index >= 0 else cell_text
    rest = re.sub(r"\s+\d+(?:,\d+)*$", "", rest).strip(" ,.;")
    return rest[:300]


def parse_names(xml_text: str, meta: dict) -> list[dict]:
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return []
    references: dict[str, str] = {}
    for ref in root.iter():
        if _local(ref.tag) not in {"ref", "element-citation", "mixed-citation"}:
            continue
        rid = ref.attrib.get("id")
        doi = None
        for node in ref.iter():
            if _local(node.tag) == "ext-link" or _local(node.tag) == "pub-id":
                value = (node.attrib.get("{http://www.w3.org/1999/xlink}href") or node.text or "").strip()
                if "10." in value:
                    doi = value.split("doi.org/")[-1]
                    break
        if rid and doi:
            references[rid] = doi
    rows: list[dict] = []
    for table in root.iter():
        if _local(table.tag) != "table":
            continue
        header: list[str] = []
        for tr in table.iter():
            if _local(tr.tag) != "tr":
                continue
            cells = [child for child in list(tr) if _local(child.tag) in {"td", "th"}]
            if not cells:
                continue
            texts = [_cell_text(cell) for cell in cells]
            if not header:
                joined = " ".join(texts).casefold()
                if "proposed as" in joined and "name" in joined:
                    header = [text.casefold() for text in texts]
                continue
            def column(label: str) -> int | None:
                for index, value in enumerate(header):
                    if label in value:
                        return index
                return None

            name_i = column("name")
            act_i = column("proposed")
            type_i = column("type")
            ref_i = column("reference")
            if name_i is None or name_i >= len(cells):
                continue
            italics = _italic_names(cells[name_i])
            name = _pick_name(italics)
            if not name:
                continue
            act = texts[act_i] if act_i is not None and act_i < len(texts) else ""
            if not ACT_RE.search(act):
                continue
            type_strain = texts[type_i] if type_i is not None and type_i < len(texts) else ""
            ref_label = texts[ref_i] if ref_i is not None and ref_i < len(texts) else ""
            xref = None
            if ref_i is not None and ref_i < len(cells):
                for node in cells[ref_i].iter():
                    if _local(node.tag) == "xref" and node.attrib.get("rid"):
                        xref = node.attrib.get("rid")
                        break
            rows.append(
                {
                    "list_type": meta.get("list_type"),
                    "list_number": meta.get("list_number") or "",
                    "list_doi": meta.get("doi") or "",
                    "list_date": meta.get("date") or "",
                    "list_pmcid": meta.get("pmcid") or "",
                    "name": name,
                    "nomenclatural_act": ACT_RE.search(act).group(1) if ACT_RE.search(act) else act,
                    "authors": _authors_after_name(texts[name_i], name),
                    "type_strain": type_strain,
                    "effective_publication_doi": references.get(xref or "", ""),
                    "reference_label": ref_label,
                    "source": f"europepmc:{meta.get('pmcid')}",
                }
            )
    return rows


def merge_records(primary: list[dict], extra: list[dict]) -> list[dict]:
    by_key: dict[str, dict] = {}
    for row in primary + extra:
        key = (row.get("doi") or row.get("pmcid") or row.get("title") or "").lower()
        if not key:
            continue
        current = by_key.get(key, {})
        for field, value in row.items():
            if value and not current.get(field):
                current[field] = value
        by_key[key] = current
    return list(by_key.values())


def harvest() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    epmc_path = CACHE / "epmc.json"
    crossref_path = CACHE / "crossref.json"
    if epmc_path.exists() and crossref_path.exists():
        epmc = json.loads(epmc_path.read_text(encoding="utf-8"))
        crossref = json.loads(crossref_path.read_text(encoding="utf-8"))
        print("loaded cached discovery", len(epmc), len(crossref), flush=True)
    else:
        print("discovering Europe PMC", flush=True)
        epmc = discover_europepmc()
        epmc_path.write_text(json.dumps(epmc), encoding="utf-8")
        print("europepmc", len(epmc), flush=True)
        print("discovering Crossref", flush=True)
        crossref = discover_crossref()
        crossref_path.write_text(json.dumps(crossref), encoding="utf-8")
        print("crossref", len(crossref), flush=True)
    records = merge_records(epmc, crossref)
    print("unique lists", len(records), flush=True)
    epmc_dois = {(row.get("doi") or "").lower() for row in epmc if row.get("doi")}
    looked = 0
    for row in records:
        doi = (row.get("doi") or "").lower()
        if doi and doi not in epmc_dois and not row.get("pmcid"):
            looked += 1
            if looked % 10 == 0:
                print("doi lookup", looked, doi, flush=True)
            try:
                extra = lookup_pmcid(doi)
            except (RuntimeError, urllib.error.HTTPError, urllib.error.URLError, TimeoutError):
                extra = {}
            for field, value in extra.items():
                if value and not row.get(field):
                    row[field] = value
            time.sleep(0.2)
    print("doi lookups", looked, flush=True)

    manifest: list[dict] = []
    index: list[dict] = []
    for row in sorted(records, key=lambda item: (item.get("date") or "", item.get("doi") or "")):
        title = row.get("title") or ""
        pmcid = row.get("pmcid")
        xml_text = download_fulltext(pmcid) if pmcid else None
        number = _list_number(title, xml_text)
        row["list_number"] = number
        if xml_text:
            names = parse_names(xml_text, row)
            if names:
                status = "parsed"
                note = ""
                source = f"europepmc:{pmcid}"
            else:
                status = "fulltext_unparsed"
                note = "Europe PMC full text had no Validation/Notification name table this parser could read"
                source = f"europepmc:{pmcid}"
            index.extend(names)
        elif pmcid:
            status = "fulltext_unavailable"
            note = "Europe PMC record has a PMCID but fullTextXML was empty or not JATS"
            source = ""
            names = []
        else:
            status = "blocked_no_fulltext"
            note = (
                "No Europe PMC full text. microbiologyresearch.org returned HTTP 403 "
                "Cloudflare challenge to this client; /deliver/ is disallowed by robots.txt. Not bypassed."
            )
            source = ""
            names = []
        manifest.append(
            {
                "list_type": row.get("list_type") or "",
                "list_number": number or "",
                "doi": row.get("doi") or "",
                "date": row.get("date") or "",
                "volume": row.get("volume") or "",
                "issue": row.get("issue") or "",
                "title": title,
                "pmcid": pmcid or "",
                "open_access": row.get("open_access") or "",
                "parse_status": status,
                "fulltext_source": source,
                "n_names": len(names) if xml_text else 0,
                "note": note,
            }
        )
        time.sleep(0.2)
        print(status, row.get("doi"), number, manifest[-1]["n_names"], flush=True)

    OUT.mkdir(parents=True, exist_ok=True)
    _write_tsv(MANIFEST_PATH, MANIFEST_FIELDS, manifest)
    _write_tsv(INDEX_PATH, INDEX_FIELDS, index)
    print("manifest", len(manifest), "names", len(index), flush=True)


def _write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def _norm_name(name: str) -> str:
    name = name.replace("_", " ")
    name = re.sub(r"\s+", " ", name).strip()
    name = re.sub(r"^Candidatus\s+", "", name, flags=re.I)
    return name.casefold()


def _strain_tokens(text: str | None) -> set[str]:
    if not text:
        return set()
    return {re.sub(r"\s+", "", match.group(1)).casefold() for match in STRAIN_RE.finditer(text)}


def _candidate_names(record: dict) -> list[str]:
    raw = [record.get("name"), record.get("seed_name"), record.get("basonym"), *(record.get("synonyms") or [])]
    names: list[str] = []
    for value in raw:
        if not value or not isinstance(value, str):
            continue
        cleaned = re.sub(r"\s+", " ", value).strip()
        if BINOMIAL_RE.match(cleaned.split("(")[0].strip()) or BINOMIAL_RE.match(cleaned):
            names.append(cleaned.split("(")[0].strip())
    # Preserve order, drop duplicates.
    seen: set[str] = set()
    ordered: list[str] = []
    for name in names:
        key = _norm_name(name)
        if key not in seen:
            seen.add(key)
            ordered.append(name)
    return ordered


def cross_check() -> None:
    if not INDEX_PATH.exists() or not MANIFEST_PATH.exists():
        raise SystemExit("Run the harvest before --cross-check")
    with INDEX_PATH.open(encoding="utf-8") as handle:
        index = list(csv.DictReader(handle, delimiter="\t"))
    by_name: dict[str, list[dict]] = {}
    by_strain: dict[str, list[dict]] = {}
    for row in index:
        by_name.setdefault(_norm_name(row["name"]), []).append(row)
        for token in _strain_tokens(row.get("type_strain")):
            by_strain.setdefault(token, []).append(row)
    records = [json.loads(line) for line in SPECIES_PATH.read_text(encoding="utf-8").splitlines() if line.strip()]
    status_rows: list[dict] = []
    confirmed = 0
    changed = 0
    for record in records:
        previous = record.get("validation_status")
        seed = record.get("curator_validation_status") or ""
        library_tokens: set[str] = set()
        for strain in record.get("type_strain") or []:
            library_tokens |= _strain_tokens(strain if isinstance(strain, str) else "")
        hits: list[tuple[str, dict]] = []
        for candidate in _candidate_names(record):
            for row in by_name.get(_norm_name(candidate), []):
                hits.append((candidate, row))
        strain_only: list[dict] = []
        if not hits:
            for token in library_tokens:
                for row in by_strain.get(token, []):
                    if row not in strain_only:
                        strain_only.append(row)
        chosen = _prefer_validation(hits)
        note = ""
        matched_name = ""
        act = ""
        cross_status = "not_in_parsed_lists"
        if chosen:
            matched_name, row = chosen
            act = row.get("nomenclatural_act") or ""
            list_tokens = _strain_tokens(row.get("type_strain"))
            if library_tokens and list_tokens and not (library_tokens & list_tokens):
                cross_status = "name_match_type_strain_conflict"
                note = f"library={sorted(library_tokens)} list={sorted(list_tokens)}"
            elif library_tokens and list_tokens:
                cross_status = "confirmed_name_and_type_strain"
                note = "shared " + ",".join(sorted(library_tokens & list_tokens))
            else:
                cross_status = "confirmed_name_type_strain_not_in_list" if not list_tokens else "confirmed_name_library_lacks_strain"
                note = "type strain compared only where both sides recorded one"
            if cross_status.startswith("confirmed"):
                _apply_confirmation(record, row)
                confirmed += 1
        elif strain_only:
            cross_status = "type_strain_hit_different_name"
            note = "; ".join(f"{row['name']} ({row.get('list_doi')})" for row in strain_only[:3])
        change = _seed_change(seed, cross_status, previous)
        if change.startswith("changed"):
            changed += 1
        record["ijsem_crosscheck_status"] = cross_status
        record["ijsem_crosscheck_note"] = note
        record["ijsem_crosscheck_retrieved"] = RETRIEVED
        status_rows.append(
            {
                "name": record["name"],
                "seed_curator_validation_status": seed,
                "previous_validation_status": previous or "",
                "ijsem_crosscheck_status": cross_status,
                "matched_name": matched_name,
                "matched_act": act,
                "type_strain_note": note,
                "validation_list_number": record.get("validation_list_number") or "",
                "validation_list_doi": record.get("validation_list_doi") or "",
                "validation_list_date": record.get("validation_list_date") or "",
                "list_type": (chosen[1].get("list_type") if chosen and cross_status.startswith("confirmed") else ""),
                "change_versus_october_seed": change,
            }
        )
    with SPECIES_PATH.open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
    _write_tsv(STATUS_PATH, STATUS_FIELDS, status_rows)
    print("species", len(records), "confirmed", confirmed, "seed_changes", changed, flush=True)


def _prefer_validation(hits: list[tuple[str, dict]]) -> tuple[str, dict] | None:
    if not hits:
        return None

    def rank(item: tuple[str, dict]) -> tuple[int, str]:
        row = item[1]
        validation = 0 if row.get("list_type") == "validation" else 1
        return (validation, row.get("list_date") or "")

    # Prefer a validation-list row, then the latest date.
    validation = [item for item in hits if item[1].get("list_type") == "validation"]
    pool = validation or hits
    pool.sort(key=rank)
    return pool[-1] if not validation else sorted(validation, key=lambda item: item[1].get("list_date") or "")[-1]


def _apply_confirmation(record: dict, row: dict) -> None:
    """Fill list fields from a parsed row. Do not downgrade a status already verified from a paper."""
    if record.get("validation_status_verified") and record.get("validation_status") not in {None, "", "validly published"}:
        record["ijsem_crosscheck_conflict_with_verified"] = (
            f"parsed list {row.get('list_doi')} would mark validly published; kept {record.get('validation_status')}"
        )
        return
    record["validation_status"] = "validly published"
    record["validation_status_verified"] = True
    number = row.get("list_number") or ""
    if row.get("list_type") == "validation" and number:
        record["validation_list"] = f"Validation List no. {number}"
        record["validation_list_number"] = int(number)
    else:
        record["validation_list"] = record.get("validation_list") or (
            f"Notification list {row.get('list_doi')}" if row.get("list_type") == "notification" else None
        )
        record["validation_list_number"] = int(number) if number else record.get("validation_list_number")
    record["validation_list_doi"] = row.get("list_doi") or record.get("validation_list_doi")
    record["validation_list_date"] = row.get("list_date") or record.get("validation_list_date")
    record["validation_status_provenance"] = (
        f"Parsed from Europe PMC full text {row.get('list_pmcid')} ({row.get('list_type')} "
        f"{('no. ' + number) if number else row.get('list_doi')}, {row.get('list_date')}), retrieved {RETRIEVED}. "
        "Publisher HTML was not used."
    )
    if row.get("effective_publication_doi") and not record.get("protologue_doi"):
        record["protologue_doi"] = row["effective_publication_doi"]
        record["protologue_doi_provenance"] = f"effective-publication DOI cited by {row.get('list_doi')}"


def _seed_change(seed: str, cross_status: str, previous: str | None) -> str:
    confirmed = cross_status.startswith("confirmed")
    seed_fold = (seed or "").casefold()
    seed_valid = "validly published" in seed_fold and "not validly" not in seed_fold and "illegitimate" not in seed_fold
    seed_invalid = "not validly" in seed_fold or "non valid" in seed_fold or seed_fold in {"", "unknown"}
    if confirmed and seed_invalid:
        return "changed: seed not confirmed valid, parsed list confirms valid publication"
    if confirmed and seed_valid:
        return "unchanged: seed already validly published; parsed list agrees"
    if confirmed and "illegitimate" in seed_fold:
        return "unchanged: seed records a validly published illegitimate name; parsed list agrees the name was published"
    if not confirmed and seed_valid:
        return "not reconfirmed: seed says validly published but the name is absent from the lists whose full text was parsed"
    if cross_status == "name_match_type_strain_conflict":
        return "conflict: name matched a parsed list but type strain did not"
    if cross_status == "type_strain_hit_different_name":
        return "review: a parsed list uses this type strain under a different name"
    return "unchanged: not in parsed lists"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cross-check", action="store_true", help="Match the harvested index to the 572-species library")
    parser.add_argument("--harvest", action="store_true", help="Discover and parse lists")
    args = parser.parse_args()
    if args.harvest or not args.cross_check:
        harvest()
    if args.cross_check:
        cross_check()


if __name__ == "__main__":
    main()
