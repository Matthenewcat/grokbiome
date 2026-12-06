"""Article-by-article check of every species in the team catalogue.

Europe PMC is searched for each binomial. Papers are split into the short
announcement, the full description, an IJSEM validation or notification list,
and any other articles. 16S dates are ENA first_public. LPSN HTML is not
bulk-downloaded; nomenclatural standing uses the parsed IJSEM index plus the
papers found here.
"""

from __future__ import annotations

import csv
import html
import json
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEAMS = ROOT / "data" / "teams"
CACHE = TEAMS / ".cache" / "verify"
SPECIES_TSV = TEAMS / "culturomics_species_by_team.tsv"
INDEX = ROOT / "data" / "validation_lists" / "ijsem_validation_index.tsv"
LIB = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
UA = {"User-Agent": "grokbiome/0.1 (article verification; https://github.com/Matthenewcat/grokbiome)"}

ACC_RE = re.compile(r"\b([A-Z]{1,2}_?\d{5,8})\b")
TEAM_SIGNALS = {
    "IHUMI": ("marseille", "urmit", "mediterran", "méditerran", "ihu", "aix-marseille", "timone", "lagier", "fournier", "raoult", "million"),
    "CLAVEL": ("aachen", "rwth", "clavel", "freising", "hitch"),
    "WANG": ("columbia", "wang"),
    "SOMMER": ("dtu", "lyngby", "sommer", "armetta"),
    "HONDA": ("keio", "riken", "honda", "furuichi"),
    "FISCHBACH": ("stanford", "fischbach"),
    "SEOUL": ("seoul", "huh", "yeo"),
    "BGI": ("bgi", "shenzhen", "kristiansen", "zou"),
    "LAWLEY": ("sanger", "wellcome", "lawley", "hinxton", "forster"),
    "POYET": ("poyet", "broad institute", "massachusetts institute"),
    "LIU": ("liu c", "chinese academy", "beijing", "hgm"),
    "BAE": ("kyung hee", "bae"),
    "KRIBB": ("kribb", "kctc", "bioscience and biotechnology"),
}


def plain(text: str | None) -> str:
    text = html.unescape(text or "")
    text = re.sub(r"<[^>]+>", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def _get(url: str, timeout: int = 45) -> bytes:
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


def journal_of(hit: dict) -> str:
    info = hit.get("journalInfo") or {}
    if isinstance(info, dict):
        journal = info.get("journal") or {}
        if isinstance(journal, dict) and journal.get("title"):
            return journal["title"]
        if info.get("journalTitle"):
            return str(info["journalTitle"])
    return ""


def classify(hit: dict) -> str:
    title = plain(hit.get("title")).casefold()
    journal = journal_of(hit).casefold()
    if "validation list" in title or "notification that new names" in title or title.startswith("notification list"):
        return "validation"
    announcement = (
        "new microbes" in journal
        or "a new bacterial species isolated" in title
        or "new species announcement" in title
        or "genome announcement" in title
    )
    full = (
        "genome sequence and description" in title
        or "non-contiguous finished genome" in title
        or "taxonogenom" in title
        or "genomic and phenotypic" in title
        or "standards in genomic sciences" in journal
        or "antonie van leeuwenhoek" in journal
        or "microbiologyopen" in journal
        or ("ijsem" in journal or "systematic and evolutionary microbiology" in journal)
        and "sp. nov" in title
        and "validation list" not in title
    )
    if announcement and not full:
        return "announcement"
    if full:
        return "full"
    if announcement:
        return "announcement"
    if "sp. nov" in title or "gen. nov" in title:
        return "full"
    return "other"


def search_species(name: str) -> list[dict]:
    query = f'"{name}" AND ("sp. nov" OR "new bacterial species" OR "Validation List" OR "genome sequence and description" OR taxonogenom OR "New Species Announcement")'
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
        + urllib.parse.quote(query)
        + "&format=json&pageSize=25&resultType=core"
    )
    payload = json.loads(_get(url))
    hits = payload.get("resultList", {}).get("result", [])
    kept = []
    token = name.casefold()
    for hit in hits:
        blob = plain(f"{hit.get('title')} {hit.get('abstractText')}").casefold()
        if token not in blob:
            continue
        kept.append(
            {
                "doi": hit.get("doi") or "",
                "pmid": hit.get("pmid") or "",
                "year": hit.get("pubYear") or "",
                "date": (hit.get("firstPublicationDate") or "")[:10],
                "title": plain(hit.get("title")),
                "journal": journal_of(hit),
                "authors": plain(hit.get("authorString")),
                "affiliation": plain(hit.get("affiliation")),
                "abstract": plain(hit.get("abstractText")),
                "class": classify(hit),
            }
        )
    return kept


def accessions_in(text: str) -> list[str]:
    found = []
    for match in ACC_RE.finditer(text):
        token = match.group(1).split(".")[0]
        if token.startswith(("NR_", "NZ_", "NM_")):
            continue
        if token not in found:
            found.append(token)
    return found


def team_match(team: str, paper: dict) -> bool:
    blob = f"{paper.get('affiliation','')} {paper.get('authors','')}".casefold()
    return any(signal in blob for signal in TEAM_SIGNALS.get(team, ()))


def ena_dates(accessions: list[str]) -> dict[str, str]:
    found: dict[str, str] = {}
    for start in range(0, len(accessions), 40):
        chunk = accessions[start : start + 40]
        query = " OR ".join(f'accession="{acc}"' for acc in chunk)
        url = (
            "https://www.ebi.ac.uk/ena/portal/api/search?result=sequence&format=tsv&fields=accession,first_public&query="
            + urllib.parse.quote(query)
        )
        try:
            text = _get(url, timeout=60).decode("utf-8", "replace")
        except RuntimeError:
            continue
        for line in text.splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 2 and parts[1] and parts[1] != "null":
                found[parts[0].split(".")[0]] = parts[1]
        time.sleep(0.15)
    return found


def load_validation() -> dict[str, list[dict]]:
    grouped: dict[str, list[dict]] = {}
    if not INDEX.exists():
        return grouped
    with INDEX.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            grouped.setdefault(row["name"].casefold(), []).append(row)
    return grouped


def pick(papers: list[dict], kind: str) -> dict | None:
    choices = [paper for paper in papers if paper["class"] == kind and paper.get("doi")]
    if not choices:
        return None
    choices.sort(key=lambda paper: paper.get("date") or paper.get("year") or "9999")
    return choices[0]


def one(row: dict, validation: dict[str, list[dict]]) -> dict:
    name = row["species"]
    slug = re.sub(r"[^a-z0-9]+", "-", name.casefold()).strip("-")
    path = CACHE / f"{row['team']}--{slug}.json"
    if path.exists() and path.stat().st_size > 20:
        return json.loads(path.read_text(encoding="utf-8"))
    try:
        papers = search_species(name)
        error = ""
    except RuntimeError as exc:
        papers = []
        error = str(exc)
    lists = validation.get(name.casefold(), [])
    for item in lists:
        doi = item.get("list_doi") or ""
        if doi and not any(paper.get("doi") == doi for paper in papers):
            papers.append(
                {
                    "doi": doi,
                    "pmid": "",
                    "year": (item.get("list_date") or "")[:4],
                    "date": item.get("list_date") or "",
                    "title": f"{item.get('list_type') or 'list'} {item.get('list_number') or ''}".strip(),
                    "journal": "International Journal of Systematic and Evolutionary Microbiology",
                    "authors": "",
                    "affiliation": "",
                    "abstract": item.get("name") or "",
                    "class": "validation",
                }
            )
    announcement = pick(papers, "announcement")
    full = pick(papers, "full")
    validation_paper = pick(papers, "validation")
    used = {paper.get("doi") for paper in (announcement, full, validation_paper) if paper}
    others = [paper for paper in papers if paper.get("doi") and paper.get("doi") not in used]
    primary = full or announcement or (papers[0] if papers else None)
    article_acc = accessions_in((primary or {}).get("abstract", ""))
    result = {
        "team": row["team"],
        "species": name,
        "stored_accession": row.get("16S_accession") or "",
        "stored_date": row.get("date_16S_deposit") or "",
        "papers": papers,
        "announcement": announcement,
        "full": full,
        "validation": validation_paper,
        "others": others,
        "article_accessions": article_acc,
        "affiliation_ok": bool(primary and team_match(row["team"], primary)),
        "error": error,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result), encoding="utf-8")
    return result


def harvest() -> None:
    rows = list(csv.DictReader(SPECIES_TSV.open(encoding="utf-8"), delimiter="\t"))
    validation = load_validation()
    pending = []
    for row in rows:
        slug = re.sub(r"[^a-z0-9]+", "-", row["species"].casefold()).strip("-")
        path = CACHE / f"{row['team']}--{slug}.json"
        if not path.exists():
            pending.append(row)
    print("pending", len(pending), "of", len(rows), flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(one, row, validation) for row in pending]
        for future in as_completed(futures):
            future.result()
            done += 1
            if done % 25 == 0:
                print("fetched", done, flush=True)
    print("harvest complete", flush=True)


def _paper_cols(paper: dict | None) -> tuple[str, str]:
    if not paper:
        return "", ""
    return paper.get("doi") or "", paper.get("year") or (paper.get("date") or "")[:4]


def finalize() -> None:
    rows = list(csv.DictReader(SPECIES_TSV.open(encoding="utf-8"), delimiter="\t"))
    results = []
    accessions: set[str] = set()
    for row in rows:
        slug = re.sub(r"[^a-z0-9]+", "-", row["species"].casefold()).strip("-")
        path = CACHE / f"{row['team']}--{slug}.json"
        if path.exists():
            item = json.loads(path.read_text(encoding="utf-8"))
        else:
            item = {"papers": [], "announcement": None, "full": None, "validation": None, "others": [], "article_accessions": [], "affiliation_ok": False, "error": "not fetched"}
        item["row"] = row
        for acc in item.get("article_accessions") or []:
            accessions.add(acc)
        if row.get("16S_accession"):
            accessions.add(row["16S_accession"].split(".")[0])
        results.append(item)
    print("ena", len(accessions), flush=True)
    dates = ena_dates(sorted(accessions))
    corrections = []
    report = []
    for item in results:
        row = item["row"]
        ann_doi, ann_year = _paper_cols(item.get("announcement"))
        full_doi, full_year = _paper_cols(item.get("full"))
        val_doi, val_year = _paper_cols(item.get("validation"))
        other = "; ".join(f"{paper.get('doi')} ({paper.get('year') or (paper.get('date') or '')[:4]})" for paper in item.get("others") or [] if paper.get("doi"))
        dates_found = [paper.get("date") for paper in item.get("papers") or [] if paper.get("date")]
        first_article = min(dates_found) if dates_found else ""
        primary = item.get("full") or item.get("announcement")
        article_acc = ""
        for acc in item.get("article_accessions") or []:
            if acc in dates:
                article_acc = acc
                break
        if not article_acc and item.get("article_accessions"):
            article_acc = item["article_accessions"][0]
        stored = (row.get("16S_accession") or "").split(".")[0]
        ena = dates.get(stored) or dates.get(article_acc) or ""
        status = "verified"
        notes = []
        if item.get("error"):
            status = "unresolved"
            notes.append("Europe PMC search failed")
        if not primary and not item.get("validation"):
            status = "unresolved"
            notes.append("no protologue found")
        elif primary and not item.get("affiliation_ok"):
            if status == "verified":
                status = "unresolved"
            notes.append("author affiliation does not match the assigned team")
        if article_acc and stored and article_acc != stored:
            notes.append(f"article quotes {article_acc}; table has {stored}")
            if stored.startswith(("NR_", "NZ_")) or not stored:
                row["16S_accession"] = article_acc
                status = "corrected"
                corrections.append((row["team"], row["species"], "16S accession", stored, article_acc))
        elif article_acc and not stored:
            row["16S_accession"] = article_acc
            status = "corrected"
            notes.append(f"16S accession filled from the article: {article_acc}")
            corrections.append((row["team"], row["species"], "16S accession", "", article_acc))
        used_acc = (row.get("16S_accession") or "").split(".")[0]
        if ena and used_acc in dates and row.get("date_16S_deposit") != dates[used_acc]:
            old = row.get("date_16S_deposit") or ""
            row["date_16S_deposit"] = dates[used_acc]
            row["date_source"] = f"ENA first_public of {used_acc}"
            row["date_certain"] = "yes"
            if old != dates[used_acc]:
                status = "corrected"
                notes.append(f"ENA first_public {dates[used_acc]} replaces {old or 'blank'}")
                corrections.append((row["team"], row["species"], "16S date", old, dates[used_acc]))
        report.append(
            {
                **{key: row.get(key, "") for key in row},
                "doi_announcement": ann_doi,
                "year_announcement": ann_year,
                "doi_full_description": full_doi,
                "year_full_description": full_year,
                "doi_validation_list": val_doi,
                "year_validation_list": val_year,
                "doi_other": other,
                "first_article_date": first_article,
                "article_title": (primary or {}).get("title", ""),
                "article_journal": (primary or {}).get("journal", ""),
                "article_pmid": (primary or {}).get("pmid", ""),
                "affiliation": (primary or {}).get("affiliation", ""),
                "article_16s_accession": article_acc,
                "ena_first_public": ena,
                "verification_status": status,
                "verification_note": "; ".join(notes),
            }
        )
    # Renumber dated rows. Culturomics flags are left unchanged.
    from collections import defaultdict

    by = defaultdict(list)
    for row in report:
        by[row["team"]].append(row)
    order = ["IHUMI", "CLAVEL", "WANG", "SOMMER", "HONDA", "FISCHBACH", "SEOUL", "BGI", "LAWLEY", "POYET", "LIU", "BAE", "KRIBB"]
    for code in order:
        dated = [row for row in by[code] if row.get("date_certain") == "yes" and row.get("date_16S_deposit")]
        dated.sort(key=lambda row: (row["date_16S_deposit"], row.get("16S_accession") or "", row["species"]))
        for index, row in enumerate(dated, start=1):
            row["id_all"] = f"{code}-{index:04d}"
            row["team_number"] = row["id_all"]
        cult = [row for row in dated if row.get("culturomics_flag") == "yes"]
        for index, row in enumerate(cult, start=1):
            row["id_culturomics"] = f"{code}-C-{index:04d}"
    extra = [
        "doi_announcement", "year_announcement", "doi_full_description", "year_full_description",
        "doi_validation_list", "year_validation_list", "doi_other", "first_article_date",
        "article_title", "article_journal", "article_pmid", "affiliation",
        "article_16s_accession", "ena_first_public", "verification_status", "verification_note",
    ]
    base = list(rows_fieldnames())
    out_fields = base + [field for field in extra if field not in base]
    with SPECIES_TSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=out_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for code in order:
            block = by[code]
            block.sort(key=lambda row: (row.get("id_all") == "", row.get("id_all") or "", row["species"]))
            writer.writerows(block)
    report_path = TEAMS / "species_verification.tsv"
    with report_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=out_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for code in order:
            for row in by[code]:
                writer.writerow(row)
    change = TEAMS / "VERIFICATION_CHANGELOG.tsv"
    with change.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["team", "species", "field", "old", "new"])
        writer.writerows(corrections)
    from collections import Counter
    counts = Counter((row["team"], row["verification_status"]) for row in report)
    for key in sorted(counts):
        print(key, counts[key], flush=True)
    print("corrections", len(corrections), "report", len(report), flush=True)


def rows_fieldnames() -> list[str]:
    with SPECIES_TSV.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t").fieldnames or [])


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "--finalize":
        finalize()
    else:
        harvest()
        finalize()
