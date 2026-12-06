"""Build per-team culturomics catalogues and the chronology figure.

Publication discovery uses Europe PMC author searches. A name is kept when a
title or abstract says sp. nov. Dates are ENA first_public of the INSDC 16S
record, or NCBI CreateDate of that record. RefSeq NR_/NZ_ dates are not used;
the primary INSDC accession is taken from the esummary extra field.
"""

from __future__ import annotations

import csv
import html
import json
import os
import re
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEAMS = ROOT / "data" / "teams"
CACHE = TEAMS / ".cache"
SPECIES = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
INDEX = ROOT / "data" / "validation_lists" / "ijsem_validation_index.tsv"
UA = {"User-Agent": "grokbiome/0.1 (team chronology; https://github.com/Matthenewcat/grokbiome)"}

SP_NOV = re.compile(
    r"\b([A-Z][a-z]{2,}(?:\s+[a-z]{3,}){1,2})\s+(?:(?:gen|comb)\.\s*nov\.?,?\s+)?sp\.\s*nov",
)
PRIMARY = re.compile(r"\|gb\|([A-Z]{1,2}_?\d+\.\d+)|(?:^|\|)([A-Z]{1,2}\d{5,8})(?:\||$)")

# Author queries are deliberately narrow so a common surname does not import
# unrelated homonyms. Coverage limits are stated in the team note.
TEAM_QUERIES: dict[str, dict] = {
    "CLAVEL": {
        "label": "Clavel, RWTH Aachen (miBC, HiBC)",
        "queries": [
            'AUTH:"Clavel T" AND ("sp. nov" OR "gen. nov" OR culturomics OR miBC OR HiBC)',
            'AUTH:"Lagkouvardos I" AND ("sp. nov" OR "gen. nov" OR miBC)',
            'AUTH:"Hitch T" AND AUTH:"Clavel T"',
        ],
    },
    "WANG": {
        "label": "Wang, Columbia (robotic culturomics)",
        "queries": [
            'AUTH:"Wang HH" AND (AUTH:"Huang Y" OR culturomics OR "sp. nov") AND (gut OR intestinal OR faeces OR feces)',
        ],
    },
    "SOMMER": {
        "label": "Sommer, DTU (metagenome-guided culturomics)",
        "queries": [
            'AUTH:"Sommer MO" AND (culturomics OR "sp. nov" OR "gen. nov" OR isolate) AND (gut OR intestinal OR faeces OR feces)',
            'AUTH:"Armetta J" AND (AUTH:"Sommer" OR culturomics OR "sp. nov")',
        ],
    },
    "HONDA": {
        "label": "Honda, Keio/RIKEN",
        "queries": [
            'AUTH:"Furuichi M" AND (AUTH:"Honda K" OR "sp. nov" OR culturomics OR gut)',
            'AUTH:"Honda K" AND AUTH:"Atarashi K" AND ("sp. nov" OR culturomics OR "novel species")',
        ],
    },
    "FISCHBACH": {
        "label": "Fischbach, Stanford (defined communities)",
        "queries": [
            'AUTH:"Fischbach MA" AND (AUTH:"Cheng AG" OR "sp. nov" OR culturomics OR "defined communit")',
        ],
    },
    "SEOUL": {
        "label": "Seoul (Huh, Park, Yeo; SNU)",
        "queries": [
            'AUTH:"Huh CS" AND (gut OR faeces OR feces OR culturomics OR "sp. nov")',
            'AUTH:"Yeo S" AND (AUTH:"Huh CS" OR AUTH:"Park H") AND (gut OR "sp. nov" OR culturomics)',
        ],
    },
    "BGI": {
        "label": "BGI-Shenzhen (Zou, Xiao, Kristiansen; CGR)",
        "queries": [
            'AUTH:"Zou Y" AND (AUTH:"Xiao L" OR AUTH:"Kristiansen K") AND (gut OR culturomics OR "sp. nov" OR "cultivated")',
            'AUTH:"Zou Y" AND "sp. nov" AND (gut OR faeces OR feces)',
        ],
    },
    "LAWLEY": {
        "label": "Lawley / Forster, Sanger (HBC)",
        "queries": [
            'AUTH:"Lawley TD" AND ("sp. nov" OR culturomics OR "culture collection" OR HBC OR "unculturable")',
            'AUTH:"Forster SC" AND ("sp. nov" OR "culture collection" OR gut)',
            'AUTH:"Browne HP" AND AUTH:"Lawley TD"',
        ],
    },
    "POYET": {
        "label": "Poyet, BIO-ML",
        "queries": [
            'AUTH:"Poyet M" AND (gut OR isolate OR "sp. nov" OR BIO-ML OR culturomics)',
        ],
    },
    "LIU": {
        "label": "Liu, hGMB cultured biobank",
        "queries": [
            'AUTH:"Liu C" AND AUTH:"Du MX" AND (gut OR "sp. nov" OR biobank OR culturomics)',
            'AUTH:"Liu C" AND "sp. nov" AND (AUTH:"Du MX" OR hGMB OR "cultured biobank")',
        ],
    },
    "BAE": {
        "label": "Bae, Kyung Hee (not the Seoul team)",
        "queries": [
            'AUTH:"Bae JW" AND ("sp. nov" OR "gen. nov") AND (faeces OR feces OR gut OR faecal OR fecal)',
        ],
    },
    "KRIBB": {
        "label": "KRIBB / KCTC human-faeces descriptions",
        "queries": [
            'AUTH:"Lee KC" AND AUTH:"Kim JS" AND "sp. nov" AND (faeces OR feces)',
            'AUTH:"Kim BC" AND ("human faeces" OR "human feces") AND ("sp. nov" OR "gen. nov")',
        ],
    },
}


def _get(url: str, timeout: int = 60) -> bytes:
    delay = 1.5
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


def epmc(query: str) -> list[dict]:
    cursor = "*"
    rows: list[dict] = []
    while True:
        url = (
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
            + urllib.parse.quote(query)
            + "&format=json&pageSize=100&resultType=core&cursorMark="
            + urllib.parse.quote(cursor)
        )
        payload = json.loads(_get(url))
        hits = payload.get("resultList", {}).get("result", [])
        if not hits:
            break
        rows.extend(hits)
        nxt = payload.get("nextCursorMark")
        if not nxt or nxt == cursor or len(rows) > 800:
            break
        cursor = nxt
        time.sleep(0.25)
    return rows


def plain(text: str | None) -> str:
    text = html.unescape(text or "")
    text = re.sub(r"<[^>]+>", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def species_in(text: str) -> list[str]:
    found: list[str] = []
    for match in SP_NOV.finditer(text):
        name = re.sub(r"\s+", " ", match.group(1)).strip()
        parts = name.split()
        if len(parts) >= 2 and parts[-1] not in {"gen", "comb", "sp", "nov"}:
            binomial = f"{parts[-2]} {parts[-1]}" if len(parts) > 2 else name
            # Prefer the last two words when a leading word is not the genus.
            if len(parts) == 2:
                binomial = name
            if binomial[0].isupper() and binomial.split()[1].islower():
                found.append(binomial)
    # unique, preserve order
    seen: set[str] = set()
    ordered: list[str] = []
    for name in found:
        key = name.casefold()
        if key not in seen:
            seen.add(key)
            ordered.append(name)
    return ordered


def human_relevant(team: str, title: str, abstract: str) -> bool:
    blob = f"{title} {abstract}".casefold()
    if team == "BAE":
        human = any(token in blob for token in ("human faec", "human fec", "crohn", "patient"))
        animal = any(token in blob for token in ("stork", "mouse", "fish", "beetle", "limpet", "prawn", "pheasant", "ibis", "avian"))
        return human and not animal
    if team == "KRIBB":
        return any(token in blob for token in ("human faec", "human fec", "human gut"))
    return True


def fulltext_species(pmcid: str) -> list[str]:
    path = CACHE / "xml" / f"{pmcid}.xml"
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists() or path.stat().st_size < 200:
        try:
            path.write_bytes(_get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML", timeout=90))
        except RuntimeError:
            return []
        time.sleep(0.2)
    raw = path.read_text(encoding="utf-8", errors="replace")
    raw = re.split(r"<ref-list|References", raw, maxsplit=1)[0]
    return species_in(plain(raw))


def harvest() -> dict[str, list[dict]]:
    cached = CACHE / "papers.json"
    if cached.exists() and not os.environ.get("REHARVEST"):
        print("using cached publication search", flush=True)
        return json.loads(cached.read_text(encoding="utf-8"))
    CACHE.mkdir(parents=True, exist_ok=True)
    all_rows: dict[str, list[dict]] = {}
    for code, spec in TEAM_QUERIES.items():
        papers: dict[str, dict] = {}
        for query in spec["queries"]:
            print("search", code, query[:80], flush=True)
            try:
                hits = epmc(query)
            except RuntimeError as exc:
                print("FAILED", code, exc, flush=True)
                continue
            for hit in hits:
                title = plain(hit.get("title"))
                abstract = plain(hit.get("abstractText"))
                if not human_relevant(code, title, abstract):
                    continue
                key = (hit.get("doi") or hit.get("id") or title).lower()
                species = species_in(f"{title} {abstract}")
                pmcid = hit.get("pmcid") or ""
                if pmcid and any(token in f"{title} {abstract}".casefold() for token in ("sp. nov", "gen. nov", "culturom", "collection", "biobank")):
                    species = list(dict.fromkeys(species + fulltext_species(pmcid)))
                current = papers.get(key)
                if current is None:
                    papers[key] = {
                        "team": code,
                        "pmid": hit.get("pmid") or "",
                        "doi": hit.get("doi") or "",
                        "year": hit.get("pubYear") or "",
                        "title": title,
                        "species_named": "; ".join(species),
                    }
                elif species:
                    have = [part.strip() for part in current["species_named"].split(";") if part.strip()]
                    for name in species:
                        if name not in have:
                            have.append(name)
                    current["species_named"] = "; ".join(have)
        all_rows[code] = list(papers.values())
        print(code, "papers", len(all_rows[code]), "with species", sum(1 for row in all_rows[code] if row["species_named"]), flush=True)
    return all_rows


def validation_lookup() -> dict[str, dict]:
    if not INDEX.exists():
        return {}
    found: dict[str, dict] = {}
    with INDEX.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            found.setdefault(row["name"].casefold(), row)
    return found


def ncbi_summary(ids: list[str]) -> dict[str, dict]:
    if not ids:
        return {}
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&retmode=json&id="
        + ",".join(ids)
    )
    payload = json.loads(_get(url))
    result = payload.get("result", {})
    return {uid: result[uid] for uid in result.get("uids", []) if uid in result}


def primary_accession(record: dict) -> str | None:
    extra = record.get("extra") or ""
    for pattern in (r"REF_SSU16S\|([A-Z]{1,2}\d+)", r"\|gb\|([A-Z]{1,2}_?\d+)"):
        match = re.search(pattern, extra)
        if match:
            return match.group(1).split(".")[0]
    accession = (record.get("accessionversion") or "").split(".")[0]
    if accession.startswith(("NR_", "NZ_", "NM_", "XM_", "XR_")):
        return None
    return accession or None


def ena_first_public(accessions: list[str]) -> dict[str, str]:
    found: dict[str, str] = {}
    for start in range(0, len(accessions), 40):
        chunk = accessions[start : start + 40]
        query = " OR ".join(f'accession="{acc}"' for acc in chunk)
        url = (
            "https://www.ebi.ac.uk/ena/portal/api/search?result=sequence&format=tsv&fields=accession,first_public&query="
            + urllib.parse.quote(query)
        )
        try:
            text = _get(url).decode("utf-8", "replace")
        except RuntimeError:
            continue
        for line in text.splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 2 and parts[1] and parts[1] != "null":
                found[parts[0].split(".")[0]] = parts[1]
        time.sleep(0.2)
    return found


def search_16s(name: str) -> list[str]:
    term = urllib.parse.quote(f'"{name}"[Organism] AND (16S ribosomal[Title] OR 16S rRNA[Title]) AND 200:3000[SLEN]')
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&retmode=json&retmax=15&term="
        + term
    )
    try:
        payload = json.loads(_get(url, timeout=30))
    except RuntimeError:
        return []
    return payload.get("esearchresult", {}).get("idlist", [])


def iso(value: str | None) -> str:
    if not value:
        return ""
    value = value.strip().replace("/", "-")
    parts = value.split("-")
    if len(parts) == 3 and len(parts[0]) == 4:
        return value[:10]
    if re.fullmatch(r"\d{4}", value):
        return value
    return value[:10]


def build() -> None:
    TEAMS.mkdir(parents=True, exist_ok=True)
    papers = harvest()
    (CACHE / "papers.json").write_text(json.dumps(papers), encoding="utf-8")
    validated = validation_lookup()
    # IHUMI from the curated library.
    library = [json.loads(line) for line in SPECIES.read_text(encoding="utf-8").splitlines() if line.strip()]
    records: list[dict] = []
    for record in library:
        records.append(
            {
                "team": "IHUMI",
                "species": record["name"],
                "type_strain": "; ".join(record.get("type_strain") or []),
                "rrna": (record.get("rrna_16s_accession") or "").split(".")[0],
                "genome": record.get("genome_assembly_accession") or "",
                "reference_doi": record.get("protologue_doi") or record.get("validation_list_doi") or "",
                "validation_status": record.get("validation_status") or record.get("curator_validation_status") or "",
            }
        )
    for code, rows in papers.items():
        seen: set[str] = set()
        for row in rows:
            for name in [part.strip() for part in row["species_named"].split(";") if part.strip()]:
                if code == "SEOUL" and not any(token in row["title"].casefold() for token in ("gut", "faec", "fec", "crohn", "intestin")):
                    continue
                key = name.casefold()
                if key in seen:
                    continue
                seen.add(key)
                hit = validated.get(key, {})
                status = ""
                if hit:
                    status = "validly published" if hit.get("list_type") in {"validation", "notification"} else hit.get("list_type", "")
                records.append(
                    {
                        "team": code,
                        "species": name,
                        "type_strain": "",
                        "rrna": "",
                        "genome": "",
                        "reference_doi": row["doi"],
                        "validation_status": status or "named in a team paper; not in the parsed open IJSEM lists",
                    }
                )
    # Resolve accessions for non-IHUMI names that have no accession yet.
    for record in records:
        if record["team"] != "IHUMI" and not record["rrna"]:
            record["ncbi_uids"] = search_16s(record["species"])
            time.sleep(0.12)
        else:
            record["ncbi_uids"] = []
    uids = [uid for row in records for uid in row.get("ncbi_uids", [])]
    summaries: dict[str, dict] = {}
    for start in range(0, len(uids), 80):
        summaries.update(ncbi_summary(uids[start : start + 80]))
        time.sleep(0.2)
    # Also summarize IHUMI accessions via esearch-free esummary by accession.
    ihumi_acc = sorted({row["rrna"] for row in records if row["team"] == "IHUMI" and row["rrna"]})
    acc_summary: dict[str, dict] = {}
    for start in range(0, len(ihumi_acc), 80):
        chunk = ihumi_acc[start : start + 80]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&retmode=json&id="
            + ",".join(chunk)
        )
        try:
            payload = json.loads(_get(url))
        except RuntimeError:
            continue
        for uid in payload.get("result", {}).get("uids", []):
            rec = payload["result"][uid]
            acc_summary[(rec.get("accessionversion") or "").split(".")[0]] = rec
        time.sleep(0.2)
    candidates: dict[int, list[dict]] = {}
    primaries: list[str] = []
    for index, record in enumerate(records):
        options = [summaries[uid] for uid in record.get("ncbi_uids", []) if uid in summaries]
        if not options and record["rrna"] in acc_summary:
            options = [acc_summary[record["rrna"]]]
        kept = []
        for summary in options:
            primary = primary_accession(summary)
            if not primary:
                continue
            kept.append(
                {
                    "primary": primary,
                    "ncbi_create": iso((summary.get("createdate") or "").replace("/", "-")),
                    "shown": (summary.get("accessionversion") or "").split(".")[0],
                }
            )
            primaries.append(primary)
        if not kept and record["rrna"] and not record["rrna"].startswith(("NR_", "NZ_")):
            kept.append({"primary": record["rrna"], "ncbi_create": "", "shown": record["rrna"]})
            primaries.append(record["rrna"])
        candidates[index] = kept
    ena = ena_first_public(sorted(set(primaries)))
    for index, record in enumerate(records):
        best = None
        for option in candidates.get(index, []):
            date = ena.get(option["primary"]) or option["ncbi_create"]
            source = (
                f"ENA first_public of {option['primary']}"
                if ena.get(option["primary"])
                else f"NCBI CreateDate of {option['primary']}"
            )
            if not date:
                continue
            if best is None or date < best[0]:
                best = (date, option["primary"], source)
        if best:
            record["date"], record["primary"], record["date_source"] = best
            record["date_certain"] = "yes"
        elif record["rrna"].startswith(("NR_", "NZ_")):
            record["date"] = ""
            record["primary"] = ""
            record["date_source"] = "RefSeq record only; primary INSDC accession not resolved, date withheld"
            record["date_certain"] = "no"
        else:
            record["date"] = ""
            record["primary"] = ""
            record["date_source"] = "no 16S INSDC record found" if not record["rrna"] else "date not retrieved"
            record["date_certain"] = "no"
        record["accession_used"] = record.get("primary") or record["rrna"]
    # Number within team by verified date, then accession.
    by_team: dict[str, list[dict]] = defaultdict(list)
    for record in records:
        by_team[record["team"]].append(record)
    order = ["IHUMI", "CLAVEL", "WANG", "SOMMER", "HONDA", "FISCHBACH", "SEOUL", "BGI", "LAWLEY", "POYET", "LIU", "BAE", "KRIBB"]
    for code in order:
        rows = by_team.get(code, [])
        dated = [row for row in rows if row["date"] and row["date_certain"] == "yes"]
        undated = [row for row in rows if row not in dated]
        dated.sort(key=lambda row: (row["date"], row["accession_used"], row["species"]))
        for index, row in enumerate(dated, start=1):
            row["team_number"] = f"{code}-{index:04d}"
        for row in undated:
            row["team_number"] = ""
    # Bibliography.
    for code, rows in papers.items():
        path = TEAMS / f"{code}_publications.tsv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["team", "pmid", "doi", "year", "title", "species_named"],
                delimiter="\t",
            )
            writer.writeheader()
            for row in sorted(rows, key=lambda item: (item["year"], item["title"])):
                writer.writerow(row)
    # IHUMI bibliography note: the library is the species list; publications are the protologue DOIs already on records.
    with (TEAMS / "IHUMI_publications.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["team", "pmid", "doi", "year", "title", "species_named"])
        writer.writerow([
            "IHUMI",
            "",
            "",
            "",
            "Species list is the curated IHUMI library (species.jsonl), not a fresh title scrape. Deposit dates are resolved per species below.",
            "",
        ])
    species_rows = []
    for code in order:
        for row in by_team.get(code, []):
            species_rows.append(row)
    with (TEAMS / "culturomics_species_by_team.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "team",
                "team_number",
                "species",
                "type_strain",
                "16S_accession",
                "date_16S_deposit",
                "date_source",
                "genome_accession",
                "validation_status",
                "reference_doi",
                "date_certain",
            ],
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in species_rows:
            writer.writerow(
                {
                    "team": row["team"],
                    "team_number": row.get("team_number") or "",
                    "species": row["species"],
                    "type_strain": row["type_strain"],
                    "16S_accession": row.get("accession_used") or "",
                    "date_16S_deposit": row.get("date") or "",
                    "date_source": row.get("date_source") or "",
                    "genome_accession": row.get("genome") or "",
                    "validation_status": row.get("validation_status") or "",
                    "reference_doi": row.get("reference_doi") or "",
                    "date_certain": row.get("date_certain") or "",
                }
            )
    write_chronology(by_team, order)
    print("species rows", len(species_rows), flush=True)


def write_chronology(by_team: dict[str, list[dict]], order: list[str]) -> None:
    ihumi = [row for row in by_team.get("IHUMI", []) if row.get("date") and row.get("date_certain") == "yes"]
    ihumi.sort(key=lambda row: (row["date"], row["accession_used"]))
    ocean = next((row for row in by_team.get("IHUMI", []) if row["species"].casefold() == "oceanobacillus massiliensis"), None)
    reference = ocean if ocean and ocean.get("date") else (ihumi[0] if ihumi else None)
    lines = []
    for code in order:
        rows = [row for row in by_team.get(code, []) if row.get("date") and row.get("date_certain") == "yes"]
        rows.sort(key=lambda row: (row["date"], row["accession_used"]))
        undated = [row for row in by_team.get(code, []) if row not in rows]
        label = "IHUMI (IHU Méditerranée Infection)" if code == "IHUMI" else TEAM_QUERIES.get(code, {}).get("label", code)
        if rows:
            first = rows[0]
            gap = ""
            certain = "yes"
            note = ""
            if reference and reference.get("date"):
                gap = f"{(datetime.fromisoformat(first['date']) - datetime.fromisoformat(reference['date'])).days / 365.25:.2f}"
            if code == "IHUMI" and ocean and ihumi and ocean["species"] != ihumi[0]["species"]:
                certain = "yes"
                note = (
                    f"Date order puts {ihumi[0]['species']} ({ihumi[0]['date']}, {ihumi[0]['accession_used']}) before "
                    f"Oceanobacillus massiliensis ({ocean.get('date')}, {ocean.get('accession_used')}). Numbering follows the dates."
                )
            lines.append(
                {
                    "team": code,
                    "team_label": label,
                    "n_species_dated": len(rows),
                    "n_species_undated": len(undated),
                    "first_species": first["species"],
                    "first_date": first["date"],
                    "first_accession": first["accession_used"],
                    "last_species": rows[-1]["species"],
                    "last_date": rows[-1]["date"],
                    "years_after_oceanobacillus": gap,
                    "date_certain": certain,
                    "note": note,
                }
            )
        else:
            lines.append(
                {
                    "team": code,
                    "team_label": label,
                    "n_species_dated": 0,
                    "n_species_undated": len(undated),
                    "first_species": "",
                    "first_date": "",
                    "first_accession": "",
                    "last_species": "",
                    "last_date": "",
                    "years_after_oceanobacillus": "",
                    "date_certain": "no",
                    "note": "No novel species with a verified 16S deposit date in the publications retrieved.",
                }
            )
    path = TEAMS / "team_chronology.tsv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(lines[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(lines)
    draw(lines, by_team, reference)
    for row in lines:
        print(row["team"], row["n_species_dated"], row["first_species"], row["first_date"], row["years_after_oceanobacillus"], flush=True)


def draw(lines: list[dict], by_team: dict[str, list[dict]], reference: dict | None) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    dated = [row for row in lines if row["first_date"]]
    dated.sort(key=lambda row: row["first_date"])
    fig, axes = plt.subplots(1, 2, figsize=(13.333, 7.5), constrained_layout=True)
    ax = axes[0]
    if reference and reference.get("date"):
        ref = datetime.fromisoformat(reference["date"])
        ax.axvline(ref, color="#9a3412", linewidth=1.2, linestyle="--", label="Oceanobacillus massiliensis")
    for index, row in enumerate(dated):
        when = datetime.fromisoformat(row["first_date"])
        color = "#9a3412" if row["team"] == "IHUMI" else "#1f4e79"
        ax.scatter(when, index, s=46, color=color, zorder=3)
        gap = row["years_after_oceanobacillus"]
        label = f"{gap} y" if gap else ""
        ax.text(when, index + 0.18, label, fontsize=8, color="#334155")
    ax.set_yticks(range(len(dated)))
    ax.set_yticklabels([row["team_label"] for row in dated], fontsize=8)
    ax.set_xlabel("First public 16S deposit")
    ax.set_title("First novel culture-derived species")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(axis="x", color="#e2e8f0")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    uncertain = [row["team_label"] for row in lines if not row["first_date"]]
    if uncertain:
        ax.text(0.0, -0.18, "No verified first date: " + "; ".join(uncertain), transform=ax.transAxes, fontsize=8, color="#64748b")

    ax2 = axes[1]
    for row in lines:
        series = [item for item in by_team.get(row["team"], []) if item.get("date") and item.get("date_certain") == "yes"]
        series.sort(key=lambda item: item["date"])
        if not series:
            continue
        xs = [datetime.fromisoformat(item["date"]) for item in series]
        ys = list(range(1, len(series) + 1))
        lw = 2.4 if row["team"] == "IHUMI" else 1.3
        ax2.step(xs, ys, where="post", label=row["team"], linewidth=lw)
    ax2.set_xlabel("16S deposit date")
    ax2.set_ylabel("Cumulative novel species")
    ax2.set_title("Species named, by deposit date")
    ax2.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax2.grid(color="#e2e8f0")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(fontsize=7, frameon=False, loc="upper left")
    fig.suptitle("Culturomics teams: first species and cumulative names", fontsize=14)
    ihumi_note = next((row["note"] for row in lines if row["team"] == "IHUMI" and row["note"]), "")
    if ihumi_note:
        fig.text(0.01, 0.01, ihumi_note, fontsize=7, color="#9a3412", wrap=True)
    png = TEAMS / "team_chronology.png"
    svg = TEAMS / "team_chronology.svg"
    fig.savefig(png, dpi=160)
    fig.savefig(svg)
    print("figure", png, svg, flush=True)


if __name__ == "__main__":
    build()
