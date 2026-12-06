"""Fill unresolved IHUMI rows from the public CSUR catalogue.

The catalogue is the WooCommerce product list at
https://csur.ihu-medinfection.com/ (3,481 strain pages). A date is written
only when the 16S string on the strain page is an INSDC accession whose ENA
record names the species or the CSUR strain. Rows whose paper points at
another team, and the Anaerolactibacter accession conflict, are documented
and left unchanged.
"""

from __future__ import annotations

import csv
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from complete_species_verification import draw, renumber, write_chronology  # noqa: E402
from ihumi_top_authors import binomial  # noqa: E402

TEAMS = ROOT / "data" / "teams"
SPECIES = TEAMS / "culturomics_species_by_team.tsv"
VERIFY = TEAMS / "species_verification.tsv"
CHANGELOG = TEAMS / "VERIFICATION_CHANGELOG.tsv"
LIB = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
CSUR_DIR = TEAMS / ".cache" / "csur"
CUTOFF = "2011-12-02"
ACC_RE = re.compile(r"^[A-Z]{1,2}\d{5,8}$")
UA = {"User-Agent": "grokbiome/0.1 (CSUR catalogue; https://github.com/Matthenewcat/grokbiome)"}
CSUR_FIELDS = [
    "csur_url", "csur_sku", "csur_strain", "csur_type_strain", "csur_16s",
    "csur_genome", "csur_source", "csur_country", "csur_reference", "csur_other_collections",
]


def norm(name: str) -> str:
    name = re.sub(r"\s*\(ex\b.*", "", name or "")
    name = name.replace("[", "").replace("]", "")
    name = re.sub(r"^Candidatus\s+", "", name, flags=re.I)
    return re.sub(r"\s+", " ", name).strip().casefold()


def attrs(prod: dict) -> dict[str, str]:
    found = {}
    for item in prod.get("attributes") or []:
        terms = [term.get("name") or "" for term in item.get("terms") or [] if term.get("name")]
        found[item.get("name") or ""] = "; ".join(terms)
    return found


def sku_key(value: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", (value or "").upper())


def load_products() -> list[dict]:
    products = []
    for path in CSUR_DIR.glob("page_*.json"):
        products.extend(json.loads(path.read_text(encoding="utf-8")))
    return products


def ena(accession: str) -> dict:
    cache_path = TEAMS / ".cache" / "ena_records.json"
    known = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    if accession in known and known[accession].get("description") is not None:
        return known[accession]
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/search?result=sequence&format=tsv&fields=accession,description,first_public&query="
        + urllib.parse.quote(f'accession="{accession}"')
    )
    record = {"date": "", "description": ""}
    try:
        request = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(request, timeout=20) as response:
            text = response.read().decode("utf-8", "replace")
        lines = [line for line in text.splitlines() if line and not line.startswith("accession")]
        if lines:
            parts = lines[0].split("\t")
            record["description"] = parts[1] if len(parts) > 1 else ""
            record["date"] = parts[2] if len(parts) > 2 and parts[2] not in {"", "null"} else ""
    except Exception:
        record = {"date": "", "description": ""}
    known[accession] = record
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(known), encoding="utf-8")
    return record


def supported(description: str, species: str, strain: str) -> bool:
    folded = (description or "").casefold()
    epithet = binomial(species).split()[-1].casefold()
    if epithet and epithet in folded:
        return True
    compact_desc = re.sub(r"[^a-z0-9]", "", folded)
    compact_strain = re.sub(r"[^a-z0-9]", "", (strain or "").casefold())
    if len(compact_strain) > 5 and compact_strain.endswith("t") and compact_strain[-2].isdigit():
        compact_strain = compact_strain[:-1]
    return len(compact_strain) >= 5 and compact_strain in compact_desc


def csur_numbers(text: str) -> list[str]:
    found = []
    for match in re.finditer(r"CSUR\s*([A-Z]{0,3}\s*\d+)", text or "", flags=re.I):
        token = "CSUR" + re.sub(r"\s+", "", match.group(1).upper())
        if token not in found:
            found.append(token)
    return found


def blank(value: str) -> bool:
    return (value or "").strip().casefold() in {"", "n.a", "n.a.", "na", "none", "on resquest", "on request"}


def main() -> None:
    products = load_products()
    by_name: dict[str, list[dict]] = {}
    by_sku: dict[str, dict] = {}
    for prod in products:
        by_name.setdefault(norm(attrs(prod).get("Espèce")), []).append(prod)
        by_sku[sku_key(prod.get("sku") or "")] = prod
    library = {}
    for line in LIB.read_text(encoding="utf-8").splitlines():
        if line.strip():
            item = json.loads(line)
            library[item["name"]] = item
    with SPECIES.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    for field in CSUR_FIELDS:
        if field not in fields:
            fields.append(field)
    corrections = []
    resolved = []
    evidence = []
    for row in rows:
        for field in CSUR_FIELDS:
            row.setdefault(field, "")
        if row.get("team") != "IHUMI" or row.get("verification_status") != "unresolved":
            continue
        record = library.get(row["species"], {})
        keys = [norm(row["species"])]
        if record.get("basonym"):
            keys.append(norm(record["basonym"]))
        for synonym in record.get("synonyms") or []:
            if len(str(synonym).split()) == 2 and "sp" not in str(synonym).casefold():
                keys.append(norm(str(synonym)))
        match = None
        how = ""
        for key in keys:
            if by_name.get(key):
                match = by_name[key][0]
                how = f"species name {key}"
                break
        if match is None:
            blob = (row.get("type_strain") or "") + " " + " ".join(str(item) for item in (record.get("type_strain") or []))
            for token in csur_numbers(blob):
                if token in by_sku:
                    match = by_sku[token]
                    how = f"catalogue number {token}"
                    break
        if match is None:
            row["verification_note"] = (
                (row.get("verification_note") or "")
                + "; not in the CSUR catalogue (3,481 products downloaded from https://csur.ihu-medinfection.com/wp-json/wc/store/v1/products)"
            ).strip("; ")
            evidence.append((row, None, how))
            continue
        info = attrs(match)
        url = match.get("permalink") or ""
        strain = info.get("Strain") or ""
        csur_16s = info.get("16S RNA Sequence") or ""
        csur_genome = info.get("Complete genome sequence") or ""
        reference = info.get("Reference") or ""
        source = info.get("Source") or ""
        row["csur_url"] = url
        row["csur_sku"] = match.get("sku") or ""
        row["csur_strain"] = strain
        row["csur_type_strain"] = info.get("Type Strain") or ""
        row["csur_16s"] = csur_16s
        row["csur_genome"] = csur_genome
        row["csur_source"] = source
        row["csur_country"] = info.get("Country") or ""
        row["csur_reference"] = reference
        row["csur_other_collections"] = info.get("OTHER(S) COLLECTION NUMBER(S)") or ""
        note = f"CSUR page {url} ({how}): strain {strain or 'not listed'}; 16S field {csur_16s or 'blank'}; genome field {csur_genome or 'blank'}; source {source or 'not listed'}; reference {reference or 'not listed'}"
        affiliation_conflict = "do not match" in (row.get("verification_note") or "")
        accession_conflict = "quotes" in (row.get("verification_note") or "") and "table has" in (row.get("verification_note") or "")
        dated_now = False
        if ACC_RE.match(csur_16s) and not (row.get("16S_accession") or "").strip():
            record_ena = ena(csur_16s)
            if record_ena.get("date") and supported(record_ena.get("description") or "", row["species"], strain):
                corrections.append((row["team"], row["species"], "16S accession", "", csur_16s, f"CSUR page {url}; ENA: {record_ena.get('description')}"))
                corrections.append((row["team"], row["species"], "16S date", "", record_ena["date"], f"ENA first_public of {csur_16s}"))
                row["16S_accession"] = csur_16s
                row["date_16S_deposit"] = record_ena["date"]
                row["date_source"] = f"ENA first_public of {csur_16s}; accession printed on {url}"
                row["date_certain"] = "yes"
                dated_now = True
                if row.get("culturomics_flag") == "ambiguous":
                    new_flag = "yes" if record_ena["date"] >= CUTOFF else "no"
                    corrections.append((row["team"], row["species"], "culturomics_flag", "ambiguous", new_flag, row["date_source"]))
                    row["culturomics_flag"] = new_flag
                    row["culturomics_justification"] = (
                        f"Dated {record_ena['date']} from CSUR accession {csur_16s}. "
                        f"Placed with the existing cutoff of Oceanobacillus massiliensis HQ586877 ({CUTOFF})."
                    )
            else:
                note += f"; ENA did not confirm {csur_16s} as this strain ({record_ena.get('description') or 'no record'})"
        elif (row.get("16S_accession") or "").split(".")[0] and ACC_RE.match(csur_16s):
            if (row.get("16S_accession") or "").split(".")[0] == csur_16s:
                note += "; CSUR 16S matches the table"
            else:
                note += f"; CSUR 16S {csur_16s} differs from table {(row.get('16S_accession') or '')}; table left unchanged"
        if not (row.get("type_strain") or "").strip() and (strain or match.get("sku")):
            filled = "; ".join(part for part in (strain, match.get("sku")) if part)
            corrections.append((row["team"], row["species"], "type strain", "", filled, f"CSUR page {url}"))
            row["type_strain"] = filled
        if reference.startswith("10.") and not row.get("doi_full_description") and not row.get("doi_announcement"):
            corrections.append((row["team"], row["species"], "reference doi", "", reference, f"CSUR reference field on {url}"))
            row["doi_full_description"] = reference
            row["year_full_description"] = ""
        row["verification_note"] = ((row.get("verification_note") or "") + "; " + note).strip("; ")
        if affiliation_conflict or accession_conflict:
            evidence.append((row, match, how + "; status left unresolved for Matthieu"))
            continue
        if dated_now:
            row["verification_status"] = "corrected"
            resolved.append(row["species"])
        elif ACC_RE.match(csur_16s) and (row.get("16S_accession") or "").split(".")[0] == csur_16s and row.get("date_certain") == "yes":
            row["verification_status"] = "verified"
            resolved.append(row["species"])
        evidence.append((row, match, how))
    id_changes = renumber(rows)
    corrections.extend(id_changes)
    order = ["IHUMI", "CLAVEL", "WANG", "SOMMER", "HONDA", "FISCHBACH", "SEOUL", "BGI", "LAWLEY", "POYET", "LIU", "BAE", "KRIBB"]
    rows.sort(key=lambda row: (order.index(row["team"]) if row["team"] in order else 99, row.get("id_all") == "", row.get("id_all") or "zzz", row["species"]))
    for path in (SPECIES, VERIFY):
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
    with CHANGELOG.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for item in corrections:
            if len(item) == 5:
                item = (*item, "renumber after a CSUR 16S date")
            writer.writerow(item)
    changed = write_chronology(rows)
    if changed:
        draw(rows)
    print("products", len(products), "names", len(by_name))
    print("resolved", len(resolved), resolved)
    print("corrections", len(corrections), "id", len(id_changes), "chronology", changed)
    print("matched pages", sum(1 for row in rows if row.get("team") == "IHUMI" and row.get("csur_url")))


if __name__ == "__main__":
    main()
