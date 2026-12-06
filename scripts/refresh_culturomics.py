#!/usr/bin/env python3
"""Rebuild the culturomics reference from the curator seed plus NCBI and verified LPSN pages.

The seed workbook is not redistributed: it contains internal METAGX identifiers.
This script keeps species names and writes only fields confirmed in a public source.
Missing values stay null.

NCBI is queried through E-utilities and the Datasets v2 genome report. Bulk LPSN
pages are not scraped. LPSN statements below were read from the individual public
species or genus pages cited on each record. A free LPSN API token can be supplied
as LPSN_API_TOKEN for a later bulk refresh; without it, curator LPSN categories
remain labeled unverified.

Usage:
  python scripts/refresh_culturomics.py --seed /path/to/culturomics_IHU_especes.xlsx
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from grokbiome.names import genus_of, name_keys  # noqa: E402
from grokbiome.qc import poor_quality_reasons  # noqa: E402

RETRIEVED = date.today().isoformat()
CACHE = Path(os.environ.get("GROKBIOME_HTTP_CACHE", "/tmp/grokbiome-cache"))
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/dataset_report"
UA = {"User-Agent": "grokbiome/0.1 (public metadata refresh; NCBI E-utilities)"}
ACC_RE = re.compile(r"^(?:[A-Z]{1,3}_?\d{5,8}|[A-Z]{4,6}\d{8,})$")
ASSEMBLY_RE = re.compile(r"^GC[AF]_\d+\.\d+$")

CURATOR_STATUS = {
    "validly published under the ICNP (LPSN)": "validly published",
    "validly published under the ICNP, illegitimate name (LPSN)": "validly published, illegitimate name",
    "validly published under the ICNP, belated name (LPSN)": "validly published, belated name",
    "not validly published (LPSN)": "effectively published, not validly published",
    "inaccurate spelling (LPSN)": "effectively published, not validly published",
    "non renseigné": "proposed name (LPSN record not found)",
}

# Individual LPSN pages read on 2026-12-06. Not a bulk download.
LPSN_VERIFIED = {
    "Allofournierella massiliensis": {
        "validation_status": "validly published",
        "validation_list": "Notification list for IJSEM volume 74, part 10",
        "validation_list_citation": "Oren A, Göker M. Int J Syst Evol Microbiol 2025; 75:6588",
        "validation_list_doi": "10.1099/ijsem.0.006588",
        "validation_list_date": "2025-01-31",
        "protologue_doi": "10.1099/ijsem.0.006547",
        "protologue_citation": (
            "Oren A, Molinari Novoa EA. Int J Syst Evol Microbiol 2024; 74:6547"
        ),
        "basonym": "Fournierella massiliensis",
        "basonym_status": "validly published, illegitimate name",
        "basonym_protologue_doi": "10.1099/ijsem.0.001826",
        "basonym_protologue_citation": (
            "Togo et al. Int J Syst Evol Microbiol 2017; 67:1393-1399"
        ),
        "basonym_validation_list_doi": "10.1099/ijsem.0.002156",
        "basonym_validation_list_date": "2017-08-01",
        "rrna_16s_hint": "LN846908",
        "lpsn_url": "https://lpsn.dsmz.de/species/allofournierella-massiliensis",
        "basonym_lpsn_url": "https://lpsn.dsmz.de/species/fournierella-massiliensis",
        "type_strain_lpsn": ["AT2", "CSUR P2014", "DSM 100451"],
    },
    "Millionella massiliensis": {
        "validation_status": "effectively published, not validly published",
        "validation_list": None,
        "validation_list_citation": None,
        "validation_list_doi": None,
        "validation_list_date": None,
        "protologue_doi": "10.1016/j.nmni.2016.11.016",
        "protologue_citation": (
            "Mailhe M, Ricaboni D, Benezech A, Cadoret F, Fournier PE, Raoult D. "
            "New Microbes New Infect 2017; 17:11-12"
        ),
        "protologue_pmcid": "PMC5328713",
        "rrna_16s_hint": "LT598583",
        "lpsn_url": "https://lpsn.dsmz.de/species/millionella-massiliensis",
        "genus_lpsn_url": "https://lpsn.dsmz.de/genus/millionella",
        "etymology": (
            "Mil.lio.nel'la. N.L. fem. dim. n. Millionella, in honor of French "
            "microbiologist Matthieu Million, who was the pioneer (2010) of the "
            "culturomics revolution."
        ),
        "type_strain_lpsn": ["CSUR P3215", "Marseille-P3215"],
        "notes": [
            "LPSN species page lists CSUR P3215 and Marseille-P3215. "
            "CECT 30718 was present in the curator seed and is stored only if NCBI type material repeats it."
        ],
    },
}

ADDITIONS = [
    {
        "name": "Neobacillus camarae",
        "taxid_hint": 3477506,
        "assembly_hint": "GCF_054950115.1",
        "strain_tokens": ["Marseille-QA0830", "QA0830", "CECT 31295"],
        "validation_status": "validly published",
        "validation_list": "Validation List no. 232",
        "validation_list_citation": "Oren A, Göker M. Int J Syst Evol Microbiol 2026; 76:7303",
        "validation_list_doi": "10.1099/ijsem.0.007303",
        "validation_list_date": "2026-11-30",
        "protologue_doi": "10.1007/s10482-026-02359-x",
        "protologue_citation": "Sarr et al. Antonie Van Leeuwenhoek 2026; 119:147",
        "protologue_pmid": "42288713",
        "lpsn_url": "https://lpsn.dsmz.de/species/neobacillus-camarae",
        "isolation_source": "breast milk of a Senegalese mother nursing a healthy infant",
        "isolation_source_provenance": "PMID:42288713",
        "protologue_gc_percent": 42.3,
        "protologue_genome_size_text": "5.83 Mbp",
        "notes": [
            "LPSN (accessed 2026-12-06) records valid publication on Validation List no. 232. "
            "The NCBI Taxonomy authority fetched the same day was still displayed in quotation marks."
        ],
        "why": "Sarr et al. 2026 breast-milk culturomics; absent from the 2026-10-20 seed list.",
    },
    {
        "name": "Pseudomonas senegalensis",
        "taxid_hint": 3477504,
        "ncbi_name_hint": "Pseudomonas sp. Marseille-QA0332",
        "assembly_hint": "GCF_054950175.1",
        "wgs_hint": "JBUCKV000000000",
        "strain_tokens": ["Marseille-QA0332", "QA0332", "CECT 31294"],
        "validation_status": "effectively published, not validly published",
        "validation_list": None,
        "protologue_doi": "10.1016/j.nmni.2026.101846",
        "protologue_citation": (
            "Sarr et al. New Microbes New Infect 2026; 73:101846. "
            "PMID:42763534. PMC:PMC13589064"
        ),
        "protologue_pmid": "42763534",
        "lpsn_url": "https://lpsn.dsmz.de/species/pseudomonas-senegalensis",
        "isolation_source": "breast milk of a nursing mother in Senegal",
        "isolation_source_provenance": "PMID:42763534 abstract; LPSN species page",
        "protologue_genome_size_bp": 4577173,
        "protologue_gc_percent": 63.65,
        "notes": [
            "NCBI has no species-level taxon named Pseudomonas senegalensis (accessed 2026-12-06). "
            "The public assembly is Pseudomonas sp. Marseille-QA0332, the type strain named in the protologue. "
            "The PubMed abstract does not state Niakhar or severe acute malnutrition; those details were not copied."
        ],
        "why": "Sarr et al. 2026 NMNI; absent from the seed list.",
    },
    {
        "name": "Pseudomonas millioni",
        "taxid_hint": 3477505,
        "ncbi_name_hint": "Pseudomonas sp. Marseille-QA0892",
        "assembly_hint": "GCF_054950135.1",
        "wgs_hint": "JBUCKW000000000",
        "strain_tokens": ["Marseille-QA0892", "QA0892", "CECT 31318"],
        "validation_status": "effectively published, not validly published",
        "validation_list": None,
        "protologue_doi": "10.1016/j.nmni.2026.101846",
        "protologue_citation": (
            "Sarr et al. New Microbes New Infect 2026; 73:101846. "
            "PMID:42763534. PMC:PMC13589064"
        ),
        "protologue_pmid": "42763534",
        "lpsn_url": "https://lpsn.dsmz.de/species/pseudomonas-millioni",
        "isolation_source": "breast milk of a nursing mother in Senegal",
        "isolation_source_provenance": "PMID:42763534 abstract; LPSN species page",
        "protologue_genome_size_bp": 4658126,
        "protologue_gc_percent": 60.22,
        "etymology": (
            "mil.lio'ni. N.L. gen. masc. n. millioni, named in honor of Pr. Matthieu Million "
            "in recognition of his contributions to microbiological research on human "
            "microbiota and malnutrition."
        ),
        "notes": [
            "Linked to NCBI assembly GCF_054950135.1 by the type-strain identifier Marseille-QA0892. "
            "Protologue length 4,658,126 bp is stored separately from the NCBI total_sequence_length."
        ],
        "why": "Sarr et al. 2026 NMNI; absent from the seed list.",
    },
    {
        "name": "Clostridium niakharense",
        "taxid_hint": None,
        "assembly_hint": None,
        "wgs_hint": "JBSVQM000000000",
        "strain_tokens": ["Marseille-QA1073", "QA1073", "CECT 31321"],
        "validation_status": "preprint (not yet effectively published)",
        "validation_list": None,
        "protologue_doi": "10.21203/rs.3.rs-11088235/v1",
        "protologue_citation": (
            "Sarr et al. Research Square, posted 2026-10-18. "
            "Europe PMC PPR1344338. No peer-reviewed version was found in PubMed or LPSN on 2026-12-06."
        ),
        "lpsn_url": None,
        "isolation_source": "breast milk of a healthy mother living in Senegal",
        "isolation_source_provenance": "Europe PMC PPR1344338 abstract; Research Square PDF",
        "protologue_genome_size_bp": 4450951,
        "protologue_gc_percent": 28.55,
        "notes": [
            "Status preprint (not yet effectively published): LPSN returns 404 and PubMed has no "
            "niakharense record. Genome accession JBSVQM000000000 is printed in the preprint and "
            "was present in NCBI Nucleotide and Assembly on 2026-12-06.",
            "Preprint reports ANIb 94.3% and dDDH 55.3% to Clostridium argentinense, "
            "a chromosomal vanF-type operon, and no bont genes.",
        ],
        "why": "Sarr et al. 2026 preprint; absent from the seed list.",
    },
]

TRAITS = [
    {
        "name": "Neobacillus camarae",
        "gram_stain": "positive",
        "oxygen_tolerance": "facultative anaerobe",
        "habitat_human": "breast milk",
        "spore_forming": "non-spore-forming",
        "motility": "non-motile",
        "pathogenicity": None,
        "scfa": None,
        "provenance": "PMID:42288713 abstract",
        "source_url": "https://pubmed.ncbi.nlm.nih.gov/42288713/",
    },
    {
        "name": "Pseudomonas senegalensis",
        "gram_stain": "negative",
        "oxygen_tolerance": "aerobe",
        "habitat_human": "breast milk",
        "spore_forming": "non-spore-forming",
        "motility": "motile",
        "pathogenicity": None,
        "scfa": None,
        "provenance": "PMID:42763534 abstract",
        "source_url": "https://pubmed.ncbi.nlm.nih.gov/42763534/",
    },
    {
        "name": "Pseudomonas millioni",
        "gram_stain": "negative",
        "oxygen_tolerance": "aerobe",
        "habitat_human": "breast milk",
        "spore_forming": "non-spore-forming",
        "motility": "motile",
        "pathogenicity": None,
        "scfa": None,
        "provenance": "PMID:42763534 abstract",
        "source_url": "https://pubmed.ncbi.nlm.nih.gov/42763534/",
    },
    {
        "name": "Clostridium niakharense",
        "gram_stain": "positive",
        "oxygen_tolerance": "anaerobe",
        "habitat_human": "breast milk",
        "spore_forming": "spore-forming",
        "motility": "motile",
        "pathogenicity": None,
        "scfa": None,
        "provenance": "Research Square preprint 10.21203/rs.3.rs-11088235/v1 abstract",
        "source_url": "https://doi.org/10.21203/rs.3.rs-11088235/v1",
    },
]

BASELINE_SPECIES = [
    "Escherichia coli",
    "Faecalibacterium prausnitzii",
    "Bacteroides fragilis",
    "Bacteroides uniformis",
    "Akkermansia muciniphila",
    "Bifidobacterium longum",
    "Prevotella copri",
    "Roseburia intestinalis",
    "Agathobacter rectalis",
    "Enterococcus faecalis",
    "Clostridium perfringens",
    "Ruminococcus bromii",
    "Bifidobacterium adolescentis",
    "Collinsella aerofaciens",
    "Alistipes putredinis",
    "Parabacteroides distasonis",
    "Streptococcus salivarius",
    "Phocaeicola vulgatus",
]

SEARCH_LOG = {
    "retrieved": RETRIEVED,
    "requested_but_unverified": [
        {
            "name": "Sporosarcina massiliensis",
            "result": "not added",
            "evidence": [
                "LPSN https://lpsn.dsmz.de/species/sporosarcina-massiliensis returned HTTP 404",
                "NCBI Nucleotide organism query returned 0 records",
                "Europe PMC exact-phrase search returned 0 hits",
                "PubMed hits for the unquoted words were Lysinibacillus massiliensis (PMID 22140163) and an unrelated calcite paper (PMID 20467254)",
            ],
        }
    ],
    "seen_but_not_included": [
        {
            "name": "Anaerostipes stercorihominis",
            "pmid": "42704660",
            "reason": "2026 faecal culturomics species, but the protologue type strain is JCM 38261 / DSM 121506, not a CSUR or Marseille-P/Q/QA strain.",
        },
        {
            "name": "Magnetovibrio massiliensis",
            "pmid": "41979048",
            "reason": "Marine magnetotactic isolate from the Pointe Rouge marina, not an IHU human culturomics Marseille-P/Q/QA or CSUR type strain.",
        },
        {
            "name": "Akkermansia massiliensis",
            "pmid": "39421258",
            "reason": "2024 review of an emerging Akkermansia species, not a new IHU culturomics protologue identified in this search.",
        },
    ],
    "searches": [
        "PubMed 2024-2026: Million M plus new species/culturomics; Sarr plus Senegal/milk; NMNI sp. nov. titles; IJSEM and Archives of Microbiology massiliensis/culturomics; Antonie van Leeuwenhoek Marseille/culturomics.",
        "NMNI 2024-2026 titles that matched Marseille/culturomics wording were Expressions of Concern on earlier announcements, not new species.",
        "Europe PMC exact phrases Marseille-QA0830, Marseille-QA0332, Marseille-QA1073, and Clostridium niakharense.",
        "NCBI Assembly query for Marseille-QA as an organism field returned 0 hits; the three Marseille-QA assemblies were recovered from author-supplied and preprint accessions.",
        "No peer-reviewed Clostridium niakharense record in PubMed or LPSN on this date.",
        "SSRN preprint DOI 10.2139/ssrn.6136416 was not returned by PubMed or Europe PMC and is not stored as a verified identifier.",
    ],
}


def _cache_path(key: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    return CACHE / key


def http_bytes(
    url: str,
    data: bytes | None = None,
    timeout: int = 90,
    headers: dict[str, str] | None = None,
) -> bytes:
    hdrs = {**UA, **(headers or {})}
    digest = hashlib.sha256(
        b"v2\n" + url.encode() + b"\n" + (data or b"") + b"\n" + repr(sorted(hdrs.items())).encode()
    ).hexdigest()
    path = _cache_path(digest)
    if path.exists() and path.stat().st_size > 0:
        return path.read_bytes()
    last_error: Exception | None = None
    for attempt in range(5):
        try:
            request = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(request, timeout=timeout) as response:
                blob = response.read()
            if blob.strip() in {b"", b"{}"}:
                raise RuntimeError(f"empty response from {url}")
            path.write_bytes(blob)
            return blob
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise
            last_error = exc
            time.sleep(1.5 * (attempt + 1))
        except Exception as exc:  # noqa: BLE001
            last_error = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"request failed: {url}") from last_error


def eutils(tool: str, params: dict[str, str]) -> bytes:
    query = urllib.parse.urlencode({**params, "tool": "grokbiome"})
    return http_bytes(f"{EUTILS}/{tool}.fcgi?{query}")


def esearch(db: str, term: str, retmax: int = 20) -> dict:
    blob = eutils("esearch", {"db": db, "retmode": "json", "retmax": str(retmax), "term": term})
    return json.loads(blob)["esearchresult"]


def esummary(db: str, ids: list[str]) -> dict[str, dict]:
    if not ids:
        return {}
    blob = eutils("esummary", {"db": db, "retmode": "json", "id": ",".join(ids)})
    result = json.loads(blob)["result"]
    return {uid: result[uid] for uid in result.get("uids", []) if uid in result}


def as_int(value: object) -> int | None:
    if value is None or value == "":
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def as_float(value: object) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def clean_strain(value: str) -> str:
    text = value.replace("personal::", "")
    text = re.sub(r"^strain\s+", "", text, flags=re.I)
    for prefix in ("CSUR", "DSM", "CECT", "ATCC", "JCM", "NCTC", "LMG", "CIP", "CCUG"):
        text = text.replace(f"{prefix}:", f"{prefix} ")
        text = text.replace(f"{prefix}-", f"{prefix} ")
    text = re.sub(r"\s+", " ", text).strip(" ;")
    return text


def dedupe_strains(values: list[str]) -> list[str]:
    cleaned = [clean_strain(value) for value in values if value]
    spaced = {item.casefold().replace(" ", "") for item in cleaned if " " in item}
    kept: list[str] = []
    seen: set[str] = set()
    for item in cleaned:
        key = item.casefold()
        compact = key.replace(" ", "")
        if key in seen:
            continue
        if " " not in item and compact in spaced:
            continue
        seen.add(key)
        kept.append(item)
    return kept


def load_seed(path: Path, limit: int | None) -> list[dict]:
    import openpyxl

    workbook = openpyxl.load_workbook(path, data_only=True, read_only=True)
    sheet = workbook["Especes_IHU"]
    rows = sheet.iter_rows(values_only=True)
    header = [str(cell) if cell is not None else "" for cell in next(rows)]
    index = {name: position for position, name in enumerate(header)}
    records = []
    for row in rows:
        if row[index["categorie_METAGX"]] != "Culturomics":
            continue
        ident = row[index["identifiant"]]
        hint_16s = None
        if ident:
            token = str(ident).split(".")[0]
            if ACC_RE.match(token) and not token.startswith("GC"):
                hint_16s = token
        assembly = row[index["accession"]]
        assembly_hint = str(assembly) if assembly and ASSEMBLY_RE.match(str(assembly)) else None
        records.append(
            {
                "seed_name": str(row[index["nom_final"]]).strip(),
                "seed_synonym": str(row[index["espece_base"]]).strip(),
                "curator_category": row[index["categorie"]],
                "curator_lpsn_status_raw": row[index["statut_nomenclatural"]],
                "taxid_hint": as_int(row[index["taxid"]]),
                "assembly_hint": assembly_hint,
                "rrna_16s_hint": hint_16s,
                "included_because": "curator_seed_culturomics_2026-10-20",
            }
        )
        if limit is not None and len(records) >= limit:
            break
    return records


def parse_taxonomy(xml_bytes: bytes) -> dict[int, dict]:
    root = ET.fromstring(xml_bytes)
    parsed: dict[int, dict] = {}
    for taxon in root.findall("Taxon"):
        taxid_text = taxon.findtext("TaxId")
        if not taxid_text:
            continue
        taxid = int(taxid_text)
        authorities = []
        strains = []
        synonyms = []
        for name in taxon.findall("./OtherNames/Name"):
            kind = (name.findtext("ClassCDE") or "").strip()
            display = (name.findtext("DispName") or "").replace("&quot;", '"').strip()
            if not display:
                continue
            if kind == "authority":
                authorities.append(display)
            elif kind == "type material":
                strains.append(display)
            elif kind in {"synonym", "equivalent name", "includes", "misspelling", "genbank synonym"}:
                synonyms.append(display.strip('"'))
        for include in taxon.findall("./OtherNames/Includes"):
            if include.text:
                synonyms.append(include.text.strip())
        lineage = {}
        for node in taxon.findall("./LineageEx/Taxon"):
            rank = (node.findtext("Rank") or "").strip()
            scientific = node.findtext("ScientificName")
            if rank in {"domain", "phylum", "class", "order", "family", "genus"} and scientific:
                lineage[rank] = scientific
        parsed[taxid] = {
            "taxid": taxid,
            "scientific_name": taxon.findtext("ScientificName"),
            "rank": taxon.findtext("Rank"),
            "authorities": authorities,
            "type_material": dedupe_strains(strains),
            "synonyms": synonyms,
            "lineage": lineage,
        }
    return parsed


def fetch_taxonomy(taxids: list[int]) -> dict[int, dict]:
    found: dict[int, dict] = {}
    unique = [str(taxid) for taxid in sorted(set(taxids)) if taxid]
    for start in range(0, len(unique), 80):
        chunk = unique[start : start + 80]
        blob = eutils("efetch", {"db": "taxonomy", "id": ",".join(chunk), "retmode": "xml"})
        found.update(parse_taxonomy(blob))
        print(f"  taxonomy {min(start + 80, len(unique))}/{len(unique)}", flush=True)
    return found


def keys_match(left: str | None, right: str | None) -> bool:
    if not left or not right:
        return False
    return bool(name_keys(left) & name_keys(right))


def taxonomy_matches(record: dict, tax: dict) -> bool:
    candidates = [record.get("seed_name"), record.get("seed_synonym"), record.get("name"), record.get("ncbi_name_hint")]
    candidates = [item for item in candidates if item]
    if any(keys_match(tax.get("scientific_name"), item) for item in candidates):
        return True
    for synonym in tax.get("synonyms") or []:
        if any(keys_match(synonym, item) for item in candidates):
            return True
    return False


def search_taxid_by_name(name: str) -> int | None:
    if not name:
        return None
    result = esearch("taxonomy", f'"{name}"[Scientific Name]')
    ids = result.get("idlist") or []
    if result.get("count") == "1" and ids:
        return int(ids[0])
    result = esearch("taxonomy", name)
    if result.get("count") == "1" and result.get("idlist"):
        return int(result["idlist"][0])
    return None


def listify(value: object) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value if str(item).strip()]
    if isinstance(value, dict):
        inner = value.get("string") or value.get("value") or []
        return listify(inner)
    text = str(value).strip()
    return [text] if text and text not in {"[]", "null"} else []


def chunked(items: list, size: int):
    for start in range(0, len(items), size):
        yield items[start : start + size]


def assembly_summaries(accessions: list[str]) -> dict[str, dict]:
    found: dict[str, dict] = {}
    unique = [item for item in dict.fromkeys(accessions) if item and ASSEMBLY_RE.match(item)]
    for group in chunked(unique, 20):
        term = " OR ".join(f"{accession}[Assembly Accession]" for accession in group)
        result = esearch("assembly", term, retmax=len(group) + 5)
        summaries = esummary("assembly", result.get("idlist") or [])
        for summary in summaries.values():
            accession = summary.get("assemblyaccession")
            if accession:
                found[accession] = summary
        print(f"  assembly summaries {len(found)}/{len(unique)}", flush=True)
    return found


def datasets_reports(accessions: list[str]) -> dict[str, dict]:
    found: dict[str, dict] = {}
    unique = [item for item in dict.fromkeys(accessions) if item]
    for group in chunked(unique, 40):
        body = json.dumps({"accessions": group, "page_size": 1000}).encode()
        try:
            blob = http_bytes(
                DATASETS,
                data=body,
                timeout=120,
                headers={"Content-Type": "application/json", "Accept": "application/json"},
            )
        except Exception as exc:  # noqa: BLE001
            print(f"  datasets batch failed ({exc}); splitting", flush=True)
            if len(group) == 1:
                continue
            found.update(datasets_reports(group[: len(group) // 2]))
            found.update(datasets_reports(group[len(group) // 2 :]))
            continue
        payload = json.loads(blob)
        for report in payload.get("reports") or []:
            accession = report.get("accession")
            if accession:
                found[accession] = report
        print(f"  datasets {len(found)}/{len(unique)}", flush=True)
    return found


def strain_hit(text: str, tokens: list[str]) -> bool:
    folded = text.casefold().replace(" ", "")
    return any(token.casefold().replace(" ", "") in folded for token in tokens if token)


def assembly_acceptable(record: dict, summary: dict) -> bool:
    species = summary.get("speciesname") or ""
    organism = summary.get("organism") or ""
    taxid = as_int(summary.get("taxid") or summary.get("speciestaxid"))
    if record.get("ncbi_taxid") and taxid == record["ncbi_taxid"]:
        return True
    if keys_match(species, record.get("name")) or keys_match(organism, record.get("name")):
        return True
    if keys_match(species, record.get("seed_name")) or keys_match(species, record.get("seed_synonym")):
        return True
    if keys_match(species, record.get("ncbi_name_hint")):
        return True
    blob = " ".join(
        [
            species,
            organism,
            str(summary.get("assemblyname") or ""),
            json.dumps(summary.get("biosource") or {}),
        ]
    )
    return strain_hit(blob, record.get("strain_tokens") or [])


def search_assembly_by_taxid(taxid: int) -> list[str]:
    result = esearch("assembly", f"txid{taxid}[Organism]", retmax=20)
    summaries = esummary("assembly", result.get("idlist") or [])
    return [item.get("assemblyaccession") for item in summaries.values() if item.get("assemblyaccession")]


def choose_assembly(record: dict, summaries: dict[str, dict]) -> str | None:
    hint = record.get("assembly_hint")
    if hint and hint in summaries and assembly_acceptable(record, summaries[hint]):
        return hint
    candidates = []
    for accession, summary in summaries.items():
        if assembly_acceptable(record, summary):
            candidates.append(summary)
    if len(candidates) == 1:
        return candidates[0].get("assemblyaccession")
    typed = [
        item
        for item in candidates
        if "from-type" in listify(item.get("propertylist")) or str(item.get("fromtype") or "") not in {"", "0", "None"}
    ]
    if len(typed) == 1:
        return typed[0].get("assemblyaccession")
    return None


def nuccore_summaries(accessions: list[str]) -> dict[str, dict]:
    found: dict[str, dict] = {}
    unique = []
    for accession in accessions:
        if not accession:
            continue
        token = accession.split(".", 1)[0]
        if ACC_RE.match(token):
            unique.append(token)
    unique = list(dict.fromkeys(unique))
    for group in chunked(unique, 80):
        result = esearch("nuccore", " OR ".join(f"{token}[Accession]" for token in group), retmax=len(group) + 5)
        summaries = esummary("nuccore", result.get("idlist") or [])
        for summary in summaries.values():
            accession = summary.get("accessionversion") or summary.get("caption")
            if accession:
                found[accession.split(".", 1)[0]] = summary
    return found


def rrna_ok(record: dict, summary: dict) -> bool:
    title = str(summary.get("title") or "")
    length = as_int(summary.get("slen")) or 0
    if length < 400 or length > 3000:
        return False
    if not re.search(r"16S|ribosomal RNA|rrn", title, re.I):
        return False
    taxid = as_int(summary.get("taxid"))
    if record.get("ncbi_taxid") and taxid == record["ncbi_taxid"]:
        return True
    if any(keys_match(title, name) for name in (record.get("name"), record.get("seed_name"), record.get("seed_synonym"), record.get("ncbi_name_hint")) if name):
        return True
    return strain_hit(title, record.get("strain_tokens") or [])


def search_16s(record: dict) -> str | None:
    taxid = record.get("ncbi_taxid")
    if not taxid:
        return None
    result = esearch("nuccore", f"{taxid}[Taxonomy ID] AND 16S ribosomal RNA[Title]", retmax=5)
    summaries = esummary("nuccore", result.get("idlist") or [])
    good = [item for item in summaries.values() if rrna_ok(record, item)]
    if len(good) == 1:
        accession = good[0].get("accessionversion") or good[0].get("caption")
        return accession.split(".", 1)[0] if accession else None
    return None


def ftp_to_https(url: str) -> str:
    return url.replace("ftp://", "https://")


def rna_urls(summary: dict) -> list[str]:
    urls = []
    for key in ("ftppath_refseq", "ftppath_genbank"):
        path = summary.get(key)
        if not path:
            continue
        directory = str(path).rstrip("/")
        name = directory.rsplit("/", 1)[-1]
        urls.append(ftp_to_https(directory) + f"/{name}_rna_from_genomic.fna.gz")
    return urls


def parse_rna(blob: bytes) -> list[tuple[str, int]]:
    try:
        text = gzip.decompress(blob).decode("utf-8", "replace")
    except gzip.BadGzipFile:
        text = blob.decode("utf-8", "replace")
    records = []
    header = None
    seq: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, len("".join(seq))))
            header = line[1:]
            seq = []
        else:
            seq.append(line.strip())
    if header is not None:
        records.append((header, len("".join(seq))))
    return [(header, length) for header, length in records if re.search(r"16S ribosomal RNA", header, re.I)]


def fetch_rna(summary: dict) -> dict | None:
    for url in rna_urls(summary):
        try:
            records = parse_rna(http_bytes(url, timeout=40))
        except Exception:
            continue
        if not records:
            return {"rrna_16s_in_assembly": False, "rna_url": url, "rrna_16s_length_in_assembly": None}
        header, length = max(records, key=lambda item: item[1])
        return {
            "rrna_16s_in_assembly": True,
            "rna_url": url,
            "rrna_16s_length_in_assembly": length,
            "rna_header": header,
            "rrna_16s_copies_in_assembly": len(records),
        }
    return None


def header_binomial(header: str) -> str | None:
    """Organism name from a FASTA header, ignoring GenBank qualifier brackets."""
    for item in re.findall(r"\[([^\]]+)\]", header):
        if "=" in item or item.lower().startswith("gbkey"):
            continue
        if " " in item:
            return item
    return None


def baseline_16s(blocked: set[str]) -> list[dict]:
    chosen = []
    for species in BASELINE_SPECIES:
        if species.casefold() in blocked:
            continue
        result = esearch(
            "nuccore",
            f'"{species}"[Organism] AND "16S ribosomal RNA"[Title] AND refseq[filter]',
            retmax=5,
        )
        summaries = esummary("nuccore", result.get("idlist") or [])
        pick = None
        for summary in summaries.values():
            title = str(summary.get("title") or "")
            length = as_int(summary.get("slen")) or 0
            if species.casefold() in title.casefold() and 1000 <= length <= 2500:
                pick = summary
                break
        if not pick:
            print(f"  baseline miss {species}", flush=True)
            continue
        accession = (pick.get("accessionversion") or pick.get("caption") or "").split(".", 1)[0]
        chosen.append(
            {
                "name": species,
                "accession": accession,
                "length": as_int(pick.get("slen")),
                "title": pick.get("title"),
                "taxid": as_int(pick.get("taxid")),
            }
        )
        print(f"  baseline {species} {accession}", flush=True)
    return chosen


def fetch_fasta(accessions: list[str]) -> dict[str, str]:
    sequences: dict[str, str] = {}
    unique = [item.split(".", 1)[0] for item in accessions if item]
    unique = list(dict.fromkeys(unique))
    for group in chunked(unique, 40):
        blob = eutils(
            "efetch",
            {"db": "nuccore", "id": ",".join(group), "rettype": "fasta", "retmode": "text"},
        )
        header = None
        chunks: list[str] = []
        for line in blob.decode("utf-8", "replace").splitlines():
            if line.startswith(">"):
                if header and chunks:
                    sequences[header] = "".join(chunks)
                header = line[1:].split(".", 1)[0].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if header and chunks:
            sequences[header] = "".join(chunks)
    return sequences


def apply_lpsn(record: dict) -> None:
    verified = LPSN_VERIFIED.get(record["name"]) or LPSN_VERIFIED.get(record.get("seed_name") or "")
    if not verified:
        return
    record["validation_status"] = verified["validation_status"]
    record["validation_status_verified"] = True
    record["validation_status_provenance"] = verified["lpsn_url"]
    for key in (
        "validation_list",
        "validation_list_citation",
        "validation_list_doi",
        "validation_list_date",
        "protologue_doi",
        "protologue_citation",
        "lpsn_url",
    ):
        if key in verified:
            record[key] = verified[key]
    if verified.get("basonym"):
        record["basonym"] = verified["basonym"]
        record["basonym_status"] = verified["basonym_status"]
        record["basonym_status_provenance"] = verified["basonym_lpsn_url"]
        record["basonym_protologue_doi"] = verified["basonym_protologue_doi"]
    if verified.get("rrna_16s_hint") and not record.get("rrna_16s_hint"):
        record["rrna_16s_hint"] = verified["rrna_16s_hint"]
    record.setdefault("notes", []).extend(verified.get("notes") or [])
    if verified.get("etymology"):
        record["etymology"] = verified["etymology"]
        record["etymology_provenance"] = verified.get("genus_lpsn_url") or verified["lpsn_url"]
    record.setdefault("source_urls", [])
    for url in (verified.get("lpsn_url"), verified.get("basonym_lpsn_url"), verified.get("genus_lpsn_url")):
        if url and url not in record["source_urls"]:
            record["source_urls"].append(url)


def blank_record(seed: dict) -> dict:
    synonym = seed.get("seed_synonym")
    name = seed.get("name") or seed["seed_name"]
    synonyms = []
    basonym = None
    if synonym and synonym != name and not keys_match(synonym, name):
        synonyms.append(synonym)
        basonym = synonym
    raw_status = seed.get("curator_lpsn_status_raw")
    return {
        "name": name,
        "seed_name": seed.get("seed_name"),
        "synonyms": synonyms,
        "basonym": basonym,
        "ncbi_taxid": None,
        "ncbi_scientific_name": None,
        "ncbi_authority": None,
        "ncbi_authority_in_quotes": None,
        "ncbi_rank": None,
        "lineage": None,
        "type_strain": None,
        "type_strain_provenance": None,
        "isolation_source": seed.get("isolation_source"),
        "isolation_source_provenance": seed.get("isolation_source_provenance"),
        "rrna_16s_accession": None,
        "rrna_16s_length": None,
        "rrna_16s_provenance": None,
        "genome_assembly_accession": None,
        "genome_genbank_accession": None,
        "genome_wgs_accession": None,
        "genome_size_bp": None,
        "gc_percent": None,
        "genome_provenance": None,
        "validation_status": seed.get("validation_status"),
        "validation_status_verified": bool(seed.get("validation_status_verified")),
        "validation_status_provenance": seed.get("validation_status_provenance"),
        "validation_list": seed.get("validation_list"),
        "validation_list_citation": seed.get("validation_list_citation"),
        "validation_list_doi": seed.get("validation_list_doi"),
        "validation_list_date": seed.get("validation_list_date"),
        "curator_category": seed.get("curator_category"),
        "curator_lpsn_status_raw": raw_status,
        "curator_validation_status": CURATOR_STATUS.get(raw_status) if raw_status else None,
        "curator_status_provenance": (
            "curator_seed_list_2026-10-20" if raw_status else None
        ),
        "curator_status_note": (
            "Recorded by the curator from an LPSN lookup on 2026-10-20. "
            "Not re-fetched in bulk. DOIs were not in the seed."
            if raw_status
            else None
        ),
        "protologue_doi": seed.get("protologue_doi"),
        "protologue_citation": seed.get("protologue_citation"),
        "protologue_pmid": seed.get("protologue_pmid"),
        "protologue_genome_size_bp": seed.get("protologue_genome_size_bp"),
        "protologue_genome_size_text": seed.get("protologue_genome_size_text"),
        "protologue_gc_percent": seed.get("protologue_gc_percent"),
        "etymology": seed.get("etymology"),
        "included_because": seed.get("included_because"),
        "source_urls": list(seed.get("source_urls") or []),
        "notes": list(seed.get("notes") or []),
        "lpsn_url": seed.get("lpsn_url"),
        "strain_tokens": list(seed.get("strain_tokens") or []),
        "ncbi_name_hint": seed.get("ncbi_name_hint"),
        "taxid_hint": seed.get("taxid_hint"),
        "assembly_hint": seed.get("assembly_hint"),
        "rrna_16s_hint": seed.get("rrna_16s_hint"),
        "wgs_hint": seed.get("wgs_hint"),
    }


def public_record(record: dict, qc_row: dict | None) -> dict:
    """Drop builder-only hints before writing the dataset."""
    keep = [
        "name",
        "seed_name",
        "synonyms",
        "basonym",
        "basonym_status",
        "basonym_status_provenance",
        "basonym_protologue_doi",
        "ncbi_taxid",
        "ncbi_scientific_name",
        "ncbi_authority",
        "ncbi_authority_in_quotes",
        "ncbi_rank",
        "lineage",
        "type_strain",
        "type_strain_provenance",
        "isolation_source",
        "isolation_source_provenance",
        "rrna_16s_accession",
        "rrna_16s_length",
        "rrna_16s_provenance",
        "rrna_16s_in_assembly",
        "genome_assembly_accession",
        "genome_genbank_accession",
        "genome_wgs_accession",
        "genome_size_bp",
        "gc_percent",
        "genome_provenance",
        "genome_ftp_path",
        "validation_status",
        "validation_status_verified",
        "validation_status_provenance",
        "validation_list",
        "validation_list_citation",
        "validation_list_doi",
        "validation_list_date",
        "curator_category",
        "curator_lpsn_status_raw",
        "curator_validation_status",
        "curator_status_provenance",
        "curator_status_note",
        "protologue_doi",
        "protologue_citation",
        "protologue_pmid",
        "protologue_genome_size_bp",
        "protologue_genome_size_text",
        "protologue_gc_percent",
        "etymology",
        "etymology_provenance",
        "included_because",
        "source_urls",
        "notes",
        "lpsn_url",
        "retrieved",
    ]
    payload = {key: record.get(key) for key in keep}
    payload["retrieved"] = RETRIEVED
    if qc_row:
        payload["genome_qc_poor"] = qc_row["poor_quality"]
        payload["genome_qc_reasons"] = qc_row["reasons"]
    else:
        payload["genome_qc_poor"] = None
        payload["genome_qc_reasons"] = []
    payload["genus"] = genus_of(record["name"])
    return payload


def qc_from_sources(record: dict, summary: dict | None, report: dict | None, rna: dict | None) -> dict:
    stats = (report or {}).get("assembly_stats") or {}
    info = (report or {}).get("assembly_info") or {}
    checkm = (report or {}).get("checkm_info") or {}
    ani = (report or {}).get("average_nucleotide_identity") or {}
    excl = listify((summary or {}).get("exclfromrefseq"))
    anomalies = listify((summary or {}).get("anomalouslist"))
    comment = str(ani.get("comment") or "")
    match_status = str(ani.get("match_status") or "")
    check_status = str(ani.get("taxonomy_check_status") or "")
    expected = any(token in comment.casefold() for token in ("expected", "type_strain", "no match is expected"))
    mismatch = False
    note = None
    if check_status == "Inconclusive":
        note = "NCBI taxonomy check status Inconclusive; recorded, not treated as a species mismatch."
    elif check_status and check_status not in {"OK", ""}:
        mismatch = True
        note = f"NCBI taxonomy check status {check_status}"
    elif match_status and "mismatch" in match_status and not expected:
        mismatch = True
        note = comment or match_status
    elif expected and "mismatch" in match_status:
        note = "NCBI ANI nearest-neighbor mismatch is marked expected for this type-strain assembly and is not flagged."
    header_name = header_binomial((rna or {}).get("rna_header") or "")
    if header_name and not (
        keys_match(header_name, record["name"])
        or keys_match(header_name, record.get("ncbi_scientific_name"))
        or strain_hit(header_name, record.get("strain_tokens") or [])
    ):
        mismatch = True
        note = f"16S RNA header organism {header_name} does not match {record['name']}"
    found_gene = bool(record.get("rrna_16s_accession"))
    in_assembly = None if rna is None else bool(rna.get("rrna_16s_in_assembly"))
    if rna is not None and rna.get("rrna_16s_in_assembly"):
        found = True
    elif found_gene:
        found = True
    elif rna is not None and in_assembly is False and not found_gene:
        found = False
    elif rna is None and not found_gene and record.get("ncbi_taxid"):
        found = False
    else:
        found = None
    wgs = None
    wgs_info = (report or {}).get("wgs_info") or {}
    master = str(wgs_info.get("master_wgs_url") or "")
    match = re.search(r"/([A-Z]{4,6}\d{8,})(?:\.\d+)?", master)
    if match:
        wgs = match.group(1)
    elif record.get("wgs_hint"):
        wgs = record["wgs_hint"]
    row = {
        "species": record["name"],
        "ncbi_taxid": record.get("ncbi_taxid") or "",
        "assembly_accession": (report or {}).get("accession") or (summary or {}).get("assemblyaccession") or "",
        "genbank_accession": (report or {}).get("paired_accession") or "",
        "wgs_accession": wgs or "",
        "assembly_level": info.get("assembly_level") or (summary or {}).get("assemblystatus") or "",
        "n_contigs": as_int(stats.get("number_of_contigs")),
        "n_scaffolds": as_int(stats.get("number_of_scaffolds")),
        "contig_n50": as_int(stats.get("contig_n50") or (summary or {}).get("contign50")),
        "total_length_bp": as_int(stats.get("total_sequence_length")),
        "gc_percent": as_float(stats.get("gc_percent")),
        "checkm_completeness": as_float(checkm.get("completeness")),
        "checkm_contamination": as_float(checkm.get("contamination")),
        "checkm_version": checkm.get("checkm_version") or "",
        "checkm_marker_set": checkm.get("checkm_marker_set") or "",
        "checkm2_completeness": "",
        "checkm2_contamination": "",
        "refseq_category": info.get("refseq_category") or (summary or {}).get("refseq_category") or "",
        "excluded_from_refseq": bool(excl),
        "refseq_exclusion_reasons": "; ".join(excl),
        "anomalies": "; ".join(anomalies),
        "ncbi_ani_taxonomy_check_status": check_status,
        "ncbi_ani_match_status": match_status,
        "ncbi_ani_comment": comment,
        "rrna_16s_accession": record.get("rrna_16s_accession") or "",
        "rrna_16s_length": record.get("rrna_16s_length") or (rna or {}).get("rrna_16s_length_in_assembly") or "",
        "rrna_16s_in_assembly": "" if in_assembly is None else in_assembly,
        "rrna_16s_found": "" if found is None else found,
        "taxonomy_mismatch": mismatch,
        "taxonomy_note": note or "",
        "genome_ftp_path": (summary or {}).get("ftppath_refseq") or (summary or {}).get("ftppath_genbank") or "",
        "provenance": f"ncbi_datasets_v2 and assembly esummary, retrieved {RETRIEVED}",
        "retrieved": RETRIEVED,
    }
    reasons = poor_quality_reasons(row)
    row["poor_quality"] = bool(reasons)
    row["reasons"] = ";".join(reasons)
    return row


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore", delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fields})


def build(seed_path: Path, out_dir: Path, limit: int | None, skip_rna: bool, skip_baseline: bool) -> None:
    print("loading seed", flush=True)
    seeds = load_seed(seed_path, limit)
    for addition in ADDITIONS:
        addition = {
            **addition,
            "seed_name": addition["name"],
            "seed_synonym": addition["name"],
            "included_because": "literature_addition_2026",
            "validation_status_verified": True,
            "validation_status_provenance": addition.get("lpsn_url") or addition.get("protologue_doi"),
        }
        if limit is None or True:
            seeds.append(addition)
    records = [blank_record(seed) for seed in seeds]
    # Attach builder hints that blank_record already copied.
    for record, seed in zip(records, seeds, strict=True):
        record["strain_tokens"] = list(seed.get("strain_tokens") or [])
        record["ncbi_name_hint"] = seed.get("ncbi_name_hint")
        record["wgs_hint"] = seed.get("wgs_hint")
        if seed.get("validation_status"):
            record["validation_status"] = seed["validation_status"]
            record["validation_status_verified"] = True
            record["validation_status_provenance"] = seed.get("lpsn_url") or (
                "https://doi.org/" + seed["protologue_doi"] if seed.get("protologue_doi") else None
            )
        apply_lpsn(record)

    print(f"resolving taxonomy for {len(records)} names", flush=True)
    tax = fetch_taxonomy([record["taxid_hint"] for record in records if record.get("taxid_hint")])
    for record in records:
        hint = record.get("taxid_hint")
        if hint and hint in tax and taxonomy_matches(record, tax[hint]):
            record["_tax"] = tax[hint]
        elif hint and hint in tax and record.get("ncbi_name_hint") and keys_match(
            tax[hint]["scientific_name"], record["ncbi_name_hint"]
        ):
            record["_tax"] = tax[hint]
            record["notes"].append(
                f"NCBI taxid {hint} is named {tax[hint]['scientific_name']}, not {record['name']}."
            )
    missing = [record for record in records if "_tax" not in record]
    print(f"name searches for {len(missing)} records", flush=True)
    for record in missing:
        for candidate in (record["name"], record.get("seed_synonym"), record.get("ncbi_name_hint")):
            if not candidate:
                continue
            found = search_taxid_by_name(candidate)
            if not found:
                continue
            extra = fetch_taxonomy([found])
            if found in extra and (
                taxonomy_matches(record, extra[found]) or keys_match(extra[found]["scientific_name"], candidate)
            ):
                record["_tax"] = extra[found]
                break
    for record in records:
        tax_rec = record.get("_tax")
        if not tax_rec:
            record["notes"].append("No NCBI Taxonomy record matched this name.")
            continue
        record["ncbi_taxid"] = tax_rec["taxid"]
        record["ncbi_scientific_name"] = tax_rec["scientific_name"]
        record["ncbi_rank"] = tax_rec["rank"]
        record["ncbi_authority"] = " | ".join(tax_rec["authorities"]) or None
        record["ncbi_authority_in_quotes"] = any(item.startswith('"') for item in tax_rec["authorities"])
        record["lineage"] = tax_rec["lineage"] or None
        if tax_rec["type_material"]:
            record["type_strain"] = tax_rec["type_material"]
            record["type_strain_provenance"] = "ncbi_taxonomy"
        elif record["name"] in LPSN_VERIFIED and LPSN_VERIFIED[record["name"]].get("type_strain_lpsn"):
            record["type_strain"] = LPSN_VERIFIED[record["name"]]["type_strain_lpsn"]
            record["type_strain_provenance"] = LPSN_VERIFIED[record["name"]]["lpsn_url"]
        for synonym in tax_rec["synonyms"]:
            if synonym and not keys_match(synonym, record["name"]) and synonym not in record["synonyms"]:
                if not synonym.lower().startswith("strain "):
                    record["synonyms"].append(synonym)
        url = f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={tax_rec['taxid']}"
        if url not in record["source_urls"]:
            record["source_urls"].append(url)
        if (
            record["ncbi_scientific_name"]
            and not keys_match(record["ncbi_scientific_name"], record["name"])
            and record.get("included_because") == "curator_seed_culturomics_2026-10-20"
        ):
            # Current NCBI name becomes the canonical name; the seed name stays a synonym.
            previous = record["name"]
            record["name"] = record["ncbi_scientific_name"]
            if previous not in record["synonyms"] and not keys_match(previous, record["name"]):
                record["synonyms"].append(previous)
            record["notes"].append(f"Canonical name set to the NCBI scientific name; seed name was {previous}.")

    print("resolving assemblies", flush=True)
    hints = [record["assembly_hint"] for record in records if record.get("assembly_hint")]
    # WGS master records are not assembly accessions; resolve them.
    for record in records:
        if record.get("assembly_hint") or not record.get("wgs_hint"):
            continue
        result = esearch("assembly", record["wgs_hint"], retmax=3)
        summaries = esummary("assembly", result.get("idlist") or [])
        accessions = [item.get("assemblyaccession") for item in summaries.values() if item.get("assemblyaccession")]
        if len(accessions) == 1:
            record["assembly_hint"] = accessions[0]
            hints.append(accessions[0])
    summaries = assembly_summaries(hints)
    for record in records:
        hint = record.get("assembly_hint")
        hint_ok = bool(hint and hint in summaries and assembly_acceptable(record, summaries[hint]))
        if hint_ok or not record.get("ncbi_taxid"):
            continue
        extra = search_assembly_by_taxid(record["ncbi_taxid"])
        if extra:
            summaries.update(assembly_summaries(extra))
            record["_assembly_candidates"] = extra
    chosen = {}
    for record in records:
        accession = choose_assembly(record, summaries)
        if accession:
            chosen[record["name"]] = accession
            record["genome_assembly_accession"] = accession
        elif record.get("assembly_hint"):
            record["notes"].append(
                f"Assembly hint {record['assembly_hint']} was not accepted because the NCBI organism did not match."
            )
    print(f"datasets reports for {len(chosen)} assemblies", flush=True)
    reports = datasets_reports(list(chosen.values()))
    print("checking 16S accessions", flush=True)
    rrna_summaries = nuccore_summaries([record.get("rrna_16s_hint") for record in records])
    for record in records:
        hint = record.get("rrna_16s_hint")
        summary = rrna_summaries.get(hint or "")
        if summary and rrna_ok(record, summary):
            record["rrna_16s_accession"] = hint
            record["rrna_16s_length"] = as_int(summary.get("slen"))
            record["rrna_16s_provenance"] = {
                "source": "ncbi_nuccore",
                "title": summary.get("title"),
                "taxid": as_int(summary.get("taxid")),
                "retrieved": RETRIEVED,
            }
        elif hint:
            record["notes"].append(f"16S hint {hint} was not confirmed as a 16S record for this taxon.")
        if not record.get("rrna_16s_accession"):
            found = search_16s(record)
            if found:
                extra = nuccore_summaries([found]).get(found)
                if extra and rrna_ok(record, extra):
                    record["rrna_16s_accession"] = found
                    record["rrna_16s_length"] = as_int(extra.get("slen"))
                    record["rrna_16s_provenance"] = {
                        "source": "ncbi_nuccore",
                        "title": extra.get("title"),
                        "taxid": as_int(extra.get("taxid")),
                        "retrieved": RETRIEVED,
                    }
    rna_by_name: dict[str, dict] = {}
    if not skip_rna:
        print("fetching RefSeq/GenBank RNA files for 16S presence", flush=True)
        jobs = {}
        with ThreadPoolExecutor(max_workers=6) as pool:
            for record in records:
                accession = record.get("genome_assembly_accession")
                summary = summaries.get(accession or "")
                if not summary:
                    continue
                jobs[pool.submit(fetch_rna, summary)] = record["name"]
            done = 0
            for future in as_completed(jobs):
                done += 1
                result = future.result()
                if result:
                    rna_by_name[jobs[future]] = result
                if done % 25 == 0:
                    print(f"  rna {done}/{len(jobs)}", flush=True)
    qc_rows = []
    for record in records:
        accession = record.get("genome_assembly_accession")
        if not accession:
            continue
        summary = summaries.get(accession)
        report = reports.get(accession)
        rna = rna_by_name.get(record["name"])
        row = qc_from_sources(record, summary, report, rna)
        record["genome_genbank_accession"] = row["genbank_accession"] or None
        record["genome_wgs_accession"] = row["wgs_accession"] or record.get("wgs_hint")
        record["genome_size_bp"] = row["total_length_bp"]
        record["gc_percent"] = row["gc_percent"]
        record["genome_ftp_path"] = row["genome_ftp_path"] or None
        record["genome_provenance"] = row["provenance"]
        record["rrna_16s_in_assembly"] = row["rrna_16s_in_assembly"] if row["rrna_16s_in_assembly"] != "" else None
        if not record.get("rrna_16s_length") and row["rrna_16s_length"] != "":
            record["rrna_16s_length"] = row["rrna_16s_length"]
            record["rrna_16s_provenance"] = {
                "source": "ncbi_genome_rna_file",
                "url": (rna or {}).get("rna_url"),
                "note": "Length taken from the annotated RNA file. No standalone 16S accession was verified.",
                "retrieved": RETRIEVED,
            }
        if accession:
            record["source_urls"].append(f"https://www.ncbi.nlm.nih.gov/assembly/{accession}")
        if record.get("rrna_16s_accession"):
            record["source_urls"].append(f"https://www.ncbi.nlm.nih.gov/nuccore/{record['rrna_16s_accession']}")
        if record.get("protologue_doi"):
            record["source_urls"].append("https://doi.org/" + record["protologue_doi"])
        qc_rows.append(row)

    print("downloading verified 16S sequences", flush=True)
    fasta_map = fetch_fasta([record["rrna_16s_accession"] for record in records if record.get("rrna_16s_accession")])
    blocked = set()
    for record in records:
        for key in name_keys(record["name"]) | name_keys(record.get("seed_name") or ""):
            blocked.add(key)
    print("baseline 16S", flush=True)
    baseline = [] if skip_baseline else baseline_16s(blocked)
    baseline_fasta = fetch_fasta([item["accession"] for item in baseline])

    cult_dir = out_dir / "culturomics"
    base_dir = out_dir / "baseline"
    trait_dir = out_dir / "traits"
    qc_dir = out_dir / "qc"
    for directory in (cult_dir, base_dir, trait_dir, qc_dir):
        directory.mkdir(parents=True, exist_ok=True)
    qc_by_name = {row["species"]: row for row in qc_rows}
    with (cult_dir / "species.jsonl").open("w") as handle:
        for record in records:
            payload = public_record(record, qc_by_name.get(record["name"]))
            handle.write(json.dumps(payload, ensure_ascii=False) + "\n")
    fasta_path = cult_dir / "type_16s.fasta"
    bundled = 0
    with fasta_path.open("w") as handle:
        for record in records:
            accession = record.get("rrna_16s_accession")
            sequence = fasta_map.get(accession or "")
            if not accession or not sequence:
                continue
            if not 400 <= len(sequence) <= 3000:
                continue
            handle.write(f">{accession}|{record['name']}|taxid:{record.get('ncbi_taxid') or 'NA'}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")
            bundled += 1
    with (base_dir / "minimal_16s.fasta").open("w") as handle:
        for item in baseline:
            sequence = baseline_fasta.get(item["accession"] or "")
            if not sequence:
                continue
            handle.write(
                f">{item['accession']}|{item['name']}|taxid:{item.get('taxid') or 'NA'}|baseline:grokbiome-minimal-{RETRIEVED}\n"
            )
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")
    (base_dir / "SOURCES.tsv").write_text(
        "name\taccession\tlength\ttaxid\ttitle\n"
        + "".join(
            f"{item['name']}\t{item['accession']}\t{item['length']}\t{item['taxid']}\t{(item['title'] or '').replace(chr(9), ' ')}\n"
            for item in baseline
            if item["accession"] in baseline_fasta
        )
    )
    (trait_dir / "traits.jsonl").write_text(
        "".join(json.dumps(trait, ensure_ascii=False) + "\n" for trait in TRAITS)
    )
    fields = list(qc_rows[0].keys()) if qc_rows else ["species"]
    write_tsv(qc_dir / "culturomics_genome_qc.tsv", qc_rows, fields)
    poor = [row for row in qc_rows if row["poor_quality"]]
    write_tsv(qc_dir / "poor_quality_genomes.tsv", poor, fields)
    missing_genome = [
        {"species": record["name"], "ncbi_taxid": record.get("ncbi_taxid") or "", "note": "no verified public assembly"}
        for record in records
        if not record.get("genome_assembly_accession")
    ]
    write_tsv(
        qc_dir / "no_public_genome.tsv",
        missing_genome,
        ["species", "ncbi_taxid", "note"],
    )
    n = len(records)
    coverage = {
        "retrieved": RETRIEVED,
        "n_species": n,
        "n_seed_culturomics": sum(1 for record in records if record["included_because"].startswith("curator_seed")),
        "n_additions": sum(1 for record in records if record["included_because"] == "literature_addition_2026"),
        "n_with_ncbi_taxid": sum(1 for record in records if record.get("ncbi_taxid")),
        "n_with_16s_accession": sum(1 for record in records if record.get("rrna_16s_accession")),
        "n_with_16s_in_assembly_or_accession": sum(
            1
            for record in records
            if record.get("rrna_16s_accession") or record.get("rrna_16s_in_assembly") is True
        ),
        "n_with_bundled_16s_sequence": bundled,
        "n_with_genome_assembly": sum(1 for record in records if record.get("genome_assembly_accession")),
        "n_with_genome_size": sum(1 for record in records if record.get("genome_size_bp")),
        "n_with_gc_percent": sum(1 for record in records if record.get("gc_percent") is not None),
        "n_validation_status_verified": sum(1 for record in records if record.get("validation_status_verified")),
        "n_validly_published_verified": sum(
            1
            for record in records
            if record.get("validation_status_verified") and str(record.get("validation_status") or "").startswith("validly published")
        ),
        "n_preprint": sum(
            1 for record in records if record.get("validation_status") == "preprint (not yet effectively published)"
        ),
        "n_curator_status_unverified": sum(1 for record in records if record.get("curator_lpsn_status_raw")),
        "n_poor_quality_genomes": len(poor),
        "n_no_public_genome": len(missing_genome),
        "baseline_name": f"grokbiome-minimal-{RETRIEVED}",
        "baseline_n_sequences": sum(1 for item in baseline if item["accession"] in baseline_fasta),
        "baseline_note": "Minimal demonstration baseline of public RefSeq 16S sequences. Not SILVA and not GTDB.",
        "lpsn_bulk": "not run; LPSN_API_TOKEN was not used. Spotlight pages were read individually.",
        "checkm2": "not run",
    }
    (cult_dir / "coverage.json").write_text(json.dumps(coverage, indent=2) + "\n")
    (cult_dir / "search_log.json").write_text(json.dumps(SEARCH_LOG, indent=2) + "\n")
    print(json.dumps(coverage, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=ROOT / "src" / "grokbiome" / "data")
    parser.add_argument("--limit", type=int, default=None, help="Debug: first N seed rows, plus all additions")
    parser.add_argument("--skip-rna", action="store_true")
    parser.add_argument("--skip-baseline", action="store_true")
    args = parser.parse_args()
    build(args.seed, args.out, args.limit, args.skip_rna, args.skip_baseline)


if __name__ == "__main__":
    main()
