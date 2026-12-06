#!/usr/bin/env python3
"""Download culturomics genome assemblies listed in the library.

FASTA files are written to a directory you choose. They are not committed.
Requires network access to NCBI. Uses the HTTPS path stored on each record
when `genome_ftp_path` is present, and otherwise skips that species.

Example:
  python scripts/fetch_genomes.py --out ./genomes --limit 5
"""

from __future__ import annotations

import argparse
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIBRARY = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    written = 0
    for line in LIBRARY.read_text().splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        ftp = record.get("genome_ftp_path")
        accession = record.get("genome_assembly_accession")
        if not ftp or not accession:
            continue
        directory = str(ftp).replace("ftp://", "https://").rstrip("/")
        name = directory.rsplit("/", 1)[-1]
        url = f"{directory}/{name}_genomic.fna.gz"
        destination = args.out / f"{accession}.fna.gz"
        if destination.exists():
            continue
        request = urllib.request.Request(url, headers={"User-Agent": "grokbiome/0.1"})
        with urllib.request.urlopen(request, timeout=120) as response:
            destination.write_bytes(response.read())
        written += 1
        print(destination)
        if args.limit is not None and written >= args.limit:
            break
    print(f"downloaded {written}")


if __name__ == "__main__":
    main()
