"""Read taxonomic profiles, ASV tables, FASTA, and FASTQ."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class TaxonCount:
    name: str
    abundance: float
    sample: str = "sample"


@dataclass(frozen=True)
class SequenceRecord:
    seq_id: str
    sequence: str
    count: float = 1.0
    quality: str | None = None


def _open_text(path: Path):
    return path.open(newline="")


def read_fasta(path: Path) -> list[SequenceRecord]:
    records: list[SequenceRecord] = []
    name: str | None = None
    chunks: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append(SequenceRecord(name, "".join(chunks)))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append(SequenceRecord(name, "".join(chunks)))
    return records


def read_fastq(path: Path) -> list[SequenceRecord]:
    records: list[SequenceRecord] = []
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip() != ""]
    if len(lines) % 4 != 0:
        raise ValueError(f"{path} is not a 4-line FASTQ")
    for index in range(0, len(lines), 4):
        header, sequence, _plus, quality = lines[index : index + 4]
        records.append(SequenceRecord(header[1:].split()[0], sequence, quality=quality))
    return records


def read_asv_table(path: Path, sample: str | None = None) -> dict[str, float]:
    """DADA2/QIIME-style TSV. The first column is the feature id."""
    with _open_text(path) as handle:
        rows = [row for row in csv.reader(handle, delimiter="\t") if row and not row[0].startswith("#")]
    if not rows:
        raise ValueError(f"{path} has no ASV rows")
    header_present = len(rows[0]) == 1 or not _is_number(rows[0][1])
    if header_present:
        sample_names = rows[0][1:]
        body = rows[1:]
    else:
        width = max(len(row) for row in rows) - 1
        sample_names = [sample or "sample"] if width <= 1 else [f"sample{i + 1}" for i in range(width)]
        body = rows
    if not sample_names:
        raise ValueError(f"{path} has no sample column")
    if sample is None:
        column = 1
    else:
        if sample not in sample_names:
            raise ValueError(f"Sample {sample!r} is not in {path}")
        column = 1 + sample_names.index(sample)
    counts: dict[str, float] = {}
    for row in body:
        if len(row) <= column:
            continue
        counts[row[0]] = float(row[column] or 0)
    return counts


def _is_number(value: str) -> bool:
    try:
        float(value)
    except ValueError:
        return False
    return True


def read_profile(path: Path, sample: str | None = None) -> list[TaxonCount]:
    """Detect MetaPhlAn, Kraken, a two-column taxon table, a BIOM-like matrix, or a name list."""
    text = path.read_text()
    lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if not lines:
        return []
    first = lines[0]
    if "clade_name" in text.splitlines()[0].lower() or "|s__" in first or first.startswith("k__"):
        return _metaphlan(lines, sample or "sample")
    if first.lower().startswith("percentage") or "\tS\t" in text or "\tS1\t" in text:
        return _kraken(lines, sample or "sample")
    delimiter = "\t" if "\t" in first else ","
    rows = list(csv.reader(lines, delimiter=delimiter))
    header = rows[0]
    if len(header) == 2 and not _is_number(header[1]):
        return _pairs(rows, sample or header[1])
    if len(header) >= 2 and not _is_number(header[1]) and any(_is_number(row[-1]) for row in rows[1:3] if len(row) > 1):
        return _matrix(header, rows[1:], sample)
    if len(header) >= 2 and _is_number(header[1] if len(rows) == 1 else rows[0][1] if _is_number(rows[0][1]) else ""):
        return _pairs(rows, sample or "sample")
    if len(header) == 1 or (len(header) > 1 and not any(_is_number(cell) for row in rows for cell in row[1:])):
        return [TaxonCount(row[0].strip(), 1.0, sample or "sample") for row in rows if row and row[0].strip()]
    return _pairs(rows, sample or "sample")


def _metaphlan(lines: list[str], sample: str) -> list[TaxonCount]:
    counts: list[TaxonCount] = []
    for line in lines:
        if line.lower().startswith("clade_name"):
            continue
        parts = line.split("\t")
        clade = parts[0]
        if "|s__" not in clade and not clade.startswith("s__"):
            continue
        if "|t__" in clade:
            continue
        try:
            abundance = float(parts[2])
        except (IndexError, ValueError):
            continue
        counts.append(TaxonCount(clade, abundance, sample))
    return counts


def _kraken(lines: list[str], sample: str) -> list[TaxonCount]:
    counts: list[TaxonCount] = []
    for line in lines:
        parts = line.split("\t")
        if len(parts) < 6 or parts[0].lower().startswith("percentage"):
            continue
        rank = parts[3].strip()
        if rank not in {"S", "S1"}:
            continue
        if rank == "S1":
            continue
        try:
            abundance = float(parts[0])
        except ValueError:
            continue
        counts.append(TaxonCount(parts[5].strip(), abundance, sample))
    return counts


def _pairs(rows: list[list[str]], sample: str) -> list[TaxonCount]:
    counts: list[TaxonCount] = []
    start = 0
    if rows and rows[0] and not _is_number(rows[0][1] if len(rows[0]) > 1 else "x"):
        start = 1
    for row in rows[start:]:
        if len(row) == 1:
            counts.append(TaxonCount(row[0].strip(), 1.0, sample))
            continue
        counts.append(TaxonCount(row[0].strip(), float(row[1]), sample))
    return counts


def _matrix(header: list[str], rows: list[list[str]], sample: str | None) -> list[TaxonCount]:
    sample_names = header[1:]
    # A trailing taxonomy column is not numeric.
    numeric = []
    for name, column in zip(sample_names, range(1, len(header)), strict=True):
        values = [row[column] for row in rows if len(row) > column]
        if values and all(_is_number(value) or value == "" for value in values):
            numeric.append((name, column))
    if sample is not None:
        chosen = [item for item in numeric if item[0] == sample]
        if not chosen:
            raise ValueError(f"Sample {sample!r} is not in the table")
    else:
        chosen = numeric[:1]
    counts: list[TaxonCount] = []
    for name, column in chosen:
        for row in rows:
            if len(row) <= column or row[column] == "":
                continue
            label = row[0].strip()
            if len(header) > column and header[-1].lower() in {"taxonomy", "lineage"} and label == "":
                continue
            counts.append(TaxonCount(label, float(row[column]), name))
    return counts


def mean_phred(records: list[SequenceRecord]) -> float | None:
    scores: list[int] = []
    for record in records:
        if not record.quality:
            continue
        scores.extend(ord(char) - 33 for char in record.quality)
    if not scores:
        return None
    return sum(scores) / len(scores)
