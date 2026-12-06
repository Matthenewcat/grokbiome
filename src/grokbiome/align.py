"""Sequence identity for short 16S comparisons.

Identity is the fraction of identical residues in a semi-global alignment of the
query against the reference (free end gaps on the reference). That is the overlap
identity of an amplicon placed on a full-length gene, not a k-mer distance.
The biological species cutoff of 98.65% is applied by the caller.
"""

from __future__ import annotations

import re
from collections import Counter

_TRANS = str.maketrans("ACGTURYKMSWBDHVNacgturykmswbdhvn", "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn")
_NON_BASE = re.compile(r"[^ACGT]")


def clean_sequence(sequence: str) -> str:
    return _NON_BASE.sub("", sequence.upper().replace("U", "T"))


def revcomp(sequence: str) -> str:
    return clean_sequence(sequence).translate(_TRANS)[::-1]


def kmer_containment(query: str, reference_kmers: set[str], k: int = 8) -> float:
    if len(query) < k or not reference_kmers:
        return 0.0
    total = 0
    shared = 0
    for index in range(len(query) - k + 1):
        total += 1
        if query[index : index + k] in reference_kmers:
            shared += 1
    return shared / total if total else 0.0


def kmers_of(sequence: str, k: int = 8) -> set[str]:
    if len(sequence) < k:
        return set()
    return {sequence[index : index + k] for index in range(len(sequence) - k + 1)}


def semi_global_identity(query: str, reference: str) -> tuple[float, int, int]:
    """Return identity, matches, and alignment length. Query ends are not free."""
    query_length, reference_length = len(query), len(reference)
    if query_length == 0 or reference_length == 0:
        return 0.0, 0, 0
    if query_length * reference_length > 300_000:
        return _banded_identity(query, reference, band=40)
    score = [[0] * (reference_length + 1) for _ in range(query_length + 1)]
    matches = [[0] * (reference_length + 1) for _ in range(query_length + 1)]
    length = [[0] * (reference_length + 1) for _ in range(query_length + 1)]
    for i in range(1, query_length + 1):
        score[i][0] = -i
        length[i][0] = i
    for i in range(1, query_length + 1):
        base = query[i - 1]
        for j in range(1, reference_length + 1):
            same = base == reference[j - 1]
            diagonal = score[i - 1][j - 1] + (1 if same else -1)
            up = score[i - 1][j] - 1
            left = score[i][j - 1] - 1
            best = diagonal
            best_matches = matches[i - 1][j - 1] + (1 if same else 0)
            best_length = length[i - 1][j - 1] + 1
            if up > best:
                best = up
                best_matches = matches[i - 1][j]
                best_length = length[i - 1][j] + 1
            if left > best:
                best = left
                best_matches = matches[i][j - 1]
                best_length = length[i][j - 1] + 1
            score[i][j] = best
            matches[i][j] = best_matches
            length[i][j] = best_length
    end = max(range(reference_length + 1), key=lambda j: (score[query_length][j], matches[query_length][j]))
    aligned = length[query_length][end]
    matched = matches[query_length][end]
    return (matched / aligned if aligned else 0.0), matched, aligned


def _banded_identity(query: str, reference: str, band: int) -> tuple[float, int, int]:
    """Banded global identity used when both strings are long and similar."""
    query_length, reference_length = len(query), len(reference)
    neg = -10**8
    prev_score = [neg] * (reference_length + 1)
    prev_match = [0] * (reference_length + 1)
    prev_len = [0] * (reference_length + 1)
    for j in range(min(reference_length, band) + 1):
        prev_score[j] = 0
    for i in range(1, query_length + 1):
        score = [neg] * (reference_length + 1)
        match = [0] * (reference_length + 1)
        leng = [0] * (reference_length + 1)
        center = round(i * reference_length / query_length)
        left = max(1, center - band)
        right = min(reference_length, center + band)
        base = query[i - 1]
        for j in range(left, right + 1):
            same = base == reference[j - 1]
            diagonal = prev_score[j - 1] + (1 if same else -1)
            up = prev_score[j] - 1
            left_score = score[j - 1] - 1
            best = diagonal
            best_matches = prev_match[j - 1] + (1 if same else 0)
            best_length = prev_len[j - 1] + 1
            if up > best:
                best = up
                best_matches = prev_match[j]
                best_length = prev_len[j] + 1
            if left_score > best:
                best = left_score
                best_matches = match[j - 1]
                best_length = leng[j - 1] + 1
            score[j] = best
            match[j] = best_matches
            leng[j] = best_length
        prev_score, prev_match, prev_len = score, match, leng
    end = max(range(reference_length + 1), key=lambda j: prev_score[j])
    aligned = prev_len[end]
    matched = prev_match[end]
    if aligned <= 0:
        return 0.0, 0, 0
    return matched / aligned, matched, aligned


def _window(query: str, reference: str) -> str:
    k = 8 if len(query) >= 8 else max(3, len(query) // 2)
    if len(query) < k or len(reference) < k:
        return reference
    index: dict[str, list[int]] = {}
    for position in range(len(reference) - k + 1):
        index.setdefault(reference[position : position + k], []).append(position)
    diagonals: Counter[int] = Counter()
    for position in range(len(query) - k + 1):
        for ref_pos in index.get(query[position : position + k], ())[:4]:
            diagonals[ref_pos - position] += 1
    if not diagonals:
        return reference
    diagonal = diagonals.most_common(1)[0][0]
    start = max(0, diagonal - 20)
    end = min(len(reference), max(0, diagonal) + len(query) + 20)
    return reference[start:end] or reference


def sequence_identity(query: str, reference: str) -> tuple[float, int, int]:
    """Best identity of either strand. Exact substrings return 1.0."""
    query_seq = clean_sequence(query)
    reference_seq = clean_sequence(reference)
    if not query_seq or not reference_seq:
        return 0.0, 0, 0
    best = (0.0, 0, 0)
    for strand in (query_seq, revcomp(query_seq)):
        if strand in reference_seq:
            return 1.0, len(strand), len(strand)
        identity = semi_global_identity(strand, _window(strand, reference_seq))
        if identity[0] > best[0]:
            best = identity
    return best
