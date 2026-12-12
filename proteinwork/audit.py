"""Descriptive quality checks for existing protein collections and traces."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterator, Mapping
import csv
import gzip
from dataclasses import dataclass, field
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from typing import TextIO

from Bio import SeqIO
from Bio.Data import IUPACData

from .validation import digest


_ALPHABET = frozenset(IUPACData.extended_protein_letters)
_AMBIGUOUS = frozenset("BJXZ")
_GAPS = str.maketrans("", "", "-.")


def _csv_sequences(stream: TextIO, column: str | None, group_by: str | None):
    reader = csv.DictReader(stream, strict=True)
    fields = reader.fieldnames or []
    if not fields or len(set(fields)) != len(fields):
        raise ValueError("Expected a CSV header with unique column names")
    if column is None:
        column = "aligned_sequence" if "aligned_sequence" in fields else "sequence"
    if column not in fields:
        raise ValueError(f"Missing CSV sequence column {column!r}")
    if group_by is not None and (group_by not in fields or group_by == column or not group_by):
        raise ValueError("Expected a separate grouping column in the CSV")
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"Malformed CSV row ending at line {reader.line_num}")
        group = None if group_by is None else row[group_by]
        if group is not None and (not group or group != group.strip()):
            raise ValueError(f"Missing or ambiguous group at line {reader.line_num}")
        yield group, row[column]


def _sequences(path: Path, column: str | None, group_by: str | None) -> Iterator[tuple[str | None, str]]:
    compressed = path.suffix.lower() == ".gz"
    suffix = (path.with_suffix("") if compressed else path).suffix.lower()
    opener = gzip.open if compressed else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        if suffix == ".csv":
            yield from _csv_sequences(stream, column, group_by)
        elif group_by is not None:
            raise ValueError("A grouping column requires CSV input")
        elif suffix in {".fa", ".faa", ".fasta", ".afa"}:
            if not stream.readline().startswith(">"):
                raise ValueError("Expected a FASTA header on the first line")
            stream.seek(0)
            for record in SeqIO.parse(stream, "fasta"):
                if not record.id:
                    raise ValueError("Empty FASTA identifier")
                yield None, str(record.seq)
        else:
            raise ValueError("Expected FASTA or CSV, optionally compressed with gzip")


@dataclass
class _Collection:
    counts: Counter[bytes] = field(default_factory=Counter)
    lengths: Counter[int] = field(default_factory=Counter)
    gapped: int = 0
    ambiguous: int = 0

    def add(self, raw: str, index: int) -> None:
        sequence = raw.translate(_GAPS).upper()
        if not sequence or not raw.isascii() or not _ALPHABET.issuperset(sequence):
            raise ValueError(f"Invalid or empty protein sequence at record {index}")
        self.gapped += len(sequence) != len(raw)
        self.ambiguous += not _AMBIGUOUS.isdisjoint(sequence)
        self.lengths[len(sequence)] += 1
        self.counts[sha256(sequence.encode("ascii")).digest()] += 1

    def summary(self, file_hash: str) -> dict:
        records = self.counts.total()
        return {
            "file_sha256": file_hash, "records": records, "distinct_sequences": len(self.counts),
            "repeated_records": records - len(self.counts), "records_with_gaps": self.gapped,
            "records_with_ambiguity": self.ambiguous,
            "ungapped_length": {"min": min(self.lengths), "max": max(self.lengths),
                                "mean": sum(n * count for n, count in self.lengths.items()) / records},
        }


def _read_file(path: Path, name: str, column: str | None, group_by: str | None):
    before = path.stat()
    groups = defaultdict(_Collection)
    try:
        for index, (group, raw) in enumerate(_sequences(path, column, group_by), start=1):
            groups[group if group is not None else name].add(raw, index)
    except (csv.Error, EOFError, UnicodeError) as error:
        raise ValueError("Malformed input stream") from error
    if not groups:
        raise ValueError("Dataset contains no records")
    file_hash = digest(path)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError("Input file changed during the audit")
    return file_hash, groups


def audit_datasets(datasets: Mapping[str, str | Path], *, column: str | None = None) -> dict:
    """Count exact overlap between named collections without returning sequences.

    Every input record contributes once. Matching ignores case and alignment
    gaps. Ambiguous letters are literal. CSV defaults to aligned_sequence,
    falling back to sequence. FASTA uses Biopython's record parser.
    """
    if not datasets:
        raise ValueError("Supply at least one dataset")
    summaries, counts = {}, {}
    for name, path in datasets.items():
        if not isinstance(name, str) or not name.strip() or name != name.strip():
            raise ValueError("Dataset names must be nonempty and trimmed")
        try:
            file_hash, groups = _read_file(Path(path), name, column, None)
            summaries[name] = groups[name].summary(file_hash)
            counts[name] = groups[name].counts
        except ValueError as error:
            raise ValueError(f"Dataset {name!r}, {error}") from error

    return _report(summaries, counts, column, None)


def audit_splits(path: str | Path, *, group_by: str = "split", column: str | None = None) -> dict:
    """Check groups in a single CSV. Group labels will appear in the report."""
    if not group_by:
        raise ValueError("A grouping column is required")
    file_hash, groups = _read_file(Path(path), "", column, group_by)
    if len(groups) < 2:
        raise ValueError("Expected at least two distinct groups")
    return _report({name: data.summary(file_hash) for name, data in groups.items()},
                   {name: data.counts for name, data in groups.items()}, column, group_by)


def _report(summaries, counts, column, group_by):
    overlaps = []
    for left, right in combinations(counts, 2):
        shared = counts[left].keys() & counts[right].keys()
        overlaps.append({
            "left": left, "right": right, "shared_sequences": len(shared),
            "left_records": sum(counts[left][key] for key in shared),
            "right_records": sum(counts[right][key] for key in shared),
        })
    return {"schema_version": 1, "identity": "uppercase_ungapped_literal",
            "csv_column": column, "group_by": group_by, "datasets": summaries, "overlaps": overlaps,
            "has_overlap": any(row["shared_sequences"] for row in overlaps)}
