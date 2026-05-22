from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


class JPrimerError(Exception):
    """Raised for clean CLI errors."""


@dataclass(frozen=True)
class CDSFeature:
    seqid: str
    start: int
    end: int
    strand: str
    attributes: dict[str, str]

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class FastaRecord:
    header: str
    sequence: str


def parse_fasta(path: str | Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current_id: str | None = None

    with Path(path).open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current_id = line[1:].split()[0]
                if not current_id:
                    raise JPrimerError(f"Invalid FASTA header at line {line_number}.")
                records.setdefault(current_id, [])
                continue
            if current_id is None:
                raise JPrimerError("FASTA sequence found before the first header.")
            records[current_id].append(line)

    if not records:
        raise JPrimerError("No FASTA records were found.")
    return {record_id: "".join(parts) for record_id, parts in records.items()}


def parse_gff3_attributes(value: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    if value == ".":
        return attributes
    for item in value.split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, attr_value = item.split("=", 1)
            attributes[key] = attr_value
        else:
            attributes[item] = ""
    return attributes


def parse_cds_gff3(path: str | Path) -> list[CDSFeature]:
    features: list[CDSFeature] = []

    with Path(path).open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            columns = line.split("\t")
            if len(columns) != 9:
                raise JPrimerError(f"GFF3 line {line_number} must have 9 tab-separated columns.")

            seqid, _source, feature_type, start_text, end_text, _score, strand, _phase, attrs = columns
            if feature_type != "CDS":
                raise JPrimerError(f"GFF3 line {line_number} is {feature_type!r}; only CDS rows are supported.")
            if strand not in {"+", "-"}:
                raise JPrimerError(f"GFF3 line {line_number} has invalid strand {strand!r}.")

            try:
                start = int(start_text)
                end = int(end_text)
            except ValueError as exc:
                raise JPrimerError(f"GFF3 line {line_number} has non-integer coordinates.") from exc

            if start < 1 or end < start:
                raise JPrimerError(f"GFF3 line {line_number} has invalid coordinates {start}..{end}.")

            features.append(
                CDSFeature(
                    seqid=seqid,
                    start=start,
                    end=end,
                    strand=strand,
                    attributes=parse_gff3_attributes(attrs),
                )
            )

    if not features:
        raise JPrimerError("No CDS rows were found in the GFF3 file.")

    seqids = {feature.seqid for feature in features}
    if len(seqids) != 1:
        raise JPrimerError("All CDS rows must use the same seqid/chromosome.")

    strands = {feature.strand for feature in features}
    if len(strands) != 1:
        raise JPrimerError("All CDS rows must use the same strand.")

    return features


def write_fasta(path: str | Path, records: Iterable[FastaRecord], line_width: int = 80) -> None:
    with Path(path).open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            sequence = record.sequence
            for start in range(0, len(sequence), line_width):
                handle.write(sequence[start : start + line_width] + "\n")
