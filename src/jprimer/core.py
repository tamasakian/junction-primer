from __future__ import annotations

from pathlib import Path

from jprimer.io import CDSFeature, FastaRecord, JPrimerError, parse_cds_gff3, parse_fasta, write_fasta


_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def extract_sequence(chromosome: str, feature: CDSFeature) -> str:
    return chromosome[feature.start - 1 : feature.end]


def validate_features(features: list[CDSFeature], fasta_records: dict[str, str]) -> None:
    seqid = features[0].seqid
    if seqid not in fasta_records:
        raise JPrimerError(f"Seqid {seqid!r} from GFF3 was not found in the FASTA file.")

    chromosome_length = len(fasta_records[seqid])
    for feature in features:
        if feature.end > chromosome_length:
            raise JPrimerError(
                f"CDS coordinate {feature.start}..{feature.end} exceeds FASTA record {seqid!r} length "
                f"({chromosome_length})."
            )


def sort_transcription_order(features: list[CDSFeature]) -> list[CDSFeature]:
    strand = features[0].strand
    return sorted(features, key=lambda feature: feature.start, reverse=(strand == "-"))


def oriented_exon_sequences(features: list[CDSFeature], chromosome: str) -> list[str]:
    strand = features[0].strand
    ordered_features = sort_transcription_order(features)
    sequences = [extract_sequence(chromosome, feature) for feature in ordered_features]
    if strand == "-":
        return [reverse_complement(sequence) for sequence in sequences]
    return sequences


def build_total_cds(gene_name: str, exon_sequences: list[str]) -> FastaRecord:
    return FastaRecord(f"{gene_name}_CDS_total", "".join(exon_sequences))


def build_exon_records(gene_name: str, exon_sequences: list[str]) -> list[FastaRecord]:
    return [
        FastaRecord(f"{gene_name}_CDS_exon_{index}", sequence)
        for index, sequence in enumerate(exon_sequences, start=1)
    ]


def intron_length(left: CDSFeature, right: CDSFeature) -> int:
    lower = min(left, right, key=lambda feature: feature.start)
    upper = max(left, right, key=lambda feature: feature.start)
    return max(0, upper.start - lower.end - 1)


def build_junction_records(
    gene_name: str,
    features: list[CDSFeature],
    exon_sequences: list[str],
    junction_size: int,
) -> list[FastaRecord]:
    ordered_features = sort_transcription_order(features)
    records: list[FastaRecord] = []

    for index, (left_feature, right_feature, left_sequence, right_sequence) in enumerate(
        zip(ordered_features, ordered_features[1:], exon_sequences, exon_sequences[1:]),
        start=1,
    ):
        left_part = left_sequence[-junction_size:] if junction_size else ""
        right_part = right_sequence[:junction_size] if junction_size else ""
        length = intron_length(left_feature, right_feature)
        records.append(FastaRecord(f"{gene_name}_junction_{index} intron_length={length};", left_part + right_part))

    return records


def extract_outputs(
    fasta_path: str | Path,
    gene_name: str,
    gff3_path: str | Path,
    junction_size: int = 25,
    output_dir: str | Path = ".",
) -> list[Path]:
    if junction_size < 0:
        raise JPrimerError("--junction-size must be 0 or greater.")
    if not gene_name:
        raise JPrimerError("gene_name must not be empty.")

    fasta_records = parse_fasta(fasta_path)
    features = parse_cds_gff3(gff3_path)
    validate_features(features, fasta_records)

    chromosome = fasta_records[features[0].seqid]
    exon_sequences = oriented_exon_sequences(features, chromosome)

    output_root = Path(output_dir)
    output_root.mkdir(parents=True, exist_ok=True)

    total_path = output_root / f"{gene_name}_cds_total.fasta"
    exons_path = output_root / f"{gene_name}_cds_exons.fasta"
    junctions_path = output_root / f"{gene_name}_cds_junctions.fasta"

    write_fasta(total_path, [build_total_cds(gene_name, exon_sequences)])
    write_fasta(exons_path, build_exon_records(gene_name, exon_sequences))
    write_fasta(junctions_path, build_junction_records(gene_name, features, exon_sequences, junction_size))

    return [total_path, exons_path, junctions_path]
