from __future__ import annotations

import argparse
import sys

from jprimer.core import extract_outputs
from jprimer.io import JPrimerError


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="jprimer",
        description="Extract CDS, exon-specific CDS, and exon-junction FASTA sequences.",
    )
    parser.add_argument("fasta_path", help="path to genomic multi-FASTA file")
    parser.add_argument("gene_name", help="target gene name")
    parser.add_argument("gff3_path", help="path to CDS-only GFF3 file")
    parser.add_argument(
        "-n",
        "--junction-size",
        type=int,
        default=25,
        help="number of bases to extract from each side of a junction (default: 25)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        output_paths = extract_outputs(
            fasta_path=args.fasta_path,
            gene_name=args.gene_name,
            gff3_path=args.gff3_path,
            junction_size=args.junction_size,
        )
    except JPrimerError as exc:
        parser.exit(1, f"jprimer: error: {exc}\n")

    for path in output_paths:
        print(path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
