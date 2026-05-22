# jprimer

`jprimer` extracts three FASTA files from genomic FASTA and CDS-only GFF3 input for RT-PCR primer design:

- total CDS
- exon-specific CDS
- exon-junction sequences

## Usage

```bash
jprimer <fasta_path> <gene_name> <gff3_path> [--junction-size N]
```

Outputs are written to the current directory:

- `<gene_name>_cds_total.fasta`
- `<gene_name>_cds_exons.fasta`
- `<gene_name>_cds_junctions.fasta`
