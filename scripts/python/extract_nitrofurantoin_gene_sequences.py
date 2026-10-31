#!/usr/bin/env python3

"""Extract nfsA and nfsB CDS sequences from six genome annotations."""

import csv
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "data/metadata/nitrofurantoin_six_genome_manifest.tsv"
ANNOTATIONS = ROOT / "data/processed/annotations/ncbi_dataset/data"
STATUS = ROOT / "results/analysis/nitrofurantoin_gene_annotation_status.tsv"
OUTPUT = ROOT / "results/analysis/nitrofurantoin_nfsA_nfsB_sequences.fasta"

TARGET_GENES = {"nfsA", "nfsB"}


def parse_header(description):
    attributes = {}
    for item in description.split("[")[1:]:
        if "]" in item and "=" in item:
            key, value = item.split("]", 1)[0].split("=", 1)
            attributes[key] = value
    return attributes


def main():
    with MANIFEST.open(newline="") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))

    with STATUS.open(newline="") as handle:
        status_rows = list(csv.DictReader(handle, delimiter="\t"))

    status_lookup = {
        (row["assembly_accession"], row["gene"]): row["annotation_status"]
        for row in status_rows
    }

    records = []
    seen = set()

    for sample in samples:
        accession = sample["assembly_accession"]
        cds_file = ANNOTATIONS / accession / "cds_from_genomic.fna"

        if not cds_file.is_file():
            raise FileNotFoundError(f"Missing CDS FASTA: {cds_file}")

        for record in SeqIO.parse(cds_file, "fasta"):
            fields = parse_header(record.description)
            gene = fields.get("gene")

            if gene not in TARGET_GENES:
                continue

            key = (accession, gene)
            if key in seen:
                raise ValueError(f"Duplicate {gene} sequence for {accession}")
            seen.add(key)

            status = status_lookup.get(key, "status_not_found")
            pseudo = fields.get("pseudo", "false").lower() == "true"
            partial = fields.get("partial", "not_marked")
            locus = fields.get("locus_tag", "unknown")

            record.id = (
                f"{accession}|{sample['sample_name']}|{gene}|{status}"
                f"|locus_tag={locus}|pseudo={str(pseudo).lower()}"
                f"|partial={partial}"
            )
            record.description = ""
            records.append(record)

    expected = {
        (sample["assembly_accession"], gene)
        for sample in samples
        for gene in TARGET_GENES
    }

    if seen != expected:
        raise ValueError(
            f"Sequence set mismatch. Missing={sorted(expected - seen)}; "
            f"extra={sorted(seen - expected)}"
        )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, OUTPUT, "fasta")

    print(f"Genomes checked: {len(samples)}")
    print(f"Gene sequences extracted: {len(records)}")
    print(f"Output saved to: {OUTPUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
