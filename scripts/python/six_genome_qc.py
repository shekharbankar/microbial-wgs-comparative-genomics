#!/usr/bin/env python3

import csv
from pathlib import Path

from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

ROOT = Path(__file__).resolve().parents[2]
GENOMES = ROOT / "data/raw/ecoli/nitrofurantoin_six_genomes/ncbi_dataset/data"
MANIFEST = ROOT / "data/metadata/nitrofurantoin_six_genome_manifest.tsv"
OUTPUT = ROOT / "results/qc/six_genome_qc.tsv"


def main():
    with MANIFEST.open(newline="", encoding="utf-8") as file:
        samples = list(csv.DictReader(file, delimiter="\t"))

    rows = []

    for sample in samples:
        accession = sample["assembly_accession"]
        files = list((GENOMES / accession).glob("*_genomic.fna"))

        if len(files) != 1:
            raise ValueError(f"{accession}: expected one FASTA, found {len(files)}")

        records = list(SeqIO.parse(files[0], "fasta"))
        if not records:
            raise ValueError(f"{accession}: empty FASTA")

        sequence = "".join(str(record.seq).upper() for record in records)
        valid = sum(sequence.count(base) for base in "ACGT")
        n_bases = sequence.count("N")
        other = len(sequence) - valid - n_bases

        rows.append({
            "assembly_accession": accession,
            "sample_name": sample["sample_name"],
            "strain": sample["strain"],
            "condition": sample["condition"],
            "chromosome_records": len(records),
            "total_length_bp": len(sequence),
            "GC_percent": round(gc_fraction(sequence) * 100, 2),
            "N_bases": n_bases,
            "other_non_ACGTN_bases": other,
            "sequence_integrity_check":
                "PASS" if valid + n_bases == len(sequence) else "REVIEW"
        })

    if not rows:
        raise ValueError("No genome records found in manifest")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(
            file, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Genomes analysed: {len(rows)}")
    print(f"Output: {OUTPUT.relative_to(ROOT)}")
    for row in rows:
        print(
            row["assembly_accession"],
            row["total_length_bp"],
            row["GC_percent"],
            row["sequence_integrity_check"]
        )


if __name__ == "__main__":
    main()
