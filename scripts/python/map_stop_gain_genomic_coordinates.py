#!/usr/bin/env python3

import csv
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "results/analysis/validated_stop_gain_variants.tsv"
OUTPUT = ROOT / "results/analysis/stop_gain_genomic_coordinates.tsv"
ANNOTATIONS = ROOT / "data/processed/annotations/ncbi_dataset/data"

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def find_cds(accession, locus_tag, gene):
    gbff = ANNOTATIONS / accession / "genomic.gbff"

    if not gbff.is_file():
        raise FileNotFoundError(f"GenBank file missing: {gbff}")

    for record in SeqIO.parse(gbff, "genbank"):
        for feature in record.features:
            if (
                feature.type == "CDS"
                and locus_tag in feature.qualifiers.get("locus_tag", [])
                and gene in feature.qualifiers.get("gene", [])
            ):
                return record, feature

    raise ValueError(f"CDS not found: {accession}, {locus_tag}, {gene}")


def map_position(accession, locus_tag, gene, position, expected_base):
    record, feature = find_cds(accession, locus_tag, gene)
    cds = str(feature.extract(record.seq)).upper()

    if not 1 <= position <= len(cds):
        raise ValueError(f"CDS position out of range: {gene} {position}")

    cds_base = cds[position - 1]

    if cds_base != expected_base:
        raise ValueError(
            f"CDS base mismatch: {accession} {gene} position {position}"
        )

    start = int(feature.location.start)
    end = int(feature.location.end)

    if feature.location.strand == 1:
        coordinate = start + position
        strand = "+"
    elif feature.location.strand == -1:
        coordinate = end - position + 1
        strand = "-"
    else:
        raise ValueError(f"Unknown strand: {accession}, {gene}")

    forward_base = str(record.seq[coordinate - 1]).upper()
    genomic_cds_base = (
        forward_base if strand == "+" else forward_base.translate(COMPLEMENT)
    )

    if genomic_cds_base != cds_base:
        raise ValueError(f"Strand/base verification failed: {accession}, {gene}")

    codon_start = ((position - 1) // 3) * 3

    return {
        "record": record.id,
        "coordinate": coordinate,
        "strand": strand,
        "cds_base": cds_base,
        "genomic_forward_base": forward_base,
        "codon": cds[codon_start:codon_start + 3],
        "cds_length": len(cds),
    }


def main():
    with INPUT.open(newline="") as handle:
        variants = list(csv.DictReader(handle, delimiter="\t"))

    results = []

    for row in variants:
        gene = row["gene"]
        position = int(row["cds_position"])

        reference = map_position(
            row["reference_accession"],
            row["reference_locus_tag"],
            gene,
            position,
            row["reference_base"],
        )

        derivative = map_position(
            row["derivative_accession"],
            row["derivative_locus_tag"],
            gene,
            position,
            row["derivative_base"],
        )

        if reference["codon"] != row["reference_codon"]:
            raise ValueError(f"Reference codon mismatch: {gene}, {position}")

        if derivative["codon"] != row["derivative_codon"]:
            raise ValueError(f"Derivative codon mismatch: {gene}, {position}")

        if reference["cds_length"] != derivative["cds_length"]:
            raise ValueError(f"CDS length mismatch: {gene}, {position}")

        if reference["cds_base"] == derivative["cds_base"]:
            raise ValueError(f"No nucleotide difference: {gene}, {position}")

        results.append({
            "gene": gene,
            "cds_position": position,
            "reference_accession": row["reference_accession"],
            "reference_locus_tag": row["reference_locus_tag"],
            "reference_record": reference["record"],
            "reference_genomic_coordinate_1based": reference["coordinate"],
            "reference_strand": reference["strand"],
            "reference_cds_base": reference["cds_base"],
            "reference_genomic_forward_base": reference["genomic_forward_base"],
            "reference_codon": reference["codon"],
            "derivative_accession": row["derivative_accession"],
            "derivative_locus_tag": row["derivative_locus_tag"],
            "derivative_record": derivative["record"],
            "derivative_genomic_coordinate_1based": derivative["coordinate"],
            "derivative_strand": derivative["strand"],
            "derivative_cds_base": derivative["cds_base"],
            "derivative_genomic_forward_base": derivative["genomic_forward_base"],
            "derivative_codon": derivative["codon"],
            "validation_status": "PASS",
        })

    if len(results) != 3:
        raise ValueError(f"Expected 3 variants, found {len(results)}")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(results[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(results)

    print("Variants mapped and verified:", len(results))

    for row in results:
        print(
            f"PASS: {row['gene']} CDS {row['cds_position']} | "
            f"{row['reference_genomic_coordinate_1based']} "
            f"({row['reference_strand']}) -> "
            f"{row['derivative_genomic_coordinate_1based']} "
            f"({row['derivative_strand']})"
        )

    print("Output:", OUTPUT)


if __name__ == "__main__":
    main()
