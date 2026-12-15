#!/usr/bin/env python3

"""Validate candidate stop-gain variants against NCBI CDS records."""

import csv
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
ANNOTATIONS = ROOT / "data/processed/annotations/ncbi_dataset/data"
OUTPUT = ROOT / "results/analysis/validated_stop_gain_variants.tsv"

VARIANTS = [
    ("GCF_000597845.1", "BU34_RS01915", "GCF_000599645.1", "CF61_RS25690", "nfsA", 298, "CAG", "TAG"),
    ("GCF_000599665.1", "CF58_RS07610", "GCF_000599685.1", "CF59_RS07610", "nfsA", 58, "GAA", "TAA"),
    ("GCF_000599665.1", "CF58_RS06210", "GCF_000599685.1", "CF59_RS06250", "nfsB", 169, "AAA", "TAA"),
]

FIELDS = [
    "gene", "cds_position", "reference_accession", "reference_locus_tag",
    "reference_record", "reference_location", "reference_base",
    "reference_codon", "reference_amino_acid", "derivative_accession",
    "derivative_locus_tag", "derivative_record", "derivative_location",
    "derivative_base", "derivative_codon", "derivative_amino_acid",
    "reference_cds_length", "derivative_cds_length",
    "full_cds_mismatch_count", "mismatch_positions", "equal_cds_lengths",
    "expected_single_mismatch", "expected_codons_match",
    "stop_gain_confirmed", "validation_status",
]


def get_cds(accession, locus_tag):
    gbff = ANNOTATIONS / accession / "genomic.gbff"

    if not gbff.is_file():
        raise FileNotFoundError(f"GenBank file missing: {gbff}")

    for record in SeqIO.parse(gbff, "genbank"):
        for feature in record.features:
            if feature.type == "CDS" and locus_tag in feature.qualifiers.get("locus_tag", []):
                return str(feature.extract(record.seq)).upper(), record.id, str(feature.location)

    raise ValueError(f"CDS not found: {accession}, {locus_tag}")


def translate(codon):
    return str(Seq(codon).translate()) if len(codon) == 3 else "INVALID"


def validate_variant(variant):
    ref_acc, ref_tag, alt_acc, alt_tag, gene, position, expected_ref, expected_alt = variant

    ref_seq, ref_record, ref_location = get_cds(ref_acc, ref_tag)
    alt_seq, alt_record, alt_location = get_cds(alt_acc, alt_tag)

    start = ((position - 1) // 3) * 3

    if position < 1 or start + 3 > len(ref_seq) or start + 3 > len(alt_seq):
        raise ValueError(
            f"Complete codon at CDS position {position} is outside a sequence for {gene}"
        )

    ref_codon = ref_seq[start:start + 3]
    alt_codon = alt_seq[start:start + 3]

    mismatches = [
        i + 1 for i, (a, b) in enumerate(zip(ref_seq, alt_seq)) if a != b
    ]

    same_length = len(ref_seq) == len(alt_seq)
    one_mismatch = mismatches == [position]
    codons_match = ref_codon == expected_ref and alt_codon == expected_alt
    stop_gain = translate(ref_codon) != "*" and translate(alt_codon) == "*"

    passed = same_length and one_mismatch and codons_match and stop_gain

    return {
        "gene": gene,
        "cds_position": position,
        "reference_accession": ref_acc,
        "reference_locus_tag": ref_tag,
        "reference_record": ref_record,
        "reference_location": ref_location,
        "reference_base": ref_seq[position - 1],
        "reference_codon": ref_codon,
        "reference_amino_acid": translate(ref_codon),
        "derivative_accession": alt_acc,
        "derivative_locus_tag": alt_tag,
        "derivative_record": alt_record,
        "derivative_location": alt_location,
        "derivative_base": alt_seq[position - 1],
        "derivative_codon": alt_codon,
        "derivative_amino_acid": translate(alt_codon),
        "reference_cds_length": len(ref_seq),
        "derivative_cds_length": len(alt_seq),
        "full_cds_mismatch_count": len(mismatches),
        "mismatch_positions": ",".join(map(str, mismatches)),
        "equal_cds_lengths": same_length,
        "expected_single_mismatch": one_mismatch,
        "expected_codons_match": codons_match,
        "stop_gain_confirmed": stop_gain,
        "validation_status": "PASS" if passed else "REVIEW",
    }


def main():
    results = [validate_variant(variant) for variant in VARIANTS]

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open("w", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(results)

    print("Candidate stop-gain validation")
    print("=" * 38)

    for row in results:
        print(
            f"{row['gene']} CDS position {row['cds_position']}: "
            f"{row['reference_codon']} -> {row['derivative_codon']} | "
            f"CDS mismatches={row['full_cds_mismatch_count']} | "
            f"{row['validation_status']}"
        )

    passed = sum(row["validation_status"] == "PASS" for row in results)

    print(f"\nVariants checked: {len(results)}")
    print(f"PASS: {passed}")
    print(f"REVIEW: {len(results) - passed}")
    print(f"Detailed results: {OUTPUT.relative_to(ROOT)}")
    print(
        "\nNote: sequence validation does not establish that a variant "
        "causes nitrofurantoin resistance."
    )


if __name__ == "__main__":
    main()
