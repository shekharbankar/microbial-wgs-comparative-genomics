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
    {
        "reference_accession": "GCF_000597845.1",
        "reference_locus_tag": "BU34_RS01915",
        "derivative_accession": "GCF_000599645.1",
        "derivative_locus_tag": "CF61_RS25690",
        "gene": "nfsA",
        "cds_position": 298,
        "expected_reference_codon": "CAG",
        "expected_derivative_codon": "TAG",
    },
    {
        "reference_accession": "GCF_000599665.1",
        "reference_locus_tag": "CF58_RS07610",
        "derivative_accession": "GCF_000599685.1",
        "derivative_locus_tag": "CF59_RS07610",
        "gene": "nfsA",
        "cds_position": 58,
        "expected_reference_codon": "GAA",
        "expected_derivative_codon": "TAA",
    },
    {
        "reference_accession": "GCF_000599665.1",
        "reference_locus_tag": "CF58_RS06210",
        "derivative_accession": "GCF_000599685.1",
        "derivative_locus_tag": "CF59_RS06250",
        "gene": "nfsB",
        "cds_position": 169,
        "expected_reference_codon": "AAA",
        "expected_derivative_codon": "TAA",
    },
]


def get_cds(accession, locus_tag):
    gbff = ANNOTATIONS / accession / "genomic.gbff"

    if not gbff.is_file():
        raise FileNotFoundError(f"GenBank file missing: {gbff}")

    for record in SeqIO.parse(gbff, "genbank"):
        for feature in record.features:
            if (
                feature.type == "CDS"
                and locus_tag in feature.qualifiers.get("locus_tag", [])
            ):
                return (
                    str(feature.extract(record.seq)).upper(),
                    record.id,
                    str(feature.location),
                )

    raise ValueError(f"CDS not found: {accession}, {locus_tag}")


def translate_codon(codon):
    if len(codon) != 3:
        return "INVALID"
    return str(Seq(codon).translate())


def validate_variant(variant):
    ref_seq, ref_record, ref_location = get_cds(
        variant["reference_accession"], variant["reference_locus_tag"]
    )
    alt_seq, alt_record, alt_location = get_cds(
        variant["derivative_accession"], variant["derivative_locus_tag"]
    )

    position = variant["cds_position"]
    start = ((position - 1) // 3) * 3

    if (
        position < 1
        or start + 3 > len(ref_seq)
        or start + 3 > len(alt_seq)
    ):
        raise ValueError(
            f"Complete codon at CDS position {position} is outside a "
            f"sequence for {variant['gene']}"
        )

    ref_codon = ref_seq[start:start + 3]
    alt_codon = alt_seq[start:start + 3]

    mismatches = [
        i + 1
        for i, (ref, alt) in enumerate(zip(ref_seq, alt_seq))
        if ref != alt
    ]

    same_length = len(ref_seq) == len(alt_seq)
    one_mismatch = mismatches == [position]
    codons_match = (
        ref_codon == variant["expected_reference_codon"]
        and alt_codon == variant["expected_derivative_codon"]
    )
    stop_gain = (
        translate_codon(ref_codon) != "*"
        and translate_codon(alt_codon) == "*"
    )

    passed = same_length and one_mismatch and codons_match and stop_gain

    return {
        "gene": variant["gene"],
        "cds_position": position,
        "reference_accession": variant["reference_accession"],
        "reference_locus_tag": variant["reference_locus_tag"],
        "reference_record": ref_record,
        "reference_location": ref_location,
        "reference_base": ref_seq[position - 1],
        "reference_codon": ref_codon,
        "reference_amino_acid": translate_codon(ref_codon),
        "derivative_accession": variant["derivative_accession"],
        "derivative_locus_tag": variant["derivative_locus_tag"],
        "derivative_record": alt_record,
        "derivative_location": alt_location,
        "derivative_base": alt_seq[position - 1],
        "derivative_codon": alt_codon,
        "derivative_amino_acid": translate_codon(alt_codon),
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

    with OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(results[0]),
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
