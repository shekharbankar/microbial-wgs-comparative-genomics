#!/usr/bin/env python3

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "data/metadata/nitrofurantoin_six_genome_manifest.tsv"
ANNOTATIONS = ROOT / "data/processed/annotations/ncbi_dataset/data"
OUTPUT = ROOT / "results/analysis/nitrofurantoin_gene_annotation_status.tsv"

TARGETS = {"nfsA", "nfsB"}
FIELDS = [
    "assembly_accession", "sample_name", "strain", "condition",
    "nitrofurantoin_MIC_ug_per_mL", "gene", "annotation_status",
    "start", "end", "strand", "locus_tag", "gff_feature_type"
]


def main():
    with MANIFEST.open(newline="", encoding="utf-8") as file:
        samples = list(csv.DictReader(file, delimiter="\t"))

    rows = []

    for sample in samples:
        accession = sample["assembly_accession"]
        gff = ANNOTATIONS / accession / "genomic.gff"

        if not gff.is_file():
            raise FileNotFoundError(gff)

        found = set()

        with gff.open(encoding="utf-8") as file:
            for line in file:
                if not line.strip() or line.startswith("#"):
                    continue

                fields = line.rstrip("\n").split("\t")

                if len(fields) != 9 or fields[2] not in {"gene", "pseudogene"}:
                    continue

                attrs = dict(
                    item.split("=", 1)
                    for item in fields[8].split(";") if "=" in item
                )
                gene = attrs.get("gene") or attrs.get("Name")

                if gene not in TARGETS:
                    continue

                if gene in found:
                    raise ValueError(f"Duplicate {gene} entry: {accession}")

                found.add(gene)
                pseudo = (
                    fields[2] == "pseudogene"
                    or attrs.get("pseudo", "").lower() == "true"
                    or attrs.get("gene_biotype") == "pseudogene"
                )

                if pseudo:
                    status = "pseudogene_annotated"
                elif attrs.get("gene_biotype") == "protein_coding":
                    status = "protein_coding_annotated"
                else:
                    status = "other_or_uncertain_annotation"

                rows.append({
                    "assembly_accession": accession,
                    "sample_name": sample["sample_name"],
                    "strain": sample["strain"],
                    "condition": sample["condition"],
                    "nitrofurantoin_MIC_ug_per_mL":
                        sample["nitrofurantoin_MIC_ug_per_mL"],
                    "gene": gene,
                    "annotation_status": status,
                    "start": fields[3],
                    "end": fields[4],
                    "strand": fields[6],
                    "locus_tag": attrs.get("locus_tag", ""),
                    "gff_feature_type": fields[2],
                })

        missing = TARGETS - found
        if missing:
            raise ValueError(f"{accession}: missing genes {sorted(missing)}")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(
            file, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Genomes analysed: {len(samples)}")
    print(f"Gene records: {len(rows)}")
    print(f"Output: {OUTPUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
