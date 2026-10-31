#!/usr/bin/env python3

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ORIGINAL = ROOT / "data/metadata/ecoli_all_candidates_review.csv"
NCBI_REPORT = ROOT / "results/metadata_audit/ncbi_assembly_report.jsonl"
OUTPUT = ROOT / "results/metadata_audit/ncbi_candidate_metadata_audit.csv"

MISSING = {"", "missing", "not applicable", "na", "n/a",
           "none", "unknown", "not provided"}

FIELDS = [
    "Accession", "Strain_original", "BioProject_original",
    "NCBI_study_title", "Assembly_level", "Assembly_status",
    "Assembly_method", "Annotation_pipeline", "Annotation_release_date",
    "Protein_coding_genes", "Collection_date_original",
    "Collection_date_NCBI", "Isolation_source_original",
    "Isolation_source_NCBI", "Geographic_location_original",
    "Geographic_location_NCBI", "Host_NCBI", "Serotype_original",
    "Phenotype_original", "NCBI_record_found"
]


def clean(value):
    value = "" if value is None else str(value).strip()
    return "" if value.lower() in MISSING else value


def main():
    with ORIGINAL.open(newline="", encoding="utf-8-sig") as file:
        original = {
            row["Accession"].strip(): row
            for row in csv.DictReader(file) if row.get("Accession")
        }

    with NCBI_REPORT.open(encoding="utf-8") as file:
        records = [json.loads(line) for line in file if line.strip()]

    ncbi = {r.get("accession", "").strip(): r for r in records}
    rows = []

    for accession in sorted(original.keys() | ncbi.keys()):
        old = original.get(accession, {})
        record = ncbi.get(accession)
        result = dict.fromkeys(FIELDS, "")
        result.update({
            "Accession": accession,
            "Strain_original": clean(old.get("Strain")),
            "BioProject_original": clean(old.get("BioProject")),
            "Collection_date_original": clean(old.get("Collection_date")),
            "Isolation_source_original": clean(old.get("Isolation_source")),
            "Geographic_location_original": clean(old.get("Geographic_location")),
            "Serotype_original": clean(old.get("Serotype")),
            "Phenotype_original": clean(old.get("Phenotype")),
            "NCBI_record_found": "yes" if record else "no"
        })

        if record:
            assembly = record.get("assembly_info", {})
            biosample = assembly.get("biosample", {})
            annotation = record.get("annotation_info", {})
            attributes = {
                item.get("name", "").strip().lower(): clean(item.get("value"))
                for item in biosample.get("attributes", [])
                if item.get("name") and clean(item.get("value"))
            }

            titles = dict.fromkeys(
                clean(project.get("title"))
                for entry in assembly.get("bioproject_lineage", [])
                for project in entry.get("bioprojects", [])
                if clean(project.get("title"))
            )

            result.update({
                "NCBI_study_title": "; ".join(titles),
                "Assembly_level": clean(assembly.get("assembly_level")),
                "Assembly_status": clean(assembly.get("assembly_status")),
                "Assembly_method": clean(assembly.get("assembly_method")),
                "Annotation_pipeline": clean(
                    annotation.get("pipeline") or annotation.get("provider")
                ),
                "Annotation_release_date": clean(annotation.get("release_date")),
                "Protein_coding_genes": annotation.get("stats", {})
                    .get("gene_counts", {}).get("protein_coding", ""),
                "Collection_date_NCBI": attributes.get("collection_date", ""),
                "Isolation_source_NCBI": attributes.get("isolation_source", ""),
                "Geographic_location_NCBI": (
                    attributes.get("geo_loc_name")
                    or attributes.get("geographic_location", "")
                ),
                "Host_NCBI": attributes.get("host", "")
            })

            if not result["Strain_original"]:
                result["Strain_original"] = (
                    attributes.get("strain")
                    or biosample.get("description", {}).get("organism", "")
                )

        rows.append(result)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Original records: {len(original)}")
    print(f"NCBI records: {len(records)}")
    print(f"Audit rows: {len(rows)}")
    print(f"NCBI matches: {sum(r['NCBI_record_found'] == 'yes' for r in rows)}")
    print(f"Output: {OUTPUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
