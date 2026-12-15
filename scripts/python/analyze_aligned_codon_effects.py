import csv
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


ALIGNMENT_DIR = Path("results/analysis/alignments")
OUTPUT_DIR = Path("results/analysis")

COMPARISONS = [
    ("GCF_000597845.1", "C1-ST540-P", "GCF_000599625.1", "ST540a"),
    ("GCF_000597845.1", "C1-ST540-P", "GCF_000599645.1", "ST540an"),
    ("GCF_000599665.1", "ST2747-Parental", "GCF_000599685.1", "ST2747a"),
    ("GCF_000599665.1", "ST2747-Parental", "GCF_000599705.1", "ST2747an"),
]

VARIANT_FIELDS = [
    "comparison", "gene", "alignment_position_1based",
    "reference_cds_position_1based", "derivative_cds_position_1based",
    "reference_base", "derivative_base", "reference_codon",
    "derivative_codon", "reference_aa", "derivative_aa", "effect", "note",
]

SUMMARY_FIELDS = [
    "comparison", "gene", "status",
    "nucleotide_mismatches", "gap_columns", "interpretation",
]


def read_alignment(file_path):
    records = {}

    for record in SeqIO.parse(file_path, "fasta"):
        parts = record.id.split("|")
        if len(parts) < 4:
            continue

        metadata = {}
        for item in parts[4:]:
            if "=" in item:
                key, value = item.split("=", 1)
                metadata[key] = value

        records[tuple(parts[:3])] = {
            "sequence": str(record.seq).upper(),
            "pseudo": metadata.get("pseudo", "unknown").lower(),
            "partial": metadata.get("partial", "unknown").lower(),
        }

    return records


def translate_codon(sequence, position):
    start = ((position - 1) // 3) * 3
    codon = sequence[start:start + 3]

    if len(codon) != 3 or any(base not in "ACGT" for base in codon):
        return codon, ""

    return codon, str(Seq(codon).translate())


def write_tsv(file_path, rows, fields):
    with file_path.open("w", newline="") as output:
        writer = csv.DictWriter(
            output, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    variant_rows = []
    summary_rows = []

    for gene in ["nfsA", "nfsB"]:
        file_path = ALIGNMENT_DIR / f"{gene}_aligned.fasta"
        if not file_path.is_file():
            raise FileNotFoundError(f"Alignment not found: {file_path}")

        records = read_alignment(file_path)

        for ref_acc, ref_name, alt_acc, alt_name in COMPARISONS:
            comparison = f"{ref_name}_vs_{alt_name}"
            ref = records.get((ref_acc, ref_name, gene))
            alt = records.get((alt_acc, alt_name, gene))

            if ref is None or alt is None:
                summary_rows.append({
                    "comparison": comparison, "gene": gene,
                    "status": "SEQUENCE_NOT_FOUND",
                    "nucleotide_mismatches": "", "gap_columns": "",
                    "interpretation": "Sequence missing from alignment",
                })
                continue

            ref_aligned = ref["sequence"]
            alt_aligned = alt["sequence"]

            if len(ref_aligned) != len(alt_aligned):
                summary_rows.append({
                    "comparison": comparison, "gene": gene,
                    "status": "ALIGNMENT_LENGTH_MISMATCH",
                    "nucleotide_mismatches": "", "gap_columns": "",
                    "interpretation": "Alignment requires review",
                })
                continue

            ref_seq = ref_aligned.replace("-", "")
            alt_seq = alt_aligned.replace("-", "")

            gap_columns = 0
            for a, b in zip(ref_aligned, alt_aligned):
                if a != b and (a == "-" or b == "-"):
                    gap_columns += 1

            pseudogene = ref["pseudo"] == "true" or alt["pseudo"] == "true"
            partial = (
                ref["partial"] != "not_marked"
                or alt["partial"] != "not_marked"
            )

            ref_pos = alt_pos = mismatch_count = 0

            for column, (a, b) in enumerate(
                zip(ref_aligned, alt_aligned), start=1
            ):
                if a != "-":
                    ref_pos += 1
                if b != "-":
                    alt_pos += 1

                if a == "-" or b == "-" or a == b:
                    continue
                if a not in "ACGT" or b not in "ACGT":
                    continue

                mismatch_count += 1
                ref_codon = alt_codon = ref_aa = alt_aa = ""

                if gap_columns == 0:
                    ref_codon, ref_aa = translate_codon(ref_seq, ref_pos)
                    alt_codon, alt_aa = translate_codon(alt_seq, alt_pos)

                effect = "CODON_REQUIRES_REVIEW"
                note = []

                if gap_columns:
                    effect = "NOT_INTERPRETED_ALIGNMENT_GAPS"
                    note.append("Alignment gaps require codon review")
                elif pseudogene:
                    effect = "NOT_INTERPRETED_PSEUDOGENE"
                    note.append("Pseudogene annotation present")
                elif partial:
                    effect = "NOT_INTERPRETED_PARTIAL_CDS"
                    note.append("Partial or uncertain CDS annotation")
                elif ref_aa and alt_aa:
                    if ref_aa == alt_aa:
                        effect = "SYNONYMOUS"
                    elif ref_aa != "*" and alt_aa == "*":
                        effect = "STOP_GAINED_CANDIDATE"
                        note.append(
                            "Sequence-level candidate; functional effect not confirmed"
                        )
                    elif ref_aa == "*" and alt_aa != "*":
                        effect = "STOP_LOST"
                    else:
                        effect = "AMINO_ACID_CHANGE"

                if pseudogene and partial:
                    note.append("Partial CDS annotation also present")

                variant_rows.append({
                    "comparison": comparison, "gene": gene,
                    "alignment_position_1based": column,
                    "reference_cds_position_1based": ref_pos,
                    "derivative_cds_position_1based": alt_pos,
                    "reference_base": a, "derivative_base": b,
                    "reference_codon": ref_codon,
                    "derivative_codon": alt_codon,
                    "reference_aa": ref_aa, "derivative_aa": alt_aa,
                    "effect": effect, "note": "; ".join(note),
                })

            if gap_columns:
                status = "REVIEW_ALIGNMENT_GAPS"
            elif pseudogene:
                status = "REVIEW_PSEUDOGENE_ANNOTATION"
            elif partial:
                status = "REVIEW_PARTIAL_OR_UNKNOWN_CDS"
            else:
                status = "OK"

            interpretation = (
                "Sequence differences; functional effects not established"
                if pseudogene or partial
                else "Coding effects predicted from annotated CDS"
            )

            summary_rows.append({
                "comparison": comparison, "gene": gene, "status": status,
                "nucleotide_mismatches": mismatch_count,
                "gap_columns": gap_columns,
                "interpretation": interpretation,
            })

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    write_tsv(
        OUTPUT_DIR / "aligned_codon_variant_details.tsv",
        variant_rows, VARIANT_FIELDS,
    )
    write_tsv(
        OUTPUT_DIR / "aligned_codon_comparison_summary.tsv",
        summary_rows, SUMMARY_FIELDS,
    )

    candidates = sum(
        row["effect"] == "STOP_GAINED_CANDIDATE" for row in variant_rows
    )

    print("Comparisons completed:", len(summary_rows))
    print("Nucleotide differences:", len(variant_rows))
    print("Stop-gain candidates:", candidates)
    print("Analysis completed.")


if __name__ == "__main__":
    main()
