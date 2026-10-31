import csv
from pathlib import Path

from Bio import SeqIO

ALIGNMENTS = Path("results/analysis/alignments")
OUTPUT = Path("results/analysis")

files = sorted(
    path for path in ALIGNMENTS.glob("*_aligned.fasta")
    if path.name.startswith(("ST540_parental_vs_", "ST2747_parental_vs_"))
)

if len(files) != 8:
    raise SystemExit(f"Expected 8 alignments, found {len(files)}")

summary = []
details = []

for path in files:
    records = list(SeqIO.parse(path, "fasta"))

    if len(records) != 2:
        raise ValueError(f"{path}: expected 2 sequences, found {len(records)}")

    parental, derivative = [str(record.seq).upper() for record in records]

    if len(parental) != len(derivative):
        raise ValueError(f"{path}: aligned lengths do not match")

    compared = mismatches = gaps = 0

    for position, (ref, alt) in enumerate(zip(parental, derivative), 1):
        if "-" in (ref, alt):
            gaps += 1
        else:
            compared += 1
            if ref != alt:
                mismatches += 1
                details.append({
                    "comparison": path.stem,
                    "alignment_position": position,
                    "parental_base": ref,
                    "derivative_base": alt,
                    "change": f"{ref}>{alt}",
                })

    identity = round((compared - mismatches) / compared * 100, 3) if compared else None

    summary.append({
        "comparison": path.stem,
        "parental_record": records[0].id,
        "derivative_record": records[1].id,
        "alignment_length_bp": len(parental),
        "comparable_positions": compared,
        "nucleotide_mismatches": mismatches,
        "gap_columns": gaps,
        "identity_percent_among_comparable_positions": identity,
    })


def write_tsv(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


OUTPUT.mkdir(parents=True, exist_ok=True)

write_tsv(
    OUTPUT / "pairwise_alignment_summary.tsv",
    summary,
    list(summary[0].keys()),
)

write_tsv(
    OUTPUT / "pairwise_mismatch_details.tsv",
    details,
    ["comparison", "alignment_position", "parental_base",
     "derivative_base", "change"],
)

print("Pairwise comparisons summarized:", len(summary))
print("Total nucleotide mismatches:", len(details))
print("Summary saved to:", OUTPUT / "pairwise_alignment_summary.tsv")
print("Mismatch details saved to:", OUTPUT / "pairwise_mismatch_details.tsv")
