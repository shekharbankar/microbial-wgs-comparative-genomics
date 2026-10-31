import csv
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

INPUT = Path("results/analysis/nitrofurantoin_nfsA_nfsB_sequences.fasta")
OUTPUT = Path("results/analysis/codon_effect_summary.tsv")

COMPARISONS = [
    ("GCF_000597845.1", "C1-ST540-P", "GCF_000599625.1", "ST540a"),
    ("GCF_000597845.1", "C1-ST540-P", "GCF_000599645.1", "ST540an"),
    ("GCF_000599665.1", "ST2747-Parental", "GCF_000599685.1", "ST2747a"),
    ("GCF_000599665.1", "ST2747-Parental", "GCF_000599705.1", "ST2747an"),
]

FIELDS = [
    "comparison", "gene", "status", "cds_position_1based",
    "reference_codon", "alternate_codon",
    "reference_aa", "alternate_aa", "effect",
]

records = {}
for record in SeqIO.parse(INPUT, "fasta"):
    parts = record.id.split("|")
    if len(parts) >= 3:
        records[tuple(parts[:3])] = str(record.seq).upper()

rows = []

for ref_acc, ref_name, alt_acc, alt_name in COMPARISONS:
    comparison = f"{ref_name}_vs_{alt_name}"

    for gene in ("nfsA", "nfsB"):
        ref = records.get((ref_acc, ref_name, gene))
        alt = records.get((alt_acc, alt_name, gene))

        base_row = {
            "comparison": comparison,
            "gene": gene,
            "status": "OK_CDS_COORDINATES",
            "cds_position_1based": "",
            "reference_codon": "",
            "alternate_codon": "",
            "reference_aa": "",
            "alternate_aa": "",
            "effect": "",
        }

        if ref is None or alt is None:
            base_row["status"] = "SEQUENCE_NOT_FOUND"
            rows.append(base_row)
            continue

        if len(ref) != len(alt):
            base_row["status"] = "LENGTH_DIFFERENCE_REQUIRES_ALIGNMENT"
            rows.append(base_row)
            continue

        found_variant = False

        for i, (ref_base, alt_base) in enumerate(zip(ref, alt)):
            if ref_base == alt_base:
                continue

            found_variant = True
            start = (i // 3) * 3
            ref_codon = ref[start:start + 3]
            alt_codon = alt[start:start + 3]

            if len(ref_codon) != 3 or len(alt_codon) != 3:
                ref_aa = alt_aa = ""
                effect = "INCOMPLETE_CODON"
            else:
                ref_aa = str(Seq(ref_codon).translate())
                alt_aa = str(Seq(alt_codon).translate())

                if alt_aa == "*" and ref_aa != "*":
                    effect = "STOP_GAINED"
                elif ref_aa == alt_aa:
                    effect = "SYNONYMOUS"
                else:
                    effect = "AMINO_ACID_CHANGE"

            rows.append({
                **base_row,
                "cds_position_1based": i + 1,
                "reference_codon": ref_codon,
                "alternate_codon": alt_codon,
                "reference_aa": ref_aa,
                "alternate_aa": alt_aa,
                "effect": effect,
            })

        if not found_variant:
            rows.append(base_row)

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

with OUTPUT.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=FIELDS,
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)

print(f"Comparisons configured: {len(COMPARISONS) * 2}")
print(f"Rows written: {len(rows)}")
print(f"Variant rows: {sum(bool(row['effect']) for row in rows)}")
print(f"Saved to: {OUTPUT}")
print("Note: unequal-length sequences require alignment-aware analysis.")
