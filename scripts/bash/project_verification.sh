#!/usr/bin/env bash
set -Eeuo pipefail

ROOT="$(git rev-parse --show-toplevel)"
cd "$ROOT"

STAMP="$(date +%Y%m%d_%H%M%S)"
OUT="results/verification/project_verification_${STAMP}"

mkdir -p "$OUT"
exec > >(tee "$OUT/verification.log") 2>&1

ERRORS=0

echo "Project: $ROOT"
echo "Commit: $(git rev-parse --short HEAD)"
echo "Date: $(date)"

echo
echo "========== 1. SOFTWARE VERSIONS =========="

python --version
python -c 'import Bio; print("Biopython:", Bio.__version__)'
mafft --version
seqkit version

echo
echo "========== 2. REQUIRED FILES =========="

required=(
    README.md
    environment.yml
    scripts/python
    data/metadata/nitrofurantoin_six_genome_manifest.tsv
    results/qc/six_genome_qc.tsv
    results/analysis/validated_stop_gain_variants.tsv
    results/analysis/phenotype_variant_evidence.tsv
)

for item in "${required[@]}"; do
    if [[ -e "$item" ]]; then
        echo "PASS: $item"
    else
        echo "FAIL: $item"
        ERRORS=$((ERRORS + 1))
    fi
done

echo
echo "========== 3. PYTHON AND TABLE VALIDATION =========="

python - "$ROOT" <<'PY'
import ast
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])
errors = []

scripts = sorted((root / "scripts/python").glob("*.py"))

for path in scripts:
    try:
        ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    except Exception as exc:
        errors.append(f"Python syntax: {path.name}: {exc}")

print("Python scripts checked:", len(scripts))

tables = [
    "results/qc/six_genome_qc.tsv",
    "results/analysis/validated_stop_gain_variants.tsv",
    "results/analysis/variant_biological_interpretation.tsv",
    "results/analysis/phenotype_variant_evidence.tsv",
    "results/analysis/final_variant_summary.tsv",
    "results/analysis/stop_gain_genomic_coordinates.tsv",
]

for name in tables:
    path = root / name

    if not path.is_file() or path.stat().st_size == 0:
        errors.append(f"Missing or empty table: {name}")
        continue

    try:
        with path.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))

        if not rows:
            errors.append(f"No rows: {name}")
            continue

        width = len(rows[0])

        if len(set(rows[0])) != width:
            errors.append(f"Duplicate column names: {name}")

        for line, row in enumerate(rows[1:], start=2):
            if len(row) != width:
                errors.append(f"Column mismatch: {name}, line {line}")

        print(f"PASS: {name} | {len(rows)-1} records | {width} columns")

    except Exception as exc:
        errors.append(f"Could not read {name}: {exc}")

variant_path = root / "results/analysis/validated_stop_gain_variants.tsv"

if variant_path.exists():
    with variant_path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    expected = {
        ("nfsA", "298", "CAG", "TAG"),
        ("nfsA", "58", "GAA", "TAA"),
        ("nfsB", "169", "AAA", "TAA"),
    }

    observed = {
        (r.get("gene"), r.get("cds_position"),
         r.get("reference_codon"), r.get("derivative_codon"))
        for r in rows
    }

    if observed != expected:
        errors.append("Expected candidate variant set does not match.")

    for row in rows:
        if row.get("validation_status") != "PASS":
            errors.append(
                f"Variant review required: {row.get('gene')} "
                f"CDS {row.get('cds_position')}"
            )

    print("Expected candidate variants:", len(observed))

if errors:
    print("\nVALIDATION ISSUES:")
    for error in errors:
        print("FAIL:", error)
    sys.exit(1)

print("\nPASS: Python syntax, TSV structure and candidate checks.")
PY

if [[ $? -ne 0 ]]; then
    ERRORS=$((ERRORS + 1))
fi

echo
echo "========== 4. FASTA QUALITY AUDIT =========="

python - "$OUT" <<'PY'
import csv
import sys
from pathlib import Path
from Bio import SeqIO

out = Path(sys.argv[1])
roots = [
    Path("data/raw/ecoli/nitrofurantoin_six_genomes"),
    Path("data/processed/annotations"),
]

rows = []

for root in roots:
    if not root.exists():
        continue

    for path in sorted(root.rglob("*.fna")):
        if "cds_from_genomic" in path.name:
            continue

        records = list(SeqIO.parse(str(path), "fasta"))

        if not records:
            print("FAIL: no FASTA records:", path)
            continue

        total = sum(len(r.seq) for r in records)
        gc = sum(
            str(r.seq).upper().count("G") +
            str(r.seq).upper().count("C")
            for r in records
        )
        ns = sum(str(r.seq).upper().count("N") for r in records)
        invalid = sum(
            sum(c not in "ACGTN" for c in str(r.seq).upper())
            for r in records
        )

        rows.append({
            "file": str(path),
            "records": len(records),
            "total_length_bp": total,
            "GC_percent": round(100 * gc / total, 4) if total else 0,
            "N_bases": ns,
            "other_non_ACGTN_bases": invalid,
        })

        print(
            f"{path.name}: records={len(records)}, "
            f"bases={total}, N={ns}, invalid={invalid}"
        )

with (out / "fasta_quality_audit.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "file", "records", "total_length_bp",
            "GC_percent", "N_bases", "other_non_ACGTN_bases"
        ],
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)

print("FASTA files audited:", len(rows))
PY

echo
echo "========== 5. ALIGNMENT CHECK =========="

python - <<'PY'
from pathlib import Path
from Bio import AlignIO

directory = Path("results/analysis/alignments")
files = sorted(directory.glob("*aligned.fasta")) if directory.exists() else []

if not files:
    print("WARNING: No *aligned.fasta files found.")

for path in files:
    if path.stat().st_size == 0:
        raise SystemExit(f"FAIL: empty alignment: {path}")

    alignment = AlignIO.read(str(path), "fasta")

    print(
        f"PASS: {path.name} | {len(alignment)} sequences | "
        f"{alignment.get_alignment_length()} positions"
    )
PY

echo
echo "========== 6. PHENOTYPE EVIDENCE =========="

python - <<'PY'
import csv
from pathlib import Path

path = Path("results/analysis/phenotype_variant_evidence.tsv")

with path.open(encoding="utf-8-sig", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

print("Phenotype evidence records:", len(rows))

for row in rows:
    print(
        row.get("strain"), "|", row.get("gene"),
        "| aerobic:", row.get("reported_aerobic_mic_ug_ml"),
        "| anaerobic:", row.get("reported_anaerobic_mic_ug_ml"),
        "| DOI:", row.get("doi")
    )

print("MIC values are published evidence, not project measurements.")
PY

echo
echo "========== 7. METADATA AND ALIGNMENT FILES =========="

find data/metadata -maxdepth 2 -type f -print 2>/dev/null | sort

echo
find results/analysis/alignments -maxdepth 1 -type f \
    -printf '%f | %s bytes\n' 2>/dev/null | sort || true

echo
echo "========== 8. FINAL GIT CHECK =========="

git diff --check
git status --short

echo
echo "========== VERIFICATION SUMMARY =========="

if [[ "$ERRORS" -gt 0 ]]; then
    echo "Verification issues: $ERRORS"
    echo "Review the log: $OUT/verification.log"
    exit 1
fi

echo "Technical checks completed."
echo "Audit directory: $OUT"
echo "Log: $OUT/verification.log"
echo "Note: technical checks do not establish biological causation."
