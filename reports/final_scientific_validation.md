# Final Scientific Validation Report

## Project

Comparative whole-genome analysis of selected Escherichia coli
isolates, focusing on nfsA and nfsB sequence variants associated
with nitrofurantoin susceptibility.

## Candidate variants

| Gene | CDS position (1-based) | Reference codon | Derivative codon | Predicted protein change |
|---|---:|---|---|---|
| nfsA | 298 | CAG | TAG | Q100* |
| nfsA | 58 | GAA | TAA | E20* |
| nfsB | 169 | AAA | TAA | K57* |

These are candidate premature-stop variants identified through
coding-sequence comparisons. The validation tables record the
nucleotide and codon checks performed against the annotated CDSs.

## Biological interpretation

The observed codon changes are consistent with predicted premature
translation termination in NfsA or NfsB.

Sequence validation alone does not demonstrate loss of enzyme
activity or establish that an individual variant causes resistance.
The nfsA and nfsB candidates found in the same derivative must not
be interpreted as having independently established effects.

## Phenotype evidence

MIC values in the phenotype evidence table are recorded as published
measurements, not as measurements produced by this computational
project. Their exact values, strain labels, assay conditions and
citation must be checked against the original publication before
submission.

## Quality control and reproducibility

The workflow checks include software versions, input-file presence,
annotated-CDS variant validation, genomic-coordinate mapping,
Python syntax and TSV structure.

A successful technical check does not by itself establish full
reproducibility. Full reproduction requires running the documented
workflow from the original inputs and checking the regenerated
outputs against the reported results.

## Key files

- `results/analysis/validated_stop_gain_variants.tsv`
- `results/analysis/stop_gain_genomic_coordinates.tsv`
- `results/analysis/codon_effect_summary.tsv`
- `results/analysis/phenotype_variant_evidence.tsv`
- `results/analysis/final_variant_summary.tsv`
- `results/qc/six_genome_qc.tsv`
- `results/analysis/alignments/`

## Limitations

This project uses public genome assemblies and published phenotype
measurements. It does not include experimental validation of enzyme
activity or direct measurement of antimicrobial susceptibility.

The reported variants should therefore be treated as sequence-supported
candidates, not experimentally proven causes of resistance.
