# Reproducibility Guide

## 1. Requirements

The project uses:

- Python 3.11
- Biopython 1.88
- MAFFT 7.525
- SeqKit 2.14.0
- Conda or Miniforge

## 2. Environment Setup

Create the project environment:

    conda env create -f environment.yml

Activate it:

    conda activate microbial-wgs-comparative-genomics

If using an existing environment with the verified dependencies:

    conda activate ngs

Check software versions:

    python --version
    mafft --version
    seqkit version

## 3. Input Data

The analysis uses six public E. coli genome assemblies.

Assembly accessions and sample information:

    data/metadata/nitrofurantoin_six_genome_manifest.tsv

Genome FASTA and GenBank annotation files are stored under:

    data/raw/

Check that the required input files are available before running
the analysis.

## 4. Complete Analysis Workflow

From the repository root, run:

    bash scripts/bash/complete_project_finalization.sh

This workflow performs the main project analysis, including:

- Genome and sequence validation
- Gene sequence extraction
- Candidate variant validation
- Genomic coordinate mapping
- Codon-effect analysis
- Multiple-sequence alignment
- Scientific validation report generation

The workflow uses the existing project data and scripts.

## 5. Technical Verification

After finalization, run:

    bash scripts/bash/project_verification.sh

This checks:

- Required project files
- Python script syntax
- Genome FASTA integrity
- Analysis tables
- Candidate variant records
- Genomic coordinate results
- Pairwise and global alignments

Verification logs are saved under:

    results/verification/

## 6. Important Analysis Outputs

Genome quality control:

    results/qc/six_genome_qc.tsv

Extracted gene sequences:

    results/analysis/nfsA_sequences.fasta
    results/analysis/nfsB_sequences.fasta

Candidate variant validation:

    results/analysis/validated_stop_gain_variants.tsv

Genomic coordinate mapping:

    results/analysis/stop_gain_genomic_coordinates.tsv

Codon analysis:

    results/analysis/aligned_codon_variant_details.tsv
    results/analysis/aligned_codon_comparison_summary.tsv
    results/analysis/codon_effect_summary.tsv

Phenotype evidence:

    results/analysis/phenotype_variant_evidence.tsv

## 7. Reproducibility Notes

The analysis uses public genome assemblies and published phenotype
information.

MIC values are literature-derived values, not measurements generated
by this project.

Software versions, input accessions and analysis outputs should be
recorded when reproducing the workflow.

Technical verification confirms that the defined computational
checks pass. It does not establish biological causation.

The candidate stop-gain variants require functional experiments
to confirm their individual contributions to nitrofurantoin
resistance.
