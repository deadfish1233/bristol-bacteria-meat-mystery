# Bristol Bacteria Meat Mystery

## Project Overview

## Research Objectives

## Repository Structure

## Input Data

## Software and Dependencies

## Analysis Pipeline
### Step 1 — Data Preparation

**Objective:** Organise bacterial DNA sequences into a single working directory while preserving their original identifiers and food outlet information.

**Input:** 100 DNA FASTA files distributed across eight food outlet directories in `data/raw/sequences_by_outlet/`.

**Script:** `scripts/01_prepare_data.sh`

**Software:** Bash (macOS) version 3.2.57(1)-release (arm64-apple-darwin24).

**Course reference:** Week 1 and Week 2 Bash practicals, particularly `catFASTA.sh`.

**Method:** Nested loops were used to iterate through outlet directories and individual FASTA files. The `sed` command added the corresponding outlet name to each FASTA header while preserving the original sequence identifier and nucleotide sequence. Processed files were then combined using `cat`.

**Usage:** Run the following command from the project root directory:

`bash scripts/01_prepare_data.sh`

**Outputs:**
- `data/processed/` — 100 individual FASTA files with outlet-labelled headers.
- `data/processed/combined/all_sequences.fasta` — Combined FASTA file containing all 100 DNA sequences.

**Header format:** `>outlet_XX_seqXXX`

**Validation:** Input files were checked for valid header structure and non-empty sequences. Processed sequences were compared with their original nucleotide sequences to confirm that no sequence content had changed. Dataset counts and sequence identifiers were also checked.

**Results:** All 100 sequences from eight food outlets were successfully processed. The combined FASTA file contained 100 sequence records with unique identifiers. The script completed with an exit status of 0.

**Methodological rationale:** Bash was selected for efficient batch processing of FASTA files. Adding outlet identifiers preserves sample provenance, enabling subsequent comparisons between sequence clusters and food outlets. Separating raw and processed files protects the original dataset and improves reproducibility.

**Limitations:** The supplied sequences had already been quality-trimmed. Original per-base sequencing quality scores were not available in the FASTA files.

**Next step:** DNA sequence alignment, pairwise distance calculation and clustering in R.

## Reproduction Instructions

## Manual Analysis Steps

## Methodological Reflection

## References and Acknowledgements

## AI Usage