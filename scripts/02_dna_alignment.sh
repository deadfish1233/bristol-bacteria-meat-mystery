#!/bin/bash

# Step 2.0 - DNA Multiple Sequence Alignment

# Purpose: Align nucleotide sequences using MAFFT.

# Course reference:
# Week 1 - Bash Essentials
# Week 2 - Bash Scripting
# Week 3 - Multiple Sequence Alignment
# Week 5 - Sequence Distance Analysis

# Software: MAFFT

# Usage:
# bash scripts/02_dna_alignment.sh
# Run from the project root directory.
# ============================================================

# 1. Define input and output files
input_file="data/processed/combined/all_sequences.fasta"
output_dir="data/processed/alignment"
output_file="$output_dir/dna_alignment_raw.fasta"

log_dir="results/alignment"
log_file="$log_dir/mafft.log"

# Check whether MAFFT is installed
if ! command -v mafft > /dev/null
then
    echo "ERROR: MAFFT is not installed or available."
    exit 1
fi

# Create output directories
mkdir -p "$output_dir" "$log_dir" || exit 1

# 2. Check the input file
if [ ! -s "$input_file" ]
then
    echo "ERROR: Input FASTA file is missing or empty."
    exit 1
fi

# 3. Count and validate input sequences
expected_sequences=100
input_count=$(grep -c '^>' "$input_file")

if [ "$input_count" -ne "$expected_sequences" ]
then
    echo "ERROR: Expected $expected_sequences sequences, but found $input_count."
    exit 1
fi

echo "Input FASTA file validated."
echo "Input sequences: $input_count"

# 4. Perform multiple sequence alignment
# Use MAFFT to align DNA sequences and adjust sequence orientation.
echo "Starting DNA multiple sequence alignment..."

if ! mafft --auto --nuc --adjustdirectionaccurately --thread 2 \
    "$input_file" > "$output_file" 2> "$log_file"
then
    echo "ERROR: MAFFT alignment failed. Check $log_file."
    exit 1
fi

# 5. Check the output file and count aligned sequences
if [ ! -s "$output_file" ]
then
    echo "ERROR: Alignment file is missing or empty."
    exit 1
fi

output_count=$(grep -c '^>' "$output_file")

# 6. Validate sequence count and check orientation
if [ "$input_count" -ne "$output_count" ]
then
    echo "ERROR: Sequence counts do not match."
    exit 1
fi

# Count reverse-complemented sequences
reverse_count=$(grep -c '^>_R_' "$output_file")

# Save reverse-complemented sequence identifiers
grep '^>_R_' "$output_file" > "$log_dir/reverse_complemented_ids.txt"

echo "Sequence count validated."

# 7. Print the alignment summary
echo "----------------------------------------"
echo "DNA alignment completed."
echo "MAFFT version:"
mafft --version
echo "Expected sequences: $expected_sequences"
echo "Input sequences: $input_count"
echo "Output sequences: $output_count"
echo "Reverse-complemented sequences: $reverse_count"
echo "Alignment file: $output_file"
echo "Log file: $log_file"
echo "Orientation record: $log_dir/reverse_complemented_ids.txt"
echo "Sequence count validation: PASSED"
echo "----------------------------------------"