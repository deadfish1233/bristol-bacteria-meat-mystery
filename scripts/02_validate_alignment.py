#!/usr/bin/env python3

# Bristol Bacteria Meat Mystery
# Step 2 - DNA Alignment Integrity Validation

# Purpose:
# Verify sequence identifiers, nucleotide sequence integrity
# and alignment length after multiple sequence alignment.

# Course reference:
# Week 7 - Python for Beginners
# Week 8 - Biopython and Sequence Analysis

# Usage:
# python scripts/02_validate_alignment.py
# Run from the project root directory.

# ============================================================

# 1. Import required library
from Bio import SeqIO

# 2. Define input paths
original_file = "data/processed/combined/all_sequences.fasta"
aligned_file = "data/processed/alignment/dna_alignment.fasta"

# Define the expected number of sequences
expected_sequences = 100

# 3. Read FASTA records

# Read the original DNA sequences
original_records = list(SeqIO.parse(original_file, "fasta"))

# Read the aligned DNA sequences
aligned_records = list(SeqIO.parse(aligned_file, "fasta"))

# Display the number of records in each file
print("Original sequences:", len(original_records))
print("Aligned sequences:", len(aligned_records))

# 4. Validate sequence identifiers

# Extract sequence identifiers
original_ids = []
aligned_ids = []

for record in original_records:
    original_ids.append(record.id)

for record in aligned_records:
    aligned_ids.append(record.id)

# Count unique sequence identifiers
unique_original_ids = len(set(original_ids))
unique_aligned_ids = len(set(aligned_ids))

# Identify missing and extra sequence identifiers
missing_ids = set(original_ids) - set(aligned_ids)
extra_ids = set(aligned_ids) - set(original_ids)

# Check sequence counts
if len(original_records) != expected_sequences or len(aligned_records) != expected_sequences:
    print("ERROR: Unexpected number of sequences.")
    raise SystemExit(1)

# Check for duplicate sequence identifiers
if unique_original_ids != len(original_records) or unique_aligned_ids != len(aligned_records):
    print("ERROR: Duplicate sequence identifiers detected.")
    raise SystemExit(1)

# Check that sequence identifiers match
if len(missing_ids) != 0 or len(extra_ids) != 0:
    print("ERROR: Sequence identifiers do not match.")
    print("Missing IDs:", missing_ids)
    print("Extra IDs:", extra_ids)
    raise SystemExit(1)

# 5. Build sequence dictionaries

# Initialise empty dictionaries
original = {}
aligned = {}

# Store original DNA sequences using sequence IDs as keys
for record in original_records:
    original[record.id] = str(record.seq)

# Store aligned DNA sequences using sequence IDs as keys
for record in aligned_records:
    aligned[record.id] = str(record.seq)

# 6. Compare nucleotide sequences

matched = 0
mismatched = []

for seq_id in original:

    original_seq = original[seq_id].upper()

    aligned_seq = aligned[seq_id].replace("-", "").upper()

    if original_seq == aligned_seq:
        matched += 1
    else:
        mismatched.append(seq_id)

print("Sequences checked:", len(original))
print("Sequences preserved:", matched)
print("Mismatched sequences:", len(mismatched))
print("Mismatched IDs:", mismatched)

# 7. Check aligned sequence lengths

# Initialise an empty list to store alignment lengths
aligned_lengths = []

# Calculate the length of each aligned sequence
for record in aligned_records:
    aligned_lengths.append(len(record.seq))

# Identify unique alignment lengths
unique_lengths = set(aligned_lengths)

# Display alignment length information
print("Unique alignment lengths:", unique_lengths)
print("Number of unique alignment lengths:", len(unique_lengths))

# Validate alignment length consistency
if len(unique_lengths) == 1 and aligned_lengths[0] > 0:
    alignment_length = aligned_lengths[0]
    print("Alignment length:", alignment_length, "bp")
    print("Alignment length validation: PASSED")
else:
    print("Alignment length validation: FAILED")
    raise SystemExit(1)

# 8. Print validation summary

print("----------------------------------------")
print("DNA Alignment Integrity Validation")
print("----------------------------------------")

print("Expected sequences:", expected_sequences)
print("Original sequences:", len(original_records))
print("Aligned sequences:", len(aligned_records))

print("Unique original IDs:", unique_original_ids)
print("Unique aligned IDs:", unique_aligned_ids)

print("Missing IDs:", len(missing_ids))
print("Extra IDs:", len(extra_ids))

print("Sequences checked:", len(original))
print("Sequences preserved:", matched)
print("Mismatched sequences:", len(mismatched))
print("Mismatched IDs:", mismatched)

print("Unique alignment lengths:", len(unique_lengths))
print("Alignment length:", alignment_length, "bp")


# 9. Overall validation

if (len(original_records) == expected_sequences
        and len(aligned_records) == expected_sequences
        and unique_original_ids == expected_sequences
        and unique_aligned_ids == expected_sequences
        and len(missing_ids) == 0
        and len(extra_ids) == 0
        and matched == expected_sequences
        and len(mismatched) == 0
        and len(unique_lengths) == 1
        and alignment_length > 0):

    print("Overall validation: PASSED")

else:
    print("Overall validation: FAILED")
    raise SystemExit(1)

print("----------------------------------------")
