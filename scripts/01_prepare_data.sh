#!/bin/bash

# Bristol Bacteria Meat Mystery
# Step 1: Data Preparation
#
# Purpose:
# Organise bacterial FASTA files and preserve outlet information.
#
# Course reference:
# Week 1 - Bash Essentials
# Week 2 - Bash Essentials and catFASTA.sh
#
# Usage:
# bash scripts/01_prepare_data.sh
#
# Run from the project root directory.
# ============================================================


# 1. Define input and output directories

input_dir="data/raw/sequences_by_outlet"
output_dir="data/processed"
combined_dir="$output_dir/combined"
combined_file="$combined_dir/all_sequences.fasta"

expected_sequences=100
expected_outlets=8

#2. Check input directory and prepare output directories
if [ ! -d "$input_dir" ]
then
    echo "ERROR: Input directory not found."
    exit 1
fi

mkdir -p "$output_dir" "$combined_dir" || exit 1

# Initialise counters
total_sequences=0
total_outlets=0

echo "Starting FASTA data preparation..."
echo "----------------------------------------"

# 3. Process FASTA files from each food outlet

# Loop through the food outlet directories
for outlet_dir in "$input_dir"/outlet_*
do
    # Check that the input path is a directory
    if [ ! -d "$outlet_dir" ]
    then
        echo "ERROR: Outlet directory not found."
        exit 1
    fi

  # Extract the outlet name from its directory path
    outlet=$(basename "$outlet_dir")

    total_outlets=$((total_outlets + 1))
    outlet_count=0

    echo "Processing $outlet"

    # Loop through all FASTA files within the current outlet
    for file in "$outlet_dir"/*.fasta
    do
        # Check that the input file exists
        if [ ! -f "$file" ]
        then
            echo "ERROR: No FASTA files found in $outlet."
            exit 1
        fi

# Extract the original filename
        filename=$(basename "$file")

        # Define the destination file
        destination="$output_dir/$filename"
# Check that each input file contains one FASTA header
        header_count=$(grep -c '^>' "$file")

        if [ "$header_count" -ne 1 ]
        then
            echo "ERROR: Invalid FASTA header count in $filename."
            exit 1
        fi

        # Extract the original FASTA header
        header=$(grep '^>' "$file")

# Check that the header is the first line
        if [ "$(head -n 1 "$file")" != "$header" ]
        then
            echo "ERROR: Invalid FASTA format in $filename."
            exit 1
        fi

        # Extract the DNA sequence for validation
        # Exclude the header and remove line breaks
        sequence=$(grep -v '^>' "$file" | tr -d '\r\n')

        # Check that the DNA sequence is not empty
        if [ -z "$sequence" ]
        then
            echo "ERROR: Empty DNA sequence in $filename."
            exit 1
        fi

           # 4. Add outlet information to the FASTA header ---------

        # Replace the initial > with >outlet_name_
        # All remaining sequence content is preserved
        if ! sed "s/^>/>${outlet}_/" "$file" > "$destination"
        then
            echo "ERROR: Failed to write $destination."
            exit 1
        fi

# 5. Validate the processed FASTA file ------------------

        # Extract the new header and DNA sequence
        new_header=$(grep '^>' "$destination")
        new_sequence=$(grep -v '^>' "$destination" | tr -d '\r\n')

        # Define the expected header
        expected_header=$(echo "$header" | sed "s/^>/>${outlet}_/")

        # Confirm that the outlet information is correct
        if [ "$new_header" != "$expected_header" ]
        then
            echo "ERROR: Incorrect header in $filename."
            exit 1
        fi

        # Confirm that the original DNA sequence is unchanged
        if [ "$sequence" != "$new_sequence" ]
        then
            echo "ERROR: DNA sequence changed in $filename."
            exit 1
        fi

        # Update counters after successful validation
        outlet_count=$((outlet_count + 1))
        total_sequences=$((total_sequences + 1))

    done

    echo "$outlet: $outlet_count sequences processed."

done

# 6. Validate the complete dataset -----------------------------

echo "----------------------------------------"
echo "Validating the complete dataset..."

# Check the number of outlet directories
if [ "$total_outlets" -ne "$expected_outlets" ]
then
    echo "ERROR: Unexpected number of outlets."
    exit 1
fi

# Check the number of processed input sequences
if [ "$total_sequences" -ne "$expected_sequences" ]
then
    echo "ERROR: Unexpected number of input sequences."
    exit 1
fi

# Count the individual processed FASTA files
output_count=$(ls "$output_dir"/*.fasta | wc -l)

if [ "$output_count" -ne "$expected_sequences" ]
then
    echo "ERROR: Unexpected number of output FASTA files."
    exit 1
fi

# Count FASTA headers in the processed files
total_headers=$(grep -h '^>' "$output_dir"/*.fasta | wc -l)

if [ "$total_headers" -ne "$expected_sequences" ]
then
    echo "ERROR: Unexpected number of FASTA headers."
    exit 1
fi

# Extract sequence IDs and check for duplicates
duplicate_ids=$(grep -h '^>' "$output_dir"/*.fasta | awk '{print $1}' | sort | uniq -d)

if [ -n "$duplicate_ids" ]
then
    echo "ERROR: Duplicate sequence identifiers detected."
    echo "$duplicate_ids"
    exit 1
fi

echo "Dataset counts and sequence identifiers validated."

# 7. Combine all processed FASTA files -------------------------

# The combined file is stored in a separate directory
# to prevent it from being included in subsequent runs
cat "$output_dir"/*.fasta > "$combined_file" || exit 1

# Verify the number of sequences in the combined FASTA
combined_count=$(grep -c '^>' "$combined_file")

if [ "$combined_count" -ne "$expected_sequences" ]
then
    echo "ERROR: Incorrect sequence count in combined FASTA."
    exit 1
fi

# 8. Print the final processing summary ------------------------

echo "----------------------------------------"
echo "FASTA data preparation completed successfully."
echo "Food outlets: $total_outlets"
echo "Input sequences: $total_sequences"
echo "Output FASTA files: $output_count"
echo "Unique sequence identifiers: $total_headers"
echo "Combined FASTA sequences: $combined_count"
echo "Combined FASTA file: $combined_file"
echo "----------------------------------------"