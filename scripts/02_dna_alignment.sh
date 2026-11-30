#!/bin/bash
# Align the outlet-labelled DNA and retain MAFFT's record of strand changes.

set -eu

input="data/processed/combined/all_sequences.fasta"
out_dir="data/processed/alignment"
log_dir="results/alignment"

mkdir -p "$out_dir" "$log_dir"
work=$(mktemp -d "$out_dir/mafft.XXXXXX")
trap 'rm -rf "$work"' EXIT

if [ ! -s "$input" ] || [ "$(grep -c '^>' "$input")" -ne 100 ]; then
    echo "Expected 100 records in $input. Run step 1 first." >&2
    exit 1
fi

if ! mafft --auto --nuc --adjustdirectionaccurately --thread 2 \
    "$input" > "$work/raw.fasta" 2> "$work/mafft.log"; then
    cat "$work/mafft.log" >&2
    exit 1
fi

if [ "$(grep -c '^>' "$work/raw.fasta")" -ne 100 ]; then
    echo "MAFFT output does not contain 100 records." >&2
    exit 1
fi

# MAFFT prefixes reversed records with _R_. Save those headers before
# restoring the original sample IDs in the FASTA used by R.
awk '/^>_R_/' "$work/raw.fasta" > "$work/reversed.txt"
sed 's/^>_R_/>/' "$work/raw.fasta" > "$work/aligned.fasta"

mv "$work/raw.fasta" "$out_dir/dna_alignment_raw.fasta"
mv "$work/aligned.fasta" "$out_dir/dna_alignment.fasta"
mv "$work/reversed.txt" "$log_dir/reverse_complemented_ids.txt"
mv "$work/mafft.log" "$log_dir/mafft.log"

echo "Aligned sequences: 100"
echo "Reverse-complemented records: $(wc -l < "$log_dir/reverse_complemented_ids.txt")"