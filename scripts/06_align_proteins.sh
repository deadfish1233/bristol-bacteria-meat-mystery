#!/usr/bin/env bash
set -euo pipefail

input="results/references/proteins_for_alignment.fasta"
outdir="results/protein_alignment"

mkdir -p "$outdir"

# Keep incomplete output separate if MAFFT stops early.
temp=$(mktemp "$outdir/alignment.XXXXXX")
trap 'rm -f "$temp"' EXIT

mafft --version > "$outdir/mafft_version.txt" 2>&1

mafft --amino --auto --thread 2 "$input" \
    > "$temp" \
    2> "$outdir/mafft.log"

mv "$temp" "$outdir/rpob_aligned.fasta"
echo "Saved $outdir/rpob_aligned.fasta"