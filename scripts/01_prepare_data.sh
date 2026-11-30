#!/bin/bash
# Weeks 1–2: add outlet names to FASTA headers and combine the samples.

set -euo pipefail
export LC_ALL=C

raw_dir="data/raw/sequences_by_outlet"
out_dir="data/processed"
mkdir -p "$out_dir/combined" results

# Check the whole batch before replacing the previous output.
work=$(mktemp -d "$out_dir/prep.XXXXXX")
trap 'rm -rf "$work"' EXIT
mkdir "$work/files"

outlet_total=0
sample_total=0

for folder in "$raw_dir"/outlet_*; do
    if [ ! -d "$folder" ]; then
        echo "Outlet directory missing: $folder" >&2
        exit 1
    fi

    outlet=$(basename "$folder")
    outlet_total=$((outlet_total + 1))
    outlet_count=0

    for file in "$folder"/*.fasta; do
        filename=$(basename "$file")
        destination="$work/files/$filename"

        if [ ! -f "$file" ] || [ -e "$destination" ]; then
            echo "Missing FASTA or repeated filename: $file" >&2
            exit 1
        fi

        # Each course file should contain a header followed by one sequence.
        if ! awk '
            NR == 1 && $0 !~ /^>[^[:space:]]/ {exit 1}
            NR > 1 && /^>/ {exit 1}
            NR > 1 && /[^[:space:]]/ {has_sequence = 1}
            END {if (!has_sequence) exit 1}
        ' "$file"; then
            echo "Invalid FASTA: $file" >&2
            exit 1
        fi

        sed "1s/^>/>${outlet}_/" "$file" > "$destination"

        # Keep records separate when joining files with cat.
        if [ -n "$(tail -c 1 "$destination")" ]; then
            echo >> "$destination"
        fi

        outlet_count=$((outlet_count + 1))
    done

    echo "$outlet: $outlet_count" >> "$work/summary.txt"
    sample_total=$((sample_total + outlet_count))
done

cat "$work/files"/*.fasta > "$work/all_sequences.fasta"
unique_ids=$(awk '/^>/ {print $1}' "$work/all_sequences.fasta" |
    sort -u | wc -l)

if [ "$outlet_total" -ne 8 ] || [ "$sample_total" -ne 100 ] ||
   [ "$unique_ids" -ne "$sample_total" ]; then
    echo "Check the number of outlets, samples and unique FASTA IDs." >&2
    exit 1
fi

echo "Outlets: $outlet_total | records: $sample_total | unique IDs: $((unique_ids))" \
    >> "$work/summary.txt"

mv "$work/files"/*.fasta "$out_dir/"
mv "$work/all_sequences.fasta" "$out_dir/combined/all_sequences.fasta"
mv "$work/summary.txt" results/step1_summary.txt

cat results/step1_summary.txt