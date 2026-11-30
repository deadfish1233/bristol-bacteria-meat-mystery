#!/usr/bin/env python3

# Bristol Bacteria Meat Mystery
# Step 2 - DNA Alignment Integrity Validation

# Purpose:
# Verify sequence identifiers, nucleotide sequence integrity
# and alignment length after multiple sequence alignment.

# Course reference:
# Week 7 - Python for Beginners
# Week 8 - Biopython and Sequence Analysis

"""Check the MAFFT alignment against the original outlet-labelled DNA."""

from pathlib import Path
from Bio import SeqIO

combined_file = Path("data/processed/combined/all_sequences.fasta")
alignment_dir = Path("data/processed/alignment")
log_dir = Path("results/alignment")

# SeqIO.to_dict uses the FASTA ID as the key and rejects duplicate IDs.
original = SeqIO.to_dict(SeqIO.parse(combined_file, "fasta"))
raw = SeqIO.to_dict(
    SeqIO.parse(alignment_dir / "dna_alignment_raw.fasta", "fasta")
)
aligned = SeqIO.to_dict(
    SeqIO.parse(alignment_dir / "dna_alignment.fasta", "fasta")
)

if len(original) != 100 or len(raw) != 100 or set(original) != set(aligned):
    raise ValueError("Check the sample counts and IDs in the three FASTA files.")

lengths = {len(record.seq) for record in aligned.values()}
if len(lengths) != 1 or 0 in lengths:
    raise ValueError("Aligned sequences must all have the same positive length.")

alignment_length = next(iter(lengths))
checked = set()
reverse_count = 0

for raw_id, record in raw.items():
    sample_id = raw_id
    reversed_strand = raw_id.startswith("_R_")

    if reversed_strand:
        sample_id = raw_id[3:]
        reverse_count += 1

    if sample_id in checked or sample_id not in original:
        raise ValueError(f"Unexpected or repeated sample: {sample_id}")

    expected = original[sample_id].seq.upper()
    if reversed_strand:
        expected = expected.reverse_complement()

    final_sequence = aligned[sample_id].seq.upper()
    if record.seq.upper() != final_sequence:
        raise ValueError(f"Raw and final alignments differ for {sample_id}.")

    if final_sequence.replace("-", "") != expected:
        raise ValueError(f"Ungapped DNA differs from the input for {sample_id}.")

    checked.add(sample_id)

summary = (
    f"Original and aligned records: {len(original)} each\n"
    f"Unique IDs matched and sequences preserved: {len(checked)}\n"
    f"Reverse-complemented records: {reverse_count}\n"
    f"Alignment columns: {alignment_length}\n"
    "Overall validation: PASSED\n"
)

log_dir.mkdir(parents=True, exist_ok=True)
(log_dir / "sequence_validation.txt").write_text(summary)
print(summary, end="")