from pathlib import Path
from Bio import SeqIO

input_file = Path("results/references/proteins_for_alignment.fasta")
out_dir = Path("results/protein_alignment")
aligned_file = out_dir / "rpob_aligned.fasta"

# SeqIO.to_dict also reports duplicate sequence IDs.
original = SeqIO.to_dict(SeqIO.parse(input_file, "fasta"))
aligned = SeqIO.to_dict(SeqIO.parse(aligned_file, "fasta"))

if len(original) != 26:
    raise ValueError(f"Expected 26 input proteins, found {len(original)}.")

if set(original) != set(aligned):
    missing = sorted(set(original) - set(aligned))
    extra = sorted(set(aligned) - set(original))
    raise ValueError(f"Sequence IDs changed. Missing: {missing}. Extra: {extra}.")

lengths = {len(record.seq) for record in aligned.values()}
if len(lengths) != 1:
    raise ValueError("The aligned proteins do not all have the same length.")

width = lengths.pop()
all_sequences = []
for seq_id in original:
    before = str(original[seq_id].seq).upper()
    after = str(aligned[seq_id].seq).upper()

    if not before or after.replace("-", "") != before:
        raise ValueError(f"Check the amino acid sequence for {seq_id}.")

    all_sequences.append(after)

gap_cells = sum(seq.count("-") for seq in all_sequences)
gap_percent = 100 * gap_cells / (len(aligned) * width)
gap_free_columns = sum("-" not in column for column in zip(*all_sequences))

summary = [
    f"Input proteins: {len(original)}",
    f"Aligned proteins: {len(aligned)}",
    f"Alignment columns: {width}",
    f"Columns with no gaps: {gap_free_columns}",
    f"Gap cells: {gap_cells}",
    f"Gap percentage: {gap_percent:.2f}%",
    "All input IDs and ungapped amino acid sequences were preserved.",
]

report = "\n".join(summary) + "\n"
(out_dir / "alignment_qc.txt").write_text(report)
print(report, end="")