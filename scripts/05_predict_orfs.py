"""Compare six reading frames and translate the five representative DNAs."""

import csv
from pathlib import Path

from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.SeqRecord import SeqRecord


# 1. Read the group table and unaligned DNA produced by step 04.
source_dir = Path("results/representatives")
table_file = source_dir / "representatives.csv"
dna_file = source_dir / "representatives_dna.fasta"
out_dir = Path("results/orfs")

for path in [table_file, dna_file]:
    if not path.is_file():
        raise SystemExit(
            f"Missing input: {path}\n"
            "From the project root, run: python3 scripts/04_select_representatives.py"
        )

with table_file.open() as file:
    reps = list(csv.DictReader(file))

records = SeqIO.to_dict(SeqIO.parse(dna_file, "fasta"))
sample_ids = [row["sample_id"] for row in reps]
groups = [row["group"] for row in reps]

if sorted(sample_ids) != sorted(records) or len(set(groups)) != len(groups):
    raise ValueError("Check the sample IDs and groups in the step 04 files.")


# 2. Compare the three reading frames on each strand.
code = CodonTable.unambiguous_dna_by_id[11]
frame_rows = []
selected_rows = []
proteins = []

for row in reps:
    group = row["group"]
    sample = row["sample_id"]
    dna = records[sample].seq.upper()

    if not dna or set(str(dna)) - set("ACGT"):
        raise ValueError(f"Expected unaligned A/C/G/T sequence for {sample}.")

    candidates = []

    for strand, sequence in [("+", dna), ("-", dna.reverse_complement())]:
        for offset in range(3):
            # Translate complete codons only.
            usable = 3 * ((len(sequence) - offset) // 3)
            coding = sequence[offset:offset + usable]
            aa = str(coding.translate(table=11))
            frame = f"{strand}{offset + 1}"

            longest = max(len(fragment) for fragment in aa.split("*"))
            frame_rows.append([group, sample, frame, longest])

            # For these representatives, test whether the complete input
            # can be explained by one start-to-stop coding sequence.
            if (
                offset == 0
                and usable == len(dna)
                and str(coding[:3]) in code.start_codons
                and str(coding[-3:]) in code.stop_codons
                and "*" not in aa[:-1]
            ):
                protein = coding.translate(table=11, cds=True)
                candidates.append((frame, coding, protein))

    if len(candidates) != 1:
        raise ValueError(
            f"{sample}: found {len(candidates)} complete, full-length candidates. "
            "Review the reading frames before selecting an ORF."
        )

    frame, coding, protein = candidates[0]
    proteins.append(
        SeqRecord(protein, id=sample, description=f"{group} frame={frame}")
    )
    selected_rows.append([
        group, sample, frame, len(coding),
        str(coding[:3]), str(coding[-3:]), len(protein)
    ])
    print(group, sample, frame, coding[:3], coding[-3:], len(protein), "aa")


# 3. Save the evidence for the frame choice and the proteins for BLASTP.
out_dir.mkdir(parents=True, exist_ok=True)

with (out_dir / "frame_comparison.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["group", "sample_id", "frame", "longest_stop_free_aa"])
    writer.writerows(frame_rows)

with (out_dir / "selected_orfs.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow([
        "group", "sample_id", "frame", "cds_nt_including_stop",
        "start_codon", "stop_codon", "protein_aa"
    ])
    writer.writerows(selected_rows)

SeqIO.write(proteins, out_dir / "predicted_proteins.fasta", "fasta")