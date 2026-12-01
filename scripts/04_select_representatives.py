"""Select one DNA representative per group using within-group JC69 distances."""
import csv
from math import isfinite
from pathlib import Path
from statistics import mean

from Bio import SeqIO

groups_dir = Path("results/sequence_groups")
out = Path("results/representatives")
dna = SeqIO.to_dict(SeqIO.parse("data/processed/combined/all_sequences.fasta", "fasta"))

with (groups_dir / "sample_groups.csv").open() as file:
    samples = list(csv.DictReader(file))

ids = [row["sample_id"] for row in samples]
if len(set(ids)) != len(ids) or set(ids) != set(dna):
    raise ValueError("Check the sample IDs in the group table and FASTA.")

# R's write.csv stores row IDs in the first column of the distance table.
with (groups_dir / "jc69_distances.csv").open() as file:
    reader = csv.reader(file)
    columns = next(reader)[1:]
    distances = {}

    for sample, *values in reader:
        if sample in distances or len(values) != len(columns):
            raise ValueError(f"Invalid distance row: {sample}")
        distances[sample] = dict(zip(columns, map(float, values)))

if set(distances) != set(ids) or sorted(columns) != sorted(ids):
    raise ValueError("Distance labels and sample IDs do not match.")

groups = {}
for row in samples:
    groups.setdefault(row["group"], []).append(row["sample_id"])

candidates = []
selected = []
records = []

for group, members in sorted(groups.items()):
    scores = {}

    for sample in members:
        others = [other for other in members if other != sample]
        values = [distances[sample][other] for other in others]

        if not values or not all(isfinite(d) and d >= 0 for d in values):
            raise ValueError(f"Cannot calculate a within-group mean for {sample}.")

        scores[sample] = mean(values)

    # Use full precision. Resolve exact ties by the original sample number.
    ranked = sorted(members, key=lambda s: (scores[s], int(s.split("_seq")[1])))
    winner = ranked[0]

    for rank, sample in enumerate(ranked, start=1):
        candidates.append([group, sample, rank, scores[sample]])

    record = dna[winner]
    if not record.seq or set(str(record.seq).upper()) - set("ACGT"):
        raise ValueError(f"Review the representative DNA for {winner}.")

    records.append(record)
    selected.append([group, len(members), winner, scores[winner], len(record.seq)])

out.mkdir(parents=True, exist_ok=True)

with (out / "candidate_scores.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["group", "sample_id", "rank", "mean_jc69"])
    writer.writerows(candidates)

with (out / "representatives.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["group", "group_size", "sample_id", "mean_jc69", "dna_length"])
    writer.writerows(selected)

SeqIO.write(records, out / "representatives_dna.fasta", "fasta")

for group, size, sample, score, length in selected:
    print(f"{group}  {sample}  n={size}  mean={score:.6f}  {length} bp")