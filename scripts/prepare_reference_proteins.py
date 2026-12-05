import csv
import re
from datetime import date
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

root = Path(__file__).resolve().parents[1]
raw_dir = root / "results/blastp/raw"
query_file = root / "results/orfs/predicted_proteins.fasta"
out_dir = root / "results/references"

selected = {
    "G1": ["Q82DQ5.2", "Q9L0L0.1", "A0LRL3.1", "A8LC64.1"],
    "G2": ["Q8G514.1", "B7GUG7.1", "A1A317.2", "A1SEK1.1"],
    "G3": ["A1R8V4.1", "A0JZ93.1", "A9WSY0.1", "A6W5T0.1"],
    "G4": ["Q88XZ3.2", "Q03PU9.1", "Q03EA9.1", "Q38UQ2.1"],
    "G5": ["A6QEJ4.1", "Q5HRL0.1", "B9DKV0.1", "B9E8Q5.1"],
}
queries = {
    "G1": ("outlet_05_seq074", 1162),
    "G2": ("outlet_02_seq053", 1187),
    "G3": ("outlet_05_seq033", 1168),
    "G4": ("outlet_08_seq092", 1204),
    "G5": ("outlet_02_seq077", 1183),
}
outgroup = "P0A8V2.1"


def read_fasta(text):
    records = {}
    header = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:]
            if header in records:
                raise ValueError(f"Duplicate FASTA header: {header}")
            records[header] = ""
        elif header is None:
            raise ValueError("Expected a FASTA header before the sequence.")
        else:
            records[header] += line
    return records


# Check the five original project proteins.
original = read_fasta(query_file.read_text())
if len(original) != 5:
    raise ValueError(f"Expected 5 query proteins, found {len(original)}.")

combined = []
for group, (query_id, length) in queries.items():
    matches = [seq for header, seq in original.items()
               if header.split()[0] == query_id]
    if len(matches) != 1 or len(matches[0]) != length:
        raise ValueError(f"Check the query ID or protein length for {group}.")
    combined.append((f"{group}_{query_id}", matches[0]))

# Keep the evidence from the original BLAST descriptions tables.
rows = []
for group, accessions in selected.items():
    path = raw_dir / f"{group}_swissprot_descriptions.csv"
    found = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = [name.strip() for name in next(reader)]

        for fields in reader:
            # Some exports end with blank lines or a line containing only tabs.
            if not any(field.strip() for field in fields):
                continue

            # In these files, an unquoted comma splits one scientific name.
            # The description is the first field and the last seven are fixed.
            if len(fields) > len(header):
                scientific_name = ",".join(fields[1:-7])
                fields = [fields[0], scientific_name] + fields[-7:]

            if len(fields) != len(header):
                raise ValueError(f"Check {path.name}, line {reader.line_num}.")

            row = dict(zip(header, fields))
            # The accession cell is an Excel HYPERLINK in these downloads.
            link = row["Accession"].strip()
            match = re.search(r"/protein/([A-Z0-9_]+\.\d+)", link)
            accession = match.group(1) if match else link
            if accession in accessions:
                if accession in found:
                    raise ValueError(f"Duplicate {accession} in {path.name}")
                if "DNA-directed RNA polymerase subunit beta;" not in row["Description"]:
                    raise ValueError(f"Check the protein annotation for {accession}.")
                rid = re.search(r"RID=([A-Z0-9]+)", link)
                found[accession] = [
                    group, accession, row["Scientific Name"], row["Query Cover"],
                    row["Per. ident"], row["E value"], row["Acc. Len"],
                    rid.group(1) if rid else "", path.name
                ]
    for accession in accessions:
        if accession not in found:
            raise ValueError(f"{accession} was not found in {path.name}.")
        rows.append(found[accession])

rows.append(["outgroup", outgroup, "Escherichia coli K-12",
             "", "", "", "", "", "NCBI Protein"])
wanted = [row[1] for row in rows]
if len(set(wanted)) != 21:
    raise ValueError("Expected 21 different reference and outgroup accessions.")

# Download complete protein records. Keep NCBI's original FASTA as well.
params = urlencode({
    "db": "protein", "id": ",".join(wanted),
    "rettype": "fasta", "retmode": "text"
})
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + params
with urlopen(url, timeout=90) as response:
    raw_fasta = response.read().decode("utf-8")

proteins = {}
for header, seq in read_fasta(raw_fasta).items():
    # NCBI headers may start with an accession or with sp|accession|name.
    ids = header.split()[0].split("|")
    hits = [acc for acc in wanted if acc in ids]
    if len(hits) != 1 or hits[0] in proteins or not seq:
        raise ValueError(f"Unexpected download record: {header}")
    proteins[hits[0]] = seq

if set(proteins) != set(wanted):
    raise ValueError(f"Missing downloaded accessions: {set(wanted) - set(proteins)}")

for group, acc, organism, cover, identity, evalue, length, rid, source in rows:
    if length and len(proteins[acc]) != int(length):
        raise ValueError(f"Downloaded length differs from the BLAST table for {acc}.")
    label = f"{group}_{acc}"
    combined.append((label, proteins[acc]))

# Write results only after the checks above pass.
out_dir.mkdir(parents=True, exist_ok=True)
(out_dir / "ncbi_proteins.fasta").write_text(raw_fasta)
with (out_dir / "selected_references.csv").open("w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["group", "accession", "scientific_name", "query_cover",
                     "percent_identity", "e_value", "subject_length_aa",
                     "rid", "source", "download_date"])
    for row in rows:
        writer.writerow(row + [date.today().isoformat()])

with (out_dir / "proteins_for_alignment.fasta").open("w") as handle:
    for label, seq in combined:
        handle.write(f">{label}\n")
        for start in range(0, len(seq), 80):
            handle.write(seq[start:start + 80] + "\n")

print(f"Saved {len(wanted)} NCBI proteins.")
print(f"Saved {len(combined)} proteins for alignment.")
print(f"Output folder: {out_dir}")