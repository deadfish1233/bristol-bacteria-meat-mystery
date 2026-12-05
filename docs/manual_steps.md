# Manual steps and data provenance

## Obtaining the input

The course supplied the archive `sequences_by_outlet.zip`. Extract it and
place the `sequences_by_outlet` folder inside `data/raw/`. The expected
layout is `data/raw/sequences_by_outlet/outlet_01/` through `outlet_08/`,
with one FASTA file per sample. The supplied project copy already has
this layout.

The input consists of quality-trimmed DNA sequences. No manual editing,
read trimming or relabelling of individual sequences is required.

## Running the completed stages

Run the four commands in the root README from the project directory.
The Bash preparation script adds outlet labels. The MAFFT script records
reversed headers and creates the alignment used by Python and R.
An empty `reverse_complemented_ids.txt` means that MAFFT marked no
sequences as reversed.

The scripts generate the processed FASTA files, preparation summary,
validation report and alignment QC outputs. The local replacement
procedure also records the execution date and software versions.

## Later manual decisions

The completed stages end at DNA alignment QC. When BLASTP searches are
performed, record the query sample ID, search date, database, filters
and saved output. For each selected reference, record its accession
version, annotation, taxon, query coverage, percentage identity, E-value
and reason for selection. Record the outgroup choice and rationale
separately.

If a web tool is used for protein alignment or tree estimation, record
the tool, input filename, relevant settings and output filename.

## BLASTP reference selection

I used the five Swiss-Prot descriptions tables in `results/blastp/raw/`.
The RIDs for the files used in this analysis were G1 H7DF865H016,
G2 H7DCAFUV014, G3 H7D2MDZK014, G4 H7BWTETV014 and G5 H7BZEW6M016.

I selected four RpoB reference proteins per group. For G1 and G3, several
genera gave similar identities over nearly the full query. I retained
these alternatives because the first hit alone gave little basis for
choosing between them. For G2, G4 and G5, I kept the closest hit and
included more distant, well-covered matches for comparison. For G5,
several of the first hits were strains of the same species, so I used the
remaining places for other species and a related genus.

I used Escherichia coli K-12 RpoB (P0A8V2.1) as a single outgroup for
the tree. It provides the same protein from a lineage outside the
selected ingroup. Its row has no BLAST scores because I selected it
separately from the four references per group.

The accession versions, source tables and BLAST statistics are in
`results/references/selected_references.csv`. The alignment input
contains five project proteins, 20 reference proteins and one outgroup.

## BLASTP reference selection

I selected four RpoB reference proteins for each of the five project
representatives. For G1 and G3, hits from several genera had similar
identities and high query coverage, so I retained representatives of
these alternatives. For G2 and G4, I included close matches and more
distant references for comparison.

For G5, I kept the exact RpoB match to the S. aureus Newman reference
and included other taxa rather than selecting several nearly identical
S. aureus strains. The exact match applies to this protein sequence
and does not identify the sample strain.

I used E. coli K-12 RpoB (P0A8V2.1) as the outgroup for the full
dataset. The selected accessions, source tables, BLAST search IDs
and match statistics are recorded in
`results/references/selected_references.csv`.