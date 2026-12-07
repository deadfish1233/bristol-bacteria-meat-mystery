# Bristol Bacteria Meat Mystery

This course project investigates bacterial DNA sequences from meat samples
collected at eight fictional food outlets. The investigation asks how many
sequence groups are present, which protein and bacterial taxa they represent,
and how strongly the evidence links these groups to particular outlets.

Repository: https://github.com/deadfish1233/bristol-bacteria-meat-mystery

## Input and software

The course dataset contains 100 DNA FASTA files under
`data/raw/sequences_by_outlet/`, organised into eight outlet folders.
For a fresh Git checkout, see `docs/manual_steps.md` for the input layout.

### Software environment

The recorded local analysis environment included:

| Software | Version |
| --- | --- |
| Operating system | macOS |
| Bash | 3.2.57 |
| MAFFT | 7.526 |
| Python | 3.9.6 |
| Biopython | 1.85 |
| R | 4.6.1 |

The R analysis requires the `ape`, `cluster`
and `ggplot2` packages.

Python dependencies are recorded in
[requirements.txt](requirements.txt).

Detailed R package versions and environment
information are available in
[docs/R_sessionInfo_latest.txt](docs/R_sessionInfo_latest.txt).

## Reproducing the analysis

All commands should be executed from the root
directory of the repository.

### 1. Obtain the repository

```bash
git clone https://github.com/deadfish1233/bristol-bacteria-meat-mystery.git
cd bristol-bacteria-meat-mystery
```

### 2. Prepare the input data

Extract the course-provided `sequences_by_outlet.zip`
archive into `data/raw/`, retaining the original
eight outlet directories.

The original and intermediate course DNA files
are excluded from the repository.

See [Manual steps](docs/manual_steps.md) for
the required directory structure.

### 3. Install software dependencies

Bash, Python 3, R and MAFFT must be available
in the command-line environment.

Create the Python environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

Install the required R packages:

```bash
Rscript -e 'pkgs <- c("ape", "cluster", "ggplot2"); missing <- setdiff(pkgs, rownames(installed.packages())); if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")'
```

### 4. Data preparation and DNA alignment

```bash
bash scripts/01_prepare_data.sh
bash scripts/02_dna_alignment.sh
python3 scripts/02_validate_alignment.py
Rscript scripts/02_alignment_qc.R
```

### 5. Sequence grouping and representative selection

```bash
Rscript scripts/03_sequence_groups.R
python3 scripts/04_select_representatives.py
```

### 6. ORF prediction and translation

```bash
python3 scripts/05_predict_orfs.py
```

### 7. BLASTP and reference retrieval

The five original Swiss-Prot BLASTP descriptions
tables are archived in `results/blastp/raw/`.

These archived tables can be used to reproduce
the reference selection without repeating the
original searches.

An internet connection is required to retrieve
the selected protein sequences from NCBI.

```bash
python3 scripts/prepare_reference_proteins.py
```

### 8. Protein alignment and validation

```bash
bash scripts/06_align_proteins.sh
python3 scripts/06_check_protein_alignment.py
```

### 9. Phylogenetic reconstruction

```bash
Rscript scripts/07_rpob_tree.R
```

The final figures are saved in `figures/`.
Intermediate outputs, validation records and
analytical results are stored in `results/`.

### 10. Record the software environment

```bash
Rscript -e 'sessionInfo()' > docs/R_sessionInfo_latest.txt
```

The archived environment records provide details
of the software and R package versions used
during the original analyses.

## Scripts and outputs

| Script | Purpose | Main outputs |
| --- | --- | --- |
| `01_prepare_data.sh` | Add the outlet to each sample header and combine the 100 FASTA files in filename order. | `data/processed/combined/all_sequences.fasta`, `results/step1_summary.txt` |
| `02_dna_alignment.sh` | Align the DNA using `mafft --auto --nuc --adjustdirectionaccurately --thread 2` and record strand changes. | `data/processed/alignment/dna_alignment_raw.fasta`, `dna_alignment.fasta` in the same directory, `results/alignment/mafft.log`, `results/alignment/reverse_complemented_ids.txt` |
| `02_validate_alignment.py` | Check sample IDs, alignment width and preservation of the ungapped DNA for every record. | `results/alignment/sequence_validation.txt` |
| `02_alignment_qc.R` | Summarise gaps by sample and alignment column, and count sites containing only A/C/G/T across all samples. | `results/alignment/alignment_qc.txt`, `results/alignment/gap_by_sample.csv` |

### DNA sequence grouping in R

`scripts/03_sequence_groups.R` requires `ape`, `cluster` and `ggplot2`.
It reads `data/processed/alignment/dna_alignment.fasta` and calculates
JC69 distances using sites with unambiguous bases in all samples.
The Week 5 worksheet code was adapted to compare k = 2–10 using ten
PCoA axes, 25 k-means starts per fit and random seed 123.

The two report figures are `figures/01_pcoa_outlet.pdf` and
`figures/02_pcoa_group.pdf`. Both use the same coordinates.
`results/sequence_groups/` contains the distance matrix, silhouette
scores, sample assignments, outlet-by-group counts, analysis summary
and R session information. Use `sample_groups.csv` to identify the
members of each group for representative selection.

### Representative sequence selection

`scripts/04_select_representatives.py` uses the group assignments and
JC69 distance matrix from `results/sequence_groups/`. Within each group,
it selects the observed sample with the lowest mean distance to the other
group members. Full unaligned DNA is retrieved from the combined FASTA.
The candidate ranking, selection table and five representative sequences
are saved under `results/representatives/`.

### ORF prediction and translation

`scripts/05_predict_orfs.py` reads `representatives.csv` and
`representatives_dna.fasta` from `results/representatives/`. Following
the Week 8 practical, it translates reading frames and compares the
longest uninterrupted amino-acid stretches. Both strands are examined
using bacterial genetic code 11.

For these five representatives, a full-length candidate was accepted
when it had a recognised start codon, a terminal stop and no internal
stop. `results/orfs/frame_comparison.csv` records the six-frame comparison.
`results/orfs/selected_orfs.csv` records the selected frame and protein
length for each sample. The next stage uses
`results/orfs/predicted_proteins.fasta` as the BLASTP query file.

### BLASTP and reference protein selection

The five predicted protein sequences were searched
against the Swiss-Prot protein database using NCBI
BLASTP.

Four reference proteins were selected for each
representative sequence, considering sequence
identity, query coverage, annotation and taxonomic
representation.

Escherichia coli K-12 RpoB (P0A8V2.1) was included
as a single outgroup.

The script `scripts/prepare_reference_proteins.py`
retrieves the selected protein sequences from NCBI
and combines them with the five project proteins.

**Inputs:**

- `results/orfs/predicted_proteins.fasta`
- `results/blastp/raw/`

**Outputs:**

- `results/references/selected_references.csv`
- `results/references/ncbi_proteins.fasta`
- `results/references/proteins_for_alignment.fasta`

### Protein multiple sequence alignment

The five representative proteins, twenty reference
proteins and one outgroup were aligned using MAFFT
with the following parameters:

`--amino --auto --thread 2`

The alignment contained 26 sequences and 1,581
alignment positions. Sequence identifiers and
ungapped amino-acid sequences were checked against
the original input.

**Scripts:**

- `scripts/06_align_proteins.sh`
- `scripts/06_check_protein_alignment.py`

**Outputs:**

- `results/protein_alignment/rpob_aligned.fasta`
- `results/protein_alignment/alignment_qc.txt`
- `results/protein_alignment/mafft.log`
- `results/protein_alignment/mafft_version.txt`

### Phylogenetic reconstruction

The RpoB phylogeny was reconstructed using neighbour
joining implemented in the R package ape.

Pairwise amino-acid p-distances were calculated using
1,042 alignment columns containing standard amino
acids in all 26 sequences.

The tree was rooted using the E. coli K-12 RpoB
outgroup (P0A8V2.1). Project representatives and the
outgroup were distinguished using colour and tip
symbols.

**Script:**

- `scripts/07_rpob_tree.R`

**Outputs:**

- `figures/03_rpob_tree.pdf`
- `results/phylogeny/rpob_rooted.nwk`
- `results/phylogeny/protein_p_distances.csv`
- `results/phylogeny/tree_summary.txt`
- `results/phylogeny/R_sessionInfo.txt`

## Methodological decisions

The Week 1–2 Bash exercises provide the basis for the outlet loops, header
editing and FASTA concatenation. Keeping the outlet in the identifier
preserves sample provenance when sequences are combined.

The project uses MAFFT for the multiple alignment introduced in Week 3.
Automatic strategy selection and the strand check were retained from the
original workflow. Keeping the raw alignment makes it possible to check
which records MAFFT reversed.

The Python validation follows the Week 7–8 record-based approach using
Biopython. Comparing samples by ID allows the record order to vary.
Removing alignment gaps before comparison checks whether the original
bases were preserved. This check alone cannot establish that all alignment
columns represent homologous positions.

The R quality checks use the aligned-DNA representation from Week 5. Gap
counts describe missing alignment positions, while the complete-site count
indicates how many positions could be compared across all samples under
complete deletion.

## Project documentation

- [Analysis log](docs/analysis_log.md) — analytical
  decisions, results and validation checks.
- [Manual steps](docs/manual_steps.md) — data
  preparation, BLASTP searches and reference selection.
- [Results interpretation](docs/results_interpretation.md)
  — biological interpretation and limitations.
- [Original R environment](docs/R_sessionInfo.txt)
  — original software and package versions.
- [Latest R environment](docs/R_sessionInfo_latest.txt)
  — software versions used for the local rerun.
- [AI usage and acknowledgement](AI_usage.md)
  — record of generative AI assistance and prompts.

## Key outputs

- [Figure 1 — PCoA by food outlet](figures/01_pcoa_outlet.pdf)
- [Figure 2 — PCoA by sequence group](figures/02_pcoa_group.pdf)
- [Figure 3 — Rooted RpoB phylogeny](figures/03_rpob_tree.pdf)
- [Sequence group assignments](results/sequence_groups/sample_groups.csv)
- [Selected ORFs](results/orfs/selected_orfs.csv)
- [Selected reference proteins](results/references/selected_references.csv)
- [Rooted Newick tree](results/phylogeny/rpob_rooted.nwk)

### Sequence distances and clustering

JC69 distances were calculated using 2,889 complete
nucleotide alignment positions, ensuring that all
sequence pairs were compared over the same sites.
This approach avoids differences in site coverage
between pairwise comparisons, although it excludes
some potentially informative gapped regions.

Ten PCoA axes were retained for clustering, accounting
for 95.94% of the positive inertia. Clustering was
performed in this higher-dimensional space rather than
using only the two axes displayed in the figures.

Five sequence groups were selected because k = 5
produced the highest mean silhouette score (0.8168)
among the tested values of k = 2–10.

### Representative sequences and ORF selection

Representative sequences were selected using minimum
mean within-group JC69 distance. This identifies an
observed sequence that is relatively central to its
group rather than selecting a sample arbitrarily.

Both DNA strands and all six reading frames were
examined using bacterial genetic code 11. ORF selection
considered sequence length, recognised initiation
codons, terminal stop codons and the absence of
internal stops.

### Reference selection and protein phylogeny

Swiss-Prot was used as a source of curated protein
annotations. Reference selection considered sequence
identity, query coverage, annotation and taxonomic
breadth rather than relying exclusively on the
highest-ranked BLASTP hit.

Protein alignment was performed using MAFFT. The
phylogenetic analysis used complete alignment columns
so that all protein pairs were compared over the same
amino-acid positions.

Neighbour joining was used to reconstruct relationships
from amino-acid p-distances. These distances measure
observed sequence differences without correcting for
multiple substitutions at the same site.

### Analytical limitations

Clustering results depend on the alignment, distance
measure and analytical settings. A high silhouette
score supports separation in the selected coordinate
space but does not independently establish species
boundaries.

The RpoB phylogeny represents a single protein rather
than a genome-wide reconstruction of bacterial
relationships. Branch support was not estimated,
limiting confidence in individual internal branches.

Protein similarity and phylogenetic placement alone
cannot establish strain identity, pathogenicity or
the definitive source of food contamination.