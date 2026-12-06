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

The completed workflow uses Bash, MAFFT, Python 3 with Biopython, and R
with ape. The original alignment was produced using MAFFT 7.526.
The original macOS R session is recorded in `docs/R_sessionInfo.txt`.

## Run the analysis

Open a terminal in the project root. With MAFFT and R available on the
command path, install the Python and R dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
Rscript -e 'if (!requireNamespace("ape", quietly = TRUE)) install.packages("ape", repos = "https://cloud.r-project.org")'
```

Run the scripts in order:

```bash
bash scripts/01_prepare_data.sh
bash scripts/02_dna_alignment.sh
python3 scripts/02_validate_alignment.py
Rscript scripts/02_alignment_qc.R
Rscript scripts/03_sequence_groups.R
python3 scripts/04_select_representatives.py
python3 scripts/05_predict_orfs.py
python3 scripts/prepare_reference_proteins.py
bash scripts/06_align_proteins.sh
python3 scripts/06_check_protein_alignment.py
Rscript scripts/07_rpob_tree.R
```
Before running `prepare_reference_proteins.py`, place the five BLASTP
Swiss-Prot descriptions tables in `results/blastp/raw/`. The final R
script writes the rooted Newick tree to `results/phylogeny/rpob_rooted.nwk`
and Figure 3 to `figures/03_rpob_tree.pdf`.


To save the R environment used for a new run:

```bash
Rscript -e 'pkgs <- c("ape", "cluster", "ggplot2"); missing <- setdiff(pkgs, rownames(installed.packages())); if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")'
```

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

## Results to date

All 100 sample IDs and DNA sequences were preserved. The alignment had
3,923 columns, with 2,889 complete A/C/G/T columns (73.64%). Gaps occupied
42,067 of the 392,300 cells (10.72%). No sequences were reverse-complemented.

## Project records

- `docs/analysis_log.md` records the completed stages, results and checks.
- `docs/manual_steps.md` records the input layout and manual decisions.
- `docs/R_sessionInfo.txt` records the original macOS R environment.
- `docs/results_interpretation.md` links the RpoB results to the outlet counts and records the limits of source attribution.
- `AI_usage.md` records AI assistance with the project review.

Run `python3 scripts/prepare_reference_proteins.py` from the project root
to retrieve the selected NCBI proteins and create
`results/references/proteins_for_alignment.fasta`. This step needs an
internet connection and the five BLASTP descriptions CSV files.
