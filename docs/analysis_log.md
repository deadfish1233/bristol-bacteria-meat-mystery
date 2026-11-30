## Step 1
### Date
25 November 2026

### Objective
Organise bacterial DNA sequences into a single working directory while preserving the food outlet associated with each sample.

### Course Materials
- Week 1 — Bash Essentials
- Week 2 — Bash Essentials and `catFASTA.sh`

### Input Data
- Source: `sequences_by_outlet.zip`
- Input directory: `data/raw/sequences_by_outlet/`
- 100 bacterial DNA sequences from eight food outlets.
- File format: FASTA.

### Software and Environment
- macOS
- Bash (version 3.2.57(1)-release (arm64-apple-darwin24))
- Visual Studio Code

### Method
- Used nested `for` loops to iterate through outlet directories and individual FASTA files.
- Extracted outlet names and original filenames using `basename`.
- Used `sed` to add the outlet name to each FASTA header while retaining the original sequence identifier.
- Saved the processed files separately from the original data.
- Combined the processed FASTA files using `cat`.

### Output Files
- Script: `scripts/01_prepare_data.sh`
- Processed files: `data/processed/`
- Combined FASTA: `data/processed/combined/all_sequences.fasta`

### Validation and Results

Number of outlet directories 8
Input FASTA sequences 100
Processed FASTA files 100
Unique sequence identifiers 100
Combined FASTA records 100
DNA sequence preservation Passed 
Bash syntax check Passed
Exit status 0 
Food outlet sequence count **100**

The script completed successfully without reported errors. An additional header count confirmed that the combined FASTA file contained 100 records.

### Next Step
Perform DNA multiple sequence alignment, followed by pairwise distance calculation, PCoA and clustering in R.

## Step 2
## 30 November 2026 — DNA alignment and quality checks

### Input and sample tracking

The project contained 100 bacterial DNA sequences from eight food outlets.
The raw FASTA files were compared with the separately supplied course
archive. All 100 files matched by relative path and content.

| Outlet | Sequences |
| --- | ---: |
| outlet_01 | 15 |
| outlet_02 | 15 |
| outlet_03 | 12 |
| outlet_04 | 8 |
| outlet_05 | 15 |
| outlet_06 | 11 |
| outlet_07 | 12 |
| outlet_08 | 12 |

The preparation step retained the original sample ID and added the outlet
to each FASTA header. This allows each sample to be linked back to its
source after alignment and, later, clustering.

### DNA alignment

The 100 labelled DNA sequences were aligned with MAFFT using
`--auto --nuc --adjustdirectionaccurately --thread 2`.
The original MAFFT 7.526 log reported the FFT-NS-i strategy.
The raw MAFFT output was kept so that changes in orientation could be
checked. No sequence in this dataset received the `_R_` prefix.

The uploaded project contained both the raw alignment and the FASTA used
by R. They were byte-identical. The script was revised to generate both
files explicitly, so the transition between MAFFT and R can be reproduced.

### Validation

The Python script matched records by sample ID and compared each ungapped
aligned sequence with its input DNA. All 100 IDs and sequences were
preserved. The alignment contained 3,923 columns.

### Alignment quality

There were 42,067 gap characters in 392,300 alignment cells (10.72%).
Of the 3,923 columns, 1,034 contained at least one gap, including 420 with
gaps in at least half the samples. No column consisted entirely of gaps.
A total of 2,889 columns (73.64%) contained only A, C, G or T in all
100 samples. No columns were removed during QC.

The cell-level gap percentage and the percentage of complete columns
describe different features of the alignment. The complete-column count
will be relevant when deciding how to handle missing or gapped sites in
the distance analysis.

### Reproducibility check

During the project review, the four stages were run from the raw FASTA
files in a separate directory on Debian 13, using Bash 5.2.37, MAFFT
7.505, Python 3.12.14, Biopython 1.85, R 4.5.0 and ape 5.8-1.
The resulting combined FASTA and both alignment FASTAs matched the
uploaded files byte for byte.

The original macOS R session is recorded in `docs/R_sessionInfo.txt`.
For the latest local rerun, consult `docs/R_sessionInfo_latest.txt` and
`results/alignment/run_environment.txt`. The current run's validation and
QC summaries are in `results/alignment/`.

### Next analysis

Use the Week 5 R worksheet to calculate pairwise distances and justify the
distance model and treatment of gaps. Then perform PCoA, compare k-means
solutions using silhouette widths, and examine group membership by outlet.