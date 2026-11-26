## Step 1 — Data Preparation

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