# Load the required package
library(ape)

# Specify the input FASTA file
input_file <- "data/processed/alignment/dna_alignment.fasta"

# Read the DNA alignment and store it as a DNAbin matrix
alignment <- read.dna(
  input_file,
  format = "fasta",
  as.matrix = TRUE
)

# Inspect basic alignment information
print(alignment)

# Check the object class
print(class(alignment))

# Check the number of sequences
cat("Number of sequences:", nrow(alignment), "\n")

# Check the alignment length
cat("Alignment length:", ncol(alignment), "\n")

# Confirm that the alignment is a DNAbin object
if (inherits(alignment, "DNAbin")) {
  cat("Data type validation: PASSED (DNAbin)\n")
} else {
  stop("ERROR: Alignment is not a DNAbin object.")
}

# Validate alignment dimensions
expected_sequences <- 100
expected_length <- 3923

if (nrow(alignment) == expected_sequences &&
    ncol(alignment) == expected_length) {
  cat("Alignment dimension validation: PASSED\n")
} else {
  stop("ERROR: Unexpected alignment dimensions.")
}

# Inspect the first six sequence identifiers
cat("First six sequence IDs:\n")
print(head(rownames(alignment), 6))

# Inspect the last six sequence identifiers
cat("Last six sequence IDs:\n")
print(tail(rownames(alignment), 6))

# Check for duplicate sequence identifiers
duplicate_check <- anyDuplicated(rownames(alignment))

cat("Duplicate ID check:", duplicate_check, "\n")

# Validate sequence identifier uniqueness
if (duplicate_check == 0) {
  cat("Sequence ID validation: PASSED\n")
} else {
  stop("ERROR: Duplicate sequence identifiers detected.")
}


### Inspect nucleotide composition

# Convert the DNAbin object into a character matrix
alignment_chars <- as.character(alignment)

# Standardise nucleotide characters to lowercase
alignment_chars[] <- tolower(alignment_chars)

# Inspect matrix dimensions and character data type
print(dim(alignment_chars))
print(class(alignment_chars))

# Inspect the first three sequences and twenty alignment positions
print(alignment_chars[1:3, 1:20])

# Count nucleotide characters and gaps
nucleotide_counts <- table(alignment_chars, useNA = "ifany")
print(nucleotide_counts)

# Count missing values
missing_values <- sum(is.na(alignment_chars))
cat("Missing values (NA):", missing_values, "\n")
# Stop the analysis if missing values are detected
if (missing_values != 0) {
  stop("ERROR: Missing values detected in the alignment matrix.")
} else {
  cat("Missing value validation: PASSED\n")
}



### Calculate overall gap percentage

# Calculate the total number of alignment positions
total_positions <- length(alignment_chars)

# Count all gap characters
total_gaps <- sum(alignment_chars == "-")

# Calculate the overall gap percentage
overall_gap_pct <- (total_gaps / total_positions) * 100

# Display overall gap statistics
cat("\nOverall Gap Statistics\n")
cat("----------------------------------------\n")
cat("Total alignment positions:", total_positions, "\n")
cat("Total gaps:", total_gaps, "\n")
cat("Overall gap percentage:", round(overall_gap_pct, 2), "%\n")



### Calculate gap percentage per sequence

# Calculate the percentage of gaps in each sequence
gap_pct_per_sequence <- rowMeans(alignment_chars == "-") * 100

# Display summary statistics
cat("\nGap percentage per sequence:\n")
print(summary(gap_pct_per_sequence))

# Identify the sequence with the highest gap percentage
max_gap_id <- rownames(alignment)[which.max(gap_pct_per_sequence)]

# Identify the sequence with the lowest gap percentage
min_gap_id <- rownames(alignment)[which.min(gap_pct_per_sequence)]

# Display sequence IDs and corresponding gap percentages
cat("Sequence with highest gap percentage:", max_gap_id, "\n")
cat("Highest gap percentage:", round(max(gap_pct_per_sequence), 2), "%\n")

cat("Sequence with lowest gap percentage:", min_gap_id, "\n")
cat("Lowest gap percentage:", round(min(gap_pct_per_sequence), 2), "%\n")


### Calculate gap percentage per alignment site

# Calculate the percentage of gaps in each alignment column
gap_pct_per_site <- colMeans(alignment_chars == "-") * 100

# Display summary statistics
cat("\nGap percentage per alignment site:\n")
print(summary(gap_pct_per_site))

# Count sites according to their gap percentages
gap_free_sites <- sum(gap_pct_per_site == 0)
gapped_sites <- sum(gap_pct_per_site > 0)
high_gap_sites <- sum(gap_pct_per_site >= 50)
all_gap_sites <- sum(gap_pct_per_site == 100)

# Display site counts
cat("Total alignment sites:", length(gap_pct_per_site), "\n")
cat("Gap-free sites:", gap_free_sites, "\n")
cat("Sites containing gaps:", gapped_sites, "\n")
cat("Sites with at least 50% gaps:", high_gap_sites, "\n")
cat("All-gap sites:", all_gap_sites, "\n")


### Identify unambiguous nucleotide positions
valid_bases <- alignment_chars == "a" |
  alignment_chars == "c" |
  alignment_chars == "g" |
  alignment_chars == "t"

# Identify complete alignment sites
complete_sites <- colSums(valid_bases) == nrow(alignment_chars)

# Calculate the number of complete sites
n_complete_sites <- sum(complete_sites)

# Calculate the percentage of complete sites
complete_site_pct <- mean(complete_sites) * 100

# Print complete site statistics
cat("Complete A/C/G/T sites:", n_complete_sites, "\n")
cat("Complete site percentage:", round(complete_site_pct, 2), "%\n")

# Check consistency between gap-free and complete sites
if (gap_free_sites == n_complete_sites) {
  cat("Complete site consistency check: PASSED\n")
} else {
  stop("ERROR: Gap-free and complete site counts differ.")
}