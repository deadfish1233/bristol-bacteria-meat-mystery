# Week 5: inspect the DNA alignment before calculating sequence distances.
library(ape)

input_file <- "data/processed/alignment/dna_alignment.fasta"
alignment <- read.dna(input_file, format = "fasta", as.matrix = TRUE)

stopifnot(
  nrow(alignment) == 100,
  ncol(alignment) > 0,
  anyDuplicated(rownames(alignment)) == 0
)

bases <- as.character(alignment)
bases[] <- tolower(bases)

# Gap percentages use alignment cells as the denominator.
gaps <- bases == "-"
gaps[is.na(gaps)] <- FALSE
gap_pct <- rowMeans(gaps) * 100
site_gaps <- colSums(gaps)

# A complete column contains A, C, G or T in every sample.
# A column containing N can be gap-free without being complete.
complete_sites <- apply(bases, 2, function(site) {
  all(site %in% c("a", "c", "g", "t"))
})

summary_lines <- c(
  paste("Samples:", nrow(bases)),
  paste("Alignment columns:", ncol(bases)),
  paste("Total gaps:", sum(gaps)),
  sprintf("Overall gaps: %.2f%%", mean(gaps) * 100),
  paste("Missing values (NA):", sum(is.na(bases))),
  paste("Gap-free columns:", sum(site_gaps == 0)),
  paste("Gapped columns:", sum(site_gaps > 0)),
  paste("Columns with at least 50% gaps:", sum(site_gaps >= nrow(bases) / 2)),
  paste("All-gap columns:", sum(site_gaps == nrow(bases))),
  paste("Complete A/C/G/T columns:", sum(complete_sites)),
  sprintf("Complete columns: %.2f%%", mean(complete_sites) * 100)
)

out_dir <- "results/alignment"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(summary_lines, file.path(out_dir, "alignment_qc.txt"))

per_sample <- data.frame(
  sample_id = rownames(bases),
  gap_pct = gap_pct
)
write.csv(per_sample, file.path(out_dir, "gap_by_sample.csv"), row.names = FALSE)

print(table(bases, useNA = "ifany"))
cat(summary_lines, sep = "\n")