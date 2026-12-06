library(ape)

out <- "results/phylogeny"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# Read the aligned FASTA, keeping the original identifiers.
lines <- trimws(readLines("results/protein_alignment/rpob_aligned.fasta"))
lines <- lines[nzchar(lines)]
starts <- which(startsWith(lines, ">"))
ends <- c(starts[-1] - 1L, length(lines))
ids <- substring(lines[starts], 2)
seqs <- character(length(ids))
for (i in seq_along(ids)) {
  seqs[i] <- toupper(paste(lines[(starts[i] + 1):ends[i]], collapse = ""))
}
stopifnot(length(ids) == 26, !anyDuplicated(ids), length(unique(nchar(seqs))) == 1)
aa <- do.call(rbind, strsplit(seqs, ""))
rownames(aa) <- ids

# Compare all pairs over the same set of standard amino-acid columns.
standard <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
keep <- apply(aa, 2, function(column) all(column %in% standard))
stopifnot(any(keep))
sites <- aa[, keep, drop = FALSE]
n <- length(ids)
d <- matrix(0, n, n, dimnames = list(ids, ids))
for (i in 2:n) {
  for (j in seq_len(i - 1)) {
    d[i, j] <- mean(sites[i, ] != sites[j, ])
    d[j, i] <- d[i, j]
  }
}

# Keep stable IDs in the Newick file; use readable labels in the PDF.
refs <- read.csv("results/references/selected_references.csv")
ref_id <- paste(refs$group, refs$accession, sep = "_")
sample_id <- ids[grepl("^G[1-5]_outlet_", ids)]
og <- "outgroup_P0A8V2.1"
stopifnot(length(sample_id) == 5, !anyDuplicated(ref_id),
          og %in% ref_id, setequal(ids, c(sample_id, ref_id)))

tree <- nj(as.dist(d))
tree <- ladderize(root(tree, outgroup = og, resolve.root = TRUE))
stopifnot(is.rooted(tree), setequal(tree$tip.label, ids))
write.tree(tree, file = file.path(out, "rpob_rooted.nwk"))
write.csv(d, file.path(out, "protein_p_distances.csv"))

labels <- setNames(ids, ids)
labels[sample_id] <- paste("Sample", sample_id)
labels[ref_id] <- paste(refs$scientific_name, refs$accession, sep = " | ")
labels[og] <- paste("Outgroup:", labels[og])
display <- tree
display$tip.label <- unname(labels[tree$tip.label])
# Mark project samples and the outgroup by both colour and shape.
sample_tips <- which(tree$tip.label %in% sample_id)
outgroup_tip <- which(tree$tip.label == og)
stopifnot(length(sample_tips) == 5, length(outgroup_tip) == 1)

blue <- "#0057B8"
red <- "#B2182B"

colours <- rep("grey20", length(tree$tip.label))
colours[sample_tips] <- blue
colours[outgroup_tip] <- red

pdf("figures/03_rpob_tree.pdf", width = 15, height = 9,
    useDingbats = FALSE)

plot(display,
     tip.color = colours,
     font = 1,
     cex = 0.84,
     label.offset = 0.004,
     edge.color = "grey30",
     main = "RpoB protein tree",
     no.margin = FALSE)

tiplabels(tip = sample_tips, pch = 16, col = blue, cex = 1.25)
tiplabels(tip = outgroup_tip, pch = 17, col = red, cex = 1.45)

legend("bottomright",
       legend = c("Project representative", "Outgroup"),
       pch = c(16, 17),
       col = c(blue, red),
       pt.cex = 1.25,
       cex = 0.85,
       bty = "n")

axisPhylo()
dev.off()

report <- c(paste("Tips:", n),
            paste("Alignment columns:", ncol(aa)),
            paste("Columns used:", sum(keep)),
            "Method: neighbour joining on amino-acid p-distances",
            paste("Outgroup:", og),
            paste("Negative branch lengths:", sum(tree$edge.length < -1e-10)),
            "Branch support was not estimated.")
writeLines(report, file.path(out, "tree_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
cat(report, sep = "\n")