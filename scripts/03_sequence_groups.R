# Step 3 in this repository: identify DNA sequence groups (Week 5).
library(ape)
library(cluster)
library(ggplot2)

dna <- read.dna("data/processed/alignment/dna_alignment.fasta",
                format = "fasta", as.matrix = TRUE)
ids <- rownames(dna)
stopifnot(length(ids) == 100, !anyDuplicated(ids),
          all(grepl("^outlet_[0-9]{2}_seq[0-9]+$", ids)))

# Compare every pair using the same unambiguous sites.
complete <- apply(as.character(dna), 2, function(x) {
  all(tolower(x) %in% c("a", "c", "g", "t"))
})
stopifnot(any(complete))
d <- dist.dna(dna[, complete, drop = FALSE], model = "JC69")
stopifnot(all(is.finite(d)))

# Keep ten axes for clustering. Plot the first two.
pcoa <- cmdscale(d, k = 10, eig = TRUE)
coords <- pcoa$points
stopifnot(ncol(coords) == 10, identical(rownames(coords), ids))
pct <- 100 * pcoa$eig / sum(pcoa$eig[pcoa$eig > 0])

# Score each fit in the same ten-dimensional space used by k-means.
set.seed(123)
k_values <- 2:10
scores <- data.frame(k = k_values, mean_silhouette = NA_real_)
fits <- vector("list", length(k_values))
coord_dist <- dist(coords)

for (i in seq_along(k_values)) {
  fits[[i]] <- kmeans(coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(fits[[i]]$cluster, coord_dist)
  scores$mean_silhouette[i] <- mean(sil[, "sil_width"])
}

best <- which.max(scores$mean_silhouette)
cl <- fits[[best]]$cluster

# Name groups by their smallest original sample number for stable labels.
sample_num <- as.integer(sub("^.*_seq", "", ids))
group_order <- order(tapply(sample_num, cl, min))
samples <- data.frame(sample_id = ids,
                      outlet = sub("_seq[0-9]+$", "", ids),
                      group = factor(paste0("G", match(cl, group_order))),
                      PCoA1 = coords[, 1], PCoA2 = coords[, 2])
counts <- with(samples, table(outlet, group))
stopifnot(nrow(counts) == 8, sum(counts) == 100)

out <- "results/sequence_groups"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.csv(as.matrix(d), file.path(out, "jc69_distances.csv"))
write.csv(scores, file.path(out, "silhouette_by_k.csv"), row.names = FALSE)
write.csv(samples, file.path(out, "sample_groups.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(counts), file.path(out, "outlet_by_group.csv"))

base <- ggplot(samples, aes(PCoA1, PCoA2)) +
  coord_equal() + theme_bw(base_size = 11) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", pct[1]),
       y = sprintf("PCoA 2 (%.1f%%)", pct[2]))

p1 <- base + geom_point(aes(colour = outlet), size = 2, alpha = 0.65) +
  scale_colour_viridis_d(name = "Food outlet", end = 0.9)

p2 <- base + geom_point(aes(colour = group), size = 2, alpha = 0.65) +
  scale_colour_viridis_d(name = "Sequence group", end = 0.9)

ggsave("figures/01_pcoa_outlet.pdf", p1, width = 7, height = 5)
ggsave("figures/02_pcoa_group.pdf", p2, width = 7, height = 5)

summary_lines <- c(paste("Complete sites:", sum(complete)),
                   paste("Sequence pairs:", length(d)),
                   paste("Selected k:", scores$k[best]),
                   sprintf("Mean silhouette: %.4f", scores$mean_silhouette[best]),
                   sprintf("First 10 axes: %.2f%% of positive inertia", sum(pct[1:10])))
writeLines(summary_lines, file.path(out, "summary.txt"))
capture.output(sessionInfo(), file = file.path(out, "R_sessionInfo.txt"))
cat(summary_lines, sep = "\n")
print(counts)