library(ape)
library(cluster)

fasta_file <- "D:/pipeline/working_data/aligned_clean.fasta"

dna <- read.dna(fasta_file, format = "fasta")

cat("Number of sequences:", nrow(dna), "\n")

# Read sequence names directly from the FASTA headers
all_lines <- readLines(fasta_file)
sequence_names <- sub("^>", "", all_lines[grepl("^>", all_lines)])

if (length(sequence_names) != nrow(dna)) {
  stop("The number of FASTA headers does not match the number of sequences.")
}

# Create unique internal names for the analysis
sequence_ids <- sprintf("seq_%03d", seq_len(nrow(dna)))

d <- dist.dna(dna, model = "raw", pairwise.deletion = TRUE)

pcoa <- cmdscale(d, k = 10, eig = TRUE)
coords <- as.data.frame(pcoa$points)
rownames(coords) <- sequence_ids

# Test cluster numbers from 2 to 10
sil_scores <- data.frame(k = 2:10, silhouette = NA_real_)

for (i in 2:10) {
  km <- kmeans(coords, centers = i, nstart = 25)
  sil <- silhouette(km$cluster, d)
  sil_scores$silhouette[sil_scores$k == i] <- mean(sil[, 3])
}

cat("\nSilhouette scores:\n")
print(sil_scores)

best_k <- sil_scores$k[which.max(sil_scores$silhouette)]
cat("\nBest number of clusters:", best_k, "\n")

# Final clustering
final_km <- kmeans(coords, centers = best_k, nstart = 25)

outlets <- sub("^(outlet_[0-9]+)_.*$", "\\1", sequence_names)

results <- data.frame(
  Sequence = sequence_names,
  Outlet = outlets,
  Cluster = final_km$cluster,
  PCoA1 = coords[, 1],
  PCoA2 = coords[, 2]
)

write.csv(results,
          "D:/pipeline/working_data/clustering_results.csv",
          row.names = FALSE)

cat("\nOutlet versus cluster table:\n")
print(table(results$Outlet, results$Cluster))

png("D:/pipeline/working_data/PCoA_plot.png",
    width = 1000, height = 800)

plot(coords[, 1], coords[, 2],
     col = final_km$cluster,
     pch = 19,
     xlab = "PCoA Axis 1",
     ylab = "PCoA Axis 2",
     main = "PCoA of Bacterial Sequences")

legend("topright",
       legend = paste("Cluster", 1:best_k),
       col = 1:best_k,
       pch = 19)

dev.off()

cat("\nPCoA and clustering analysis completed!\n")

