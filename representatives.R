library(ape)

folder <- "D:/pipeline/working_data"
fasta_file <- paste0(folder, "/aligned_clean.fasta")

results <- read.csv(paste0(folder, "/clustering_results.csv"))
dna <- read.dna(fasta_file, format = "fasta")

distance_matrix <- as.matrix(
  dist.dna(dna, model = "raw", pairwise.deletion = TRUE)
)

lines <- readLines(fasta_file)
header_indices <- which(startsWith(lines, ">"))
headers <- sub("^>", "", lines[header_indices])

sequences <- lapply(seq_along(header_indices), function(i) {
  start <- header_indices[i] + 1
  end <- if (i < length(header_indices)) {
    header_indices[i + 1] - 1
  } else {
    length(lines)
  }
  paste(lines[start:end], collapse = "")
})

representative_indices <- integer()

for (cl in sort(unique(results$Cluster))) {
  members <- which(results$Cluster == cl)
  submatrix <- distance_matrix[members, members, drop = FALSE]
  average_distances <- rowMeans(submatrix)
  representative_indices <- c(
    representative_indices,
    members[which.min(average_distances)]
  )
}

representatives <- data.frame(
  Cluster = results$Cluster[representative_indices],
  Sequence = headers[representative_indices],
  Outlet = results$Outlet[representative_indices]
)

write.csv(
  representatives,
  paste0(folder, "/representatives.csv"),
  row.names = FALSE
)

output_lines <- unlist(lapply(representative_indices, function(i) {
  c(
    paste0(">Cluster_", results$Cluster[i], "_", headers[i]),
    sequences[[i]]
  )
}))

writeLines(output_lines, paste0(folder, "/representatives.fasta"))

cat("\nSelected representative sequences:\n")
print(representatives)
cat("\nRepresentative FASTA file created successfully!\n")
