# 02_clustering.R
# Step 2: pairwise distances, PCoA, k-means + silhouette
# Step 3: select one representative (medoid) per group
library(Biostrings); library(DECIPHER); library(ape)
library(cluster); library(ggplot2)
set.seed(42)   # makes k-means results reproducible

## ---- 1. Read and align (sequences differ in length) ----
seqs <- readDNAStringSet("data/all_sequences.fasta")
length(seqs)            # should be 100
summary(width(seqs))    # range of sequence lengths
aln <- AlignSeqs(seqs, verbose = FALSE)
writeXStringSet(aln, "results/all_aligned.fasta")
dna <- read.dna("results/all_aligned.fasta", format = "fasta")

## ---- 2. Pairwise distances (p-distance) ----
d <- dist.dna(dna, model = "raw", pairwise.deletion = TRUE)
saveRDS(d, "results/distance_matrix.rds")
outlet <- sub("_seq.*", "", labels(d))

## ---- 3. PCoA ----
pc  <- cmdscale(d, k = 10, eig = TRUE)
pct <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
df  <- data.frame(id = labels(d), PC1 = pc$points[, 1],
                  PC2 = pc$points[, 2], outlet = outlet)
axis_x <- paste0("PCo1 (", pct[1], "% of variation)")
axis_y <- paste0("PCo2 (", pct[2], "% of variation)")

# Figure 1: coloured by outlet
p1 <- ggplot(df, aes(PC1, PC2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = axis_x, y = axis_y, colour = "Food outlet") + theme_bw()
print(p1)
ggsave("figures/fig1_pcoa_by_outlet.png", p1, width = 7, height = 5, dpi = 300)

## ---- 4. k-means for k = 2..8, scored by mean silhouette width ----
ks <- 2:8
sil <- sapply(ks, function(k) {
  km <- kmeans(pc$points, centers = k, nstart = 50)
  mean(silhouette(km$cluster, d)[, "sil_width"])
})
sil_table <- data.frame(k = ks, mean_silhouette = round(sil, 3))
print(sil_table)
write.csv(sil_table, "results/silhouette_by_k.csv", row.names = FALSE)

p_sil <- ggplot(sil_table, aes(k, mean_silhouette)) + geom_line() +
  geom_point(size = 3) + labs(x = "Number of clusters (k)",
                              y = "Mean silhouette width") + theme_bw()
print(p_sil)
ggsave("figures/figS1_silhouette.png", p_sil, width = 5, height = 4, dpi = 300)

## ---- 5. Final clustering with the best k ----
best_k <- ks[which.max(sil)]
best_k
km <- kmeans(pc$points, centers = best_k, nstart = 50)
df$group <- factor(km$cluster)

# Figure 2: coloured by inferred group
p2 <- ggplot(df, aes(PC1, PC2, colour = group)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = axis_x, y = axis_y, colour = "Sequence group") + theme_bw()
print(p2)
ggsave("figures/fig2_pcoa_by_group.png", p2, width = 7, height = 5, dpi = 300)

# Which groups occur at which outlets
print(table(Outlet = df$outlet, Group = df$group))
write.csv(df, "results/group_assignments.csv", row.names = FALSE)

## ---- 6. Representatives: medoid of each group ----
dm <- as.matrix(d)
reps <- sapply(split(df$id, df$group), function(ids)
  ids[which.min(rowSums(dm[ids, ids, drop = FALSE]))])
print(reps)
print(width(seqs[reps]))   # confirm they are full length
writeXStringSet(seqs[reps], "results/representatives.fasta")