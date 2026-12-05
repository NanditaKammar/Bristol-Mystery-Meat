# =============================================================
# 02_identify_groups.R
# Step 2: Identifying sequence groups
#   pairwise k-mer distances -> PCoA -> k-means -> silhouette
# Input : combined/all_sequences.fasta   (made by 01_prepare_data.sh)
# Output displayed asz: results/fig1_pcoa_by_outlet.png, results/figS1_silhouette.png,
#         results/fig2_pcoa_by_group.png, results/sequence_groups.csv
# =============================================================

# 0. Setup ----
library(Biostrings)   # read FASTA, count k-mers
library(ggplot2)      # plots
library(cluster)      # silhouette analysis
dir.create("results", showWarnings = FALSE)

# 2.1 Reading sequences and outlet labels ----

seqs <- readDNAStringSet("combined/all_sequences.fasta")
meta <- data.frame(
  id     = sub("\\|.*", "", names(seqs)),
  outlet = sub(".*\\|", "", names(seqs)),
  GC     = letterFrequency(seqs, "GC", as.prob = TRUE)[, 1]
)

# 2.2 Pairwise distances ----
# 4-mer frequency profiles (proportions, so sequence length doesn't matter),
# then Euclidean distance between every pair of sequences
kmers <- oligonucleotideFrequency(seqs, width = 4)
kmers <- kmers / rowSums(kmers)
rownames(kmers) <- meta$id
dist_mat <- dist(kmers)

# 2.3 Principal coordinates analysis (PCoA) ----
pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
pct  <- round(100 * pcoa$eig / sum(pcoa$eig[pcoa$eig > 0]), 1)  # % variation per axis
meta$PCo1 <- pcoa$points[, 1]
meta$PCo2 <- pcoa$points[, 2]
cor(meta$PCo1, meta$GC)    # PCo1 vs GC content (r = -0.996)

# 2.4 Figure 1: PCoA coloured by food outlet ----
fig1 <- ggplot(meta, aes(PCo1, PCo2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = paste0("PCo1 (", pct[1], "%)"), y = paste0("PCo2 (", pct[2], "%)"),
       colour = "Food outlet") +
  theme_bw()
fig1
ggsave("results/fig1_pcoa_by_outlet.png", fig1, width = 7, height = 5, dpi = 300)

# 2.5-2.6 k-means for K = 2-10, scored by average silhouette width ----
set.seed(42)          # k-means uses random starts; fixed seed = reproducible
sil <- sapply(2:10, function(K) {
  km <- kmeans(kmers, centers = K, nstart = 50)
  mean(silhouette(km$cluster, dist_mat)[, "sil_width"])
})
sil_df <- data.frame(K = 2:10, silhouette = round(sil, 3))
sil_df

figS1 <- ggplot(sil_df, aes(K, silhouette)) +
  geom_line() + geom_point(size = 3) +
  scale_x_continuous(breaks = 2:10) +
  labs(x = "Number of groups (K)", y = "Average silhouette width") +
  theme_bw()
figS1
ggsave("results/figS1_silhouette.png", figS1, width = 6, height = 4, dpi = 300)

# 2.7 Final clustering (K = 5) and Figure 2 ----
# K = 5: local silhouette peak + distinct GC content per group (see report)
set.seed(42)
km <- kmeans(kmers, centers = 5, nstart = 50)
meta$group <- factor(km$cluster)
meta$sil   <- silhouette(km$cluster, dist_mat)[, "sil_width"]

fig2 <- ggplot(meta, aes(PCo1, PCo2, colour = group)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = paste0("PCo1 (", pct[1], "%)"), y = paste0("PCo2 (", pct[2], "%)"),
       colour = "Sequence group") +
  theme_bw()
fig2
ggsave("results/fig2_pcoa_by_group.png", fig2, width = 7, height = 5, dpi = 300)

# 2.8 Comparing groups with outlets ----
table(meta$group, meta$outlet)                               # rows = groups, columns = outlets
aggregate(cbind(GC, sil) ~ group, data = meta, FUN = mean)   # mean GC and silhouette per group
write.csv(meta, "results/sequence_groups.csv", row.names = FALSE)