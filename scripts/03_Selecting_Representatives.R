# =============================================================
# 03_select_representatives.R
# Step 3: choosing one representative sequence for each group
# Input : combined/all_sequences.fasta, results/sequence_groups.csv (Step 2)
# Output displayed as: results/representatives.fasta, results/representatives.csv
# =============================================================

library(Biostrings)


# ---- 1. Loading the sequences and the groups from Step 2 ----

seqs <- readDNAStringSet("combined/all_sequences.fasta")
meta <- read.csv("results/sequence_groups.csv")
names(seqs) <- meta$id


# ---- 2. Figuring out which sequences are complete genes? ----

seq_text <- as.character(seqs)
first3   <- substr(seq_text, 1, 3)                                  # first codon
last3    <- substr(seq_text, nchar(seq_text) - 2, nchar(seq_text))  # last codon

has_start    <- first3 %in% c("ATG", "GTG", "TTG")   # bacterial start codons
has_stop     <- last3  %in% c("TAA", "TAG", "TGA")   # stop codons
whole_codons <- nchar(seq_text) %% 3 == 0            # length divisible by 3

meta$complete <- has_start & has_stop & whole_codons
table(meta$group, meta$complete)                     # complete sequences per group


# ---- 3. How central is each sequence within its group? ----

# Same 4-mer distances as Step 2
kmers <- oligonucleotideFrequency(seqs, width = 4)
kmers <- kmers / rowSums(kmers)
dist_matrix <- as.matrix(dist(kmers))

# Average distance from each sequence to the others in its group
meta$mean_dist <- NA
for (i in 1:nrow(meta)) {
  same_group <- meta$group == meta$group[i]
  meta$mean_dist[i] <- mean(dist_matrix[i, same_group])
}


# ---- 4. Picking one representative per group ----

# For each group: keep only complete sequences, then take the most central one
reps <- data.frame()
for (g in sort(unique(meta$group))) {
  candidates <- meta[meta$group == g & meta$complete, ]
  best       <- candidates[which.min(candidates$mean_dist), ]
  reps       <- rbind(reps, best)
}
reps[, c("group", "id", "outlet", "GC", "sil", "mean_dist")]


# ---- 5. Saving the results ----

rep_seqs <- seqs[reps$id]
names(rep_seqs) <- paste0("group", reps$group, "_", reps$id)
writeXStringSet(rep_seqs, "results/representatives.fasta")
write.csv(reps, "results/representatives.csv", row.names = FALSE)