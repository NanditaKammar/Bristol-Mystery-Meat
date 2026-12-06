# =============================================================
# 05_alignment_&_phylogenetic_tree.R
# Step 6: aligning all the protein sequences
# Step 7: building a family tree, root it on E. coli, and save Figure 3
# =============================================================

library(Biostrings)   # reads protein FASTA files
library(msa)          # does the alignment
library(phangorn)     # builds the tree and runs the bootstrap
library(ape)          # roots and draws the tree
set.seed(42)          # same results every time


# ---- STEP 6: reading all 26 sequences --------------------------

# Our 5 representative proteins (from Step 4)
reps <- readAAStringSet("results/representative_proteins.fasta")

# Giving them clear names for the tree (same order as the file: group 1 to 5)
names(reps) <- c("GROUP 1 seq068 - outlets 01 and 02 only",
                 "GROUP 2 seq001 - all 8 outlets",
                 "GROUP 3 seq043 - 7 outlets",
                 "GROUP 4 seq052 - all 8 outlets",
                 "GROUP 5 seq047 - 6 outlets")

# The 20 reference proteins + the E. coli outgroup (from Step 5)
ref_files <- list.files("reference_sequences", pattern = "fasta", full.names = TRUE)
refs <- readAAStringSet(ref_files)

# Shortening the long NCBI names to "Species name + accession number"
species   <- sub(".*\\[(.*)\\].*", "\\1", names(refs))   # the text inside [ ]
accession <- sub(" .*", "", names(refs))                  # the first word
names(refs) <- paste(species, accession)

# Putting them all together and checking
all_seqs <- c(reps, refs)
length(all_seqs)      # should say 26
names(all_seqs)       # checking the names look sensible


# ---- STEP 6: aligning the sequences ----------------------------

alignment <- msa(all_seqs, method = "ClustalOmega")
alignment
writeXStringSet(as(alignment, "AAStringSet"), "results/alignment.fasta")


# ---- STEP 7: building the phylo tree ---------------------------------

# Converting the alignment into the format phangorn needs
aligned <- read.phyDat("results/alignment.fasta", format = "fasta", type = "AA")

# How different is each pair of proteins? (LG = standard protein model)
distances <- dist.ml(aligned, model = "LG")

# Building the tree with neighbour joining
tree <- NJ(distances)

# Bootstrap: rebuild the tree 500 times from resampled data,
# to see how often each branch comes back (= how confident we are)
boot_trees <- bootstrap.phyDat(aligned, function(x) NJ(dist.ml(x, model = "LG")), bs = 500)


# ---- STEP 7: rooting the tree on E. coli -----------------------

ecoli <- grep("Escherichia", tree$tip.label, value = TRUE)   # find the E. coli tip
tree_rooted <- root(tree, outgroup = ecoli, resolve.root = TRUE)
tree_rooted <- ladderize(tree_rooted)                        # tidier layout

# Adding bootstrap support (%) to each branch point
support <- prop.clades(tree_rooted, boot_trees, rooted = FALSE)
tree_rooted$node.label <- round(support / 5)                 # out of 500 -> %


# ---- STEP 7: drawing and saving Figure 3 -------------------------

# Our representatives in red bold, references in black italics
is_ours    <- grepl("GROUP", tree_rooted$tip.label)
tip_colour <- ifelse(is_ours, "red", "black")
tip_style  <- ifelse(is_ours, 2, 3)          # 2 = bold, 3 = italic

png("results/fig3_rooted_tree.png", width = 3200, height = 2600, res = 300)
plot(tree_rooted, tip.color = tip_colour, font = tip_style, cex = 0.7, underscore = TRUE,
     x.lim = 1.7 * max(node.depth.edgelength(tree_rooted)))
nodelabels(tree_rooted$node.label, frame = "none", cex = 0.5, adj = c(1.2, -0.5))
add.scale.bar()
dev.off()

# Quick look in RStudio's Plots tab
plot(tree_rooted, tip.color = tip_colour, font = tip_style, cex = 0.6, underscore = TRUE)