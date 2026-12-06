# Bristol Mystery Meat

In this project I analysed 100 bacterial DNA sequences from 8 food outlets in a simulated food-poisoning outbreak in Bristol. 
I found five groups of bacteria. 
One of them, *Staphylococcus aureus*, a known cause of food poisoning, only showed up at outlets 01 and 02.

## What's in this repo
- `sequences_by_outlet/` – The original data: 100 DNA sequences in 8 outlet folders.
- `scripts/` – The code for each step, numbered in the order to run them.
- `blast_reports/` – All the BLASTP results for each group, downloaded from NCBI.
- `reference_sequences/` – All the reference proteins I chose for each group, plus the *E. coli* outgroup.
- `results/` – The figures, tables and alignment are stored here.

## What you need
- R (RStudio) with Biostrings, ggplot2, cluster, msa, phangorn and ape
- Python (Anaconda / JupyterNotebooks / VS Code) with Biopython and pandas
- Bash (macOS Terminal)

## How to run it
Run everything from the `mystery_meat` folder, in this order:

1. `bash scripts/01_Preparing_Data.sh` – Puts all 100 sequences into one file and adds the outlet name to each header (e.g. `>seq001|outlet_08`).
2. `scripts/02_Identifying_Groups.R` (RStudio) – Compares the sequences using 4-letter DNA word counts, makes the PCoA plots (Figures 1 and 2) and splits the sequences into 5 groups with k-means.
3. `scripts/03_Selecting_Representatives.R` – Picks one complete, central sequence from each group.
4. `scripts/04_Predicting_ORFs.ipynb` (Jupyter) – It finds the gene in each representative and translates it into protein. 
    If GitHub doesn't show the notebook, open it here: https://nbviewer.org/github/NanditaKammar/Bristol-Mystery-Meat/blob/main/scripts/04_Predicting_ORFs.ipynb .
5. BLASTP on the NCBI website (see below).
6. `scripts/05_Alignment_and_Phylogenetic_Tree.R` – It aligns the proteins and builds the rooted tree (Figure 3).

Each script reads the files saved by the step before it, so they need to be run in order.

## Settings I used
- Step 2: 4-mer frequencies, Euclidean distance, k-means with K = 5 (`nstart = 50`, `set.seed(42)`).
- Step 3: representative = Complete gene (start codon, stop codon, length divisible by 3) closest to the centre of its group.
- Step 4: 6 reading frames, start codons ATG/GTG/TTG, bacterial codon table 11, minimum 100 amino acids.
- Step 5: BLASTP against ClusteredNR to get more taxonomic breadth, which is what the assignlemt brief wanted.
- Steps 6–7: Clustal Omega alignment, LG protein distances, neighbour-joining tree, 500 bootstraps, rooted on *E. coli* .

## Steps I did by hand
- **BLASTP:** I pasted each of my 5 proteins into NCBI BLASTP one at a time and saved the results as "Clusters Table (CSV)" in `blast_reports/`. All five came out as RpoB (RNA polymerase beta subunit), a gene commonly used to identify bacteria.
- **References:** I picked 4 per group, going from close to more distant relatives (same species → same genus → same family → same order), so my tree would show a range of relatedness.
                  And only used full-length RpoB hits from named species and didn't repeat any species. 
                  I downloaded them from NCBI Protein as FASTA as a cluster to store them eaisly in folders instead of doing them individually.
- **Outgroup:** I chose *E. coli* RpoB (NP_418414.1). It's the same protein but from a different phylum to all five of my groups, so it can root the tree. 
                I downloaded it with:
               `curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=NP_418414.1&rettype=fasta&retmode=text" -o reference_sequences/outgroup.fasta`

## Why I chose these tools
- I used **Bash** for Step 1 because it was just copying files and editing headers.
- I grouped the sequences with **k-mer counts instead of an alignment** because they're quick for 100 sequences and still work when some sequences are incomplete.
- I went with **K = 5, not K = 2**. The silhouette score was highest at K = 2, but that only split GC-rich from GC-poor sequences. K = 5 was a second peak, my PCoA showed the large cloud was really two groups, and BLAST and the tree later confirmed I had five different genera.
- I **changed the practical's ORF code** to search all 6 frames and accept GTG and TTG as start codons. This turned out to matter: none of my five genes starts with ATG.
- I built the tree with **NJ, LG distances and bootstrapping** because it's a standard, fast way to make a protein tree with branch support. With more time, I'd check it with a maximum-likelihood tree.

## Problems I ran into
- macOS blocked access to my Desktop, so I moved the project to my home folder.
- Biopython wasn't installed in Anaconda. I fixed it with `%pip3 install biopython` and a kernel restart.
- BLAST's "Hit Table" download had no species names, so I used the "Clusters Table" instead.
- My outgroup file downloaded broken from the browser, so I downloaded it again with `curl`.
- `msaConvert` only works for DNA, so I read my protein alignment with `read.phyDat(type = "AA")`.
- Jupyter's hidden backup files got uploaded to GitHub, so I removed them and added them to `.gitignore`.

## Limitations
- I only used one gene (RpoB) and one representative per group. This identifies species, but it can't show whether the *S. aureus* at outlets 01 and 02 is the same strain, or whether it carries toxin genes.
- Groups 2 and 3 have no very close match in the database, so I could only identify them to genus and family level.

## Use of AI
I used Claude (an AI assistant by Anthropic) to:
- Help me understand the assessment instructions.
- Write and simplify parts of the code, which I then ran and checked.
- Draft the wording of this README, which I edited.

## Author
Nandita Disha Narayan Kammar