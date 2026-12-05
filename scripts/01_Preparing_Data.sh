#!/usr/bin/env bash
# =============================================================
# Step 1: Preparing the data
# Copying every FASTA file into one folder called "combined",
# adding the outlet name to each header:
#     >seq001   becomes   >seq001|outlet_08
# =============================================================

set -e    # stop if any command fails

# 1. Making an empty folder for the output
mkdir -p combined
rm -f combined/*.fasta

# 2. Going through each outlet folder
for folder in sequences_by_outlet/outlet_*; do
    outlet=$(basename "$folder")              # e.g. outlet_08

    # 3. Going through each FASTA file in that folder
    for file in "$folder"/*.fasta; do
        name=$(basename "$file")              # e.g. seq001.fasta
        header=$(head -n 1 "$file")           # first line, e.g. >seq001

        echo "$header|$outlet"   >  "combined/$name"   # new header with outlet
        tail -n +2 "$file"       >> "combined/$name"   # then the DNA sequence
    done
done

# 4. Joining all 100 sequences into one file 
cat combined/seq*.fasta > combined/all_sequences.fasta

# 5. Checking the result
echo "Files copied:               $(ls combined/seq*.fasta | wc -l)"
echo "Sequences in combined file: $(grep -c '>' combined/all_sequences.fasta)"
echo "Sequences per outlet:"
grep '>' combined/all_sequences.fasta | cut -d'|' -f2 | sort | uniq -c