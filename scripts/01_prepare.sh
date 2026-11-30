#!/bin/bash
# Combine all outlet FASTA files into one file, adding the outlet name to each header
mkdir -p data/combined
for dir in data/sequences_by_outlet/outlet_*/; do
  outlet=$(basename "$dir")
  for f in "$dir"*.fasta; do
    sed "s/^>/>${outlet}_/" "$f" > "data/combined/${outlet}_$(basename "$f")"
  done
done
cat data/combined/*.fasta > data/all_sequences.fasta
echo "Number of sequences:"
grep -c '>' data/all_sequences.fasta
