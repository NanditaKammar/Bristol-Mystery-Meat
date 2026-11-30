"""
Step 4: Find ORFs in each representative sequence, select the longest,
and translate it using the bacterial genetic code (NCBI table 11).
"""
from Bio import SeqIO
from Bio.Seq import Seq
import csv

STOPS = {"TAA", "TAG", "TGA"}
MIN_LEN = 300  # minimum ORF length in nucleotides (100 codons)

def find_orfs(seq, min_len=MIN_LEN):
    """Return all ATG...stop ORFs in all six reading frames, longest first."""
    orfs = []
    for strand, s in [("+", seq), ("-", seq.reverse_complement())]:
        s = str(s)
        for frame in range(3):
            i = frame
            while i + 3 <= len(s):
                if s[i:i+3] == "ATG":
                    j = i
                    while j + 3 <= len(s) and s[j:j+3] not in STOPS:
                        j += 3
                    if j + 3 <= len(s) and (j + 3 - i) >= min_len:
                        orfs.append({"length": j + 3 - i, "strand": strand,
                                     "frame": frame + 1, "start": i + 1,
                                     "end": j + 3, "nt": s[i:j+3]})
                    i = j  # skip past this ORF (avoid nested ORFs)
                i += 3
    return sorted(orfs, key=lambda o: o["length"], reverse=True)

summary = []
with open("results/representative_proteins.fasta", "w") as out:
    for group, rec in enumerate(SeqIO.parse("results/representatives.fasta", "fasta"), start=1):
        orfs = find_orfs(rec.seq.upper())
        print(f"\nGroup {group} ({rec.id}, {len(rec.seq)} bp): {len(orfs)} ORFs >= {MIN_LEN} bp")
        for o in orfs[:5]:
            print(f"  {o['length']:>5} bp  strand {o['strand']}  frame {o['frame']}  "
                  f"pos {o['start']}-{o['end']}")
        best = orfs[0]
        protein = str(Seq(best["nt"]).translate(table=11, to_stop=True))
        print(f"  -> selected longest ORF: {len(protein)} aa, starts '{protein[:10]}...'")
        out.write(f">Group{group}_{rec.id}\n{protein}\n")
        summary.append({"group": group, "representative": rec.id,
                        "seq_length_bp": len(rec.seq), "n_orfs": len(orfs),
                        "orf_length_bp": best["length"], "strand": best["strand"],
                        "frame": best["frame"], "start": best["start"],
                        "end": best["end"], "protein_length_aa": len(protein),
                        "second_longest_bp": orfs[1]["length"] if len(orfs) > 1 else 0})

with open("results/orf_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=summary[0].keys())
    w.writeheader(); w.writerows(summary)
print("\nSaved: results/representative_proteins.fasta and results/orf_summary.csv")
