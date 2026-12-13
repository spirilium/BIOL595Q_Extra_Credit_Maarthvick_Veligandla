#!/usr/bin/env python3
"""Remove DNA training windows that align to another window at > 50%
identity (checked on the 60 pairs sharing the most 10 letter words) and
report a chance baseline from shuffled windows."""
import os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "common"), os.path.join(here, "..", "PP3_randomization")]
from check_similarity import identity, top_pairs
from seqio import read_fasta, write_fasta, read_matrix
from shuffle_kmer import shuffle_euler
DNA = read_matrix(os.path.join(here, "..", "matrices", "DNA_5_4"))
recs = read_fasta(os.path.join(here, "dna_train.fa")); D = [s for _, s in recs]
drop = set()
# Check the most similar windows first since these are likely duplicates.
for a, b in top_pairs(D, 10, 60):
    if a in drop or b in drop: continue
    if identity(D[a], D[b], DNA, 10, 2) > 50: drop.add(b)
rng = random.Random(1)
base = [identity(D[i], shuffle_euler(D[j], 1, rng), DNA, 10, 2) for i, j in (rng.sample(range(len(D)), 2) for _ in range(10))]
write_fasta([r for i, r in enumerate(recs) if i not in drop], os.path.join(here, "dna_train.fa"))
print(f"dropped {len(drop)} windows, {len(D) - len(drop)} kept; chance identity vs shuffled windows: mean {sum(base)/len(base):.1f}%, max {max(base):.1f}%")
