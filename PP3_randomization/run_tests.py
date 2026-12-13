#!/usr/bin/env python3
"""Test PP3 on the real fungal DNA and protein test data. For every k from
1 to 6 and both methods, make 20 shuffled copies and report the mean total
count difference for words of length k, plus how similar the shuffle is to
the original (percent identity, position by position)."""
import os, random, statistics, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, "..", "common"))
from shuffle_kmer import shuffle_euler, shuffle_sample, compare
from seqio import read_fasta

rng = random.Random(42)
sets = {"DNA (3 kb fungal contig)": read_fasta(os.path.join(here, "..", "data", "fungal_dna_3kb.fa"))[0][1],
        "protein (g9, 449 aa)": dict(read_fasta(os.path.join(here, "..", "data", "fungal_proteins.fa")))["g9"]}
print(f"{'data':<26}{'k':>2} {'method':<7}{'mean diff k':>12}{'max diff k':>11}{'mean diff k-1':>20}{'% identity':>11}")
# Check the word counts and how much of the sequence actually moved.
for label, seq in sets.items():
    for k in range(1, 7):
        for name, fn in (("sample", shuffle_sample), ("euler", shuffle_euler)):
            dk, dk1, ident = [], [], []
            for _ in range(20):
                s = fn(seq, k, rng)
                d = compare(seq, s, k)
                dk.append(d[k]); dk1.append(d[k - 1] if k > 1 else d[k])
                ident.append(100 * sum(a == b for a, b in zip(seq, s)) / len(seq))
                if name == "euler":
                    assert d[k] == 0 and len(s) == len(seq) and s[:k-1] == seq[:k-1]
            print(f"{label:<26}{k:>2} {name:<7}{statistics.mean(dk):>12.1f}{max(dk):>11}"
                  f"{statistics.mean(dk1):>20.1f}{statistics.mean(ident):>11.1f}")
