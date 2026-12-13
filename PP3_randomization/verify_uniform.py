#!/usr/bin/env python3
"""Brute force check that the Euler shuffle samples every sequence with the
same kmer counts (and same first word) with equal probability."""
import itertools, os, random, sys
from collections import Counter
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.join(here, "..", "common")]
from shuffle_kmer import shuffle_euler, kmer_counts
from scipy.stats import chisquare
# Use short examples so we can count how often each valid shuffle shows up.
for seq, k, n in [("AACGTTACGAAT", 2, 20000), ("MKVLAAGLLKA", 2, 60000), ("ACGACGTACGA", 3, 20000)]:
    t = kmer_counts(seq, k)
    valid = sorted({"".join(p) for p in set(itertools.permutations(seq))
                    if "".join(p)[:k-1] == seq[:k-1] and kmer_counts("".join(p), k) == t})
    rng = random.Random(1)
    obs = Counter(shuffle_euler(seq, k, rng) for _ in range(n))
    assert set(obs) <= set(valid)
    print(f"{seq} k={k}: {len(valid)} valid sequences, all reached {len(obs) == len(valid)}, "
          f"chi square p = {chisquare([obs[v] for v in valid]).pvalue:.3f}")
