#!/usr/bin/env python3
"""Bonus comparison: constant probability (geometric waiting times) versus
gamma waiting times (shape 3, same means). 50 trees of 10 leaves at 100 PAM
each; reports the mean true distance between leaves and the spread of
terminal branch lengths."""
import os, random, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from evolve_tree import pam1_from_blosum, simulate, default_rates
P1, q = pam1_from_blosum(os.path.join(here, "..", "matrices", "BLOSUM62"))
# Change how long a lineage waits between events and compare the trees.
for label, shape in (("constant probability", None), ("gamma, shape 3", 3.0)):
    rng = random.Random(5); dist, term = [], []
    for _ in range(50):
        tree, names, seqs, tD, oD = simulate(100, 100, 10, *default_rates(100, 10), P1, q, rng, shape)
        dist.append(tD[np.triu_indices(10, 1)].mean())
        def terms(t):
            s, m = t
            if isinstance(s, str): return [m]
            return sum((terms(k) for k in s), [])
        tl = terms((tree[0], 0)); term.append(np.std(tl) / np.mean(tl))
    print(f"{label}: mean true distance between leaves {np.mean(dist):.1f} (sd {np.std(dist, ddof=1):.1f}); "
          f"coefficient of variation of terminal branches {np.mean(term):.2f}")
