#!/usr/bin/env python3
"""Checks for PP5.
1. The derived one PAM matrix changes 1% of residues per step: theory and a
   simulated lineage.
2. Expected percent identity after n PAM steps compared with the commonly
   quoted Dayhoff values (about 50% identity near 80 PAM, about 20% near 250).
3. In simulated trees the true pairwise mutation counts equal the sum of
   Newick branch lengths on the path between the two leaves."""
import os, random, re, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from evolve_tree import pam1_from_blosum, simulate, default_rates, newick
P1, q = pam1_from_blosum(os.path.join(here, "..", "matrices", "BLOSUM62"))
print(f"expected change per PAM step: {100 * (1 - np.sum(q * np.diag(P1))):.3f}%")
rng = np.random.default_rng(1); cum = np.cumsum(P1, axis=1)
s = rng.choice(20, size=2000, p=q); changes = 0
# Check the mutation rate over repeated draws.
for _ in range(500):
    new = np.minimum((rng.random(len(s))[:, None] > cum[s]).sum(axis=1), 19); changes += (new != s).sum(); s = new
print(f"simulated: {100 * changes / (2000 * 500):.3f}% of residues changed per step (2000 residues, 500 steps)")
for n in (80, 100, 250):
    print(f"expected identity after {n} PAM: {100 * np.sum(q * np.diag(np.linalg.matrix_power(P1, n))):.1f}%")
r = random.Random(2); bad = 0
for _ in range(10):
    tree, names, seqs, tD, oD = simulate(100, 100, 12, *default_rates(100, 12), P1, q, r)
    nw = newick(tree)
    # parse branch lengths back from the Newick string and recompute one random pair
    import itertools
    def parse(s):
        tokens = re.findall(r"\(|\)|,|:|[^(),:;]+", s); i = 0
        def node():
            nonlocal i
            if tokens[i] == "(":
                i += 1; kids = [node()]
                while tokens[i] == ",": i += 1; kids.append(node())
                i += 1
            else:
                kids = tokens[i]; i += 1
            i += 1; length = int(tokens[i]); i += 1
            return (kids, length)
        return node()
    t = parse(nw.rstrip(";"))
    def all_pairs(t):
        k, l = t
        if isinstance(k, str): return {k: 0}, {}
        res, pairs = {}, {}
        subs = [all_pairs(c) for c in k]
        for (d, p), c in zip(subs, k):
            pairs.update(p)
        dd = [{x: v + c[1] for x, v in d.items()} for (d, p), c in zip(subs, k)]
        for a_, b_ in itertools.combinations(range(len(dd)), 2):
            for x, vx in dd[a_].items():
                for y, vy in dd[b_].items(): pairs[(x, y)] = pairs[(y, x)] = vx + vy
        for d in dd: res.update(d)
        return res, pairs
    _, pairs = all_pairs((t[0], 0))
    for i, x in enumerate(names):
        for j, y in enumerate(names):
            if i < j and pairs[(x, y)] != tD[i, j]: bad += 1
print(f"Newick path lengths disagree with the true distance table for {bad} pairs (10 trees)")
