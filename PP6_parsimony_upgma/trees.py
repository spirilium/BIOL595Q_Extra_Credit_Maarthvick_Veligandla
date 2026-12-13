#!/usr/bin/env python3
"""PP6: parsimony and UPGMA on trees simulated with PP5.

6.1 Parsimony. Fitch's small parsimony algorithm on the true topology: at
    each internal node take the intersection of the children's residue sets
    if it is not empty, otherwise their union and count one change. The sum
    over sites is the estimated tree length, compared with the true number of
    mutations on the tree (all branches below the root of the surviving tree;
    changes on the stem above the root cannot be seen in the leaves).

6.2 UPGMA. Build a UPGMA tree from the observed number of differences between
    leaf sequences, read the pairwise distance between leaves off the tree
    (twice the height of their common ancestor) and compare with the true
    number of mutations between them. The RMS difference over all pairs is
    computed for each tree. As an extra comparison the same is done with
    distances corrected for multiple hits by Kimura's protein formula,
    d = -ln(1 - p - 0.2 p^2) per site.

For each evolutionary distance (50, 100 and 200 PAM by default), 50 random
trees with 20 leaves are simulated and the mean and standard deviation of the
differences are reported, with a one sample t test of whether the mean
difference is zero.

Usage
  python3 trees.py --trees 50 --leaves 20 --length 100 --times 50 100 200 --seed 1
"""
import argparse
import math
import os
import random
import sys

import numpy as np
from scipy.stats import ttest_1samp

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "PP5_evolution"), os.path.join(here, "..", "common")]
from evolve_tree import pam1_from_blosum, simulate, default_rates  # noqa: E402


# parsimony

def fitch_length(tree, seqs):
    """Fitch parsimony length of the (binary) tree for aligned integer sequences."""
    def rec(t):
        sub, _ = t
        if isinstance(sub, str):
            return [{x} for x in seqs[sub]], 0
        kids = [rec(k) for k in sub]
        sets, cost = kids[0][0], kids[0][1]
        for ks, kc in kids[1:]:
            cost += kc
            merged = []
            for a, b in zip(sets, ks):
                inter = a & b
                if inter:
                    merged.append(inter)
                else:
                    merged.append(a | b); cost += 1
            sets = merged
        return sets, cost
    return rec(tree)[1]


def true_length(tree):
    """Sum of mutation counts on all branches below the root."""
    sub, _ = tree

    def rec(t):
        s, m = t
        if isinstance(s, str):
            return m
        return m + sum(rec(k) for k in s)
    return sum(rec(k) for k in sub)


# UPGMA

def upgma(D):
    """Return the matrix of tree (patristic) distances of the UPGMA tree."""
    n = len(D)
    clusters = {i: [i] for i in range(n)}
    dist = {(i, j): float(D[i, j]) for i in range(n) for j in range(i + 1, n)}
    height = {i: 0.0 for i in range(n)}
    T = np.zeros((n, n))
    nxt = n
    while len(clusters) > 1:
        (a, b), d = min(dist.items(), key=lambda x: x[1])
        h = d / 2
        for x in clusters[a]:
            for y in clusters[b]:
                T[x, y] = T[y, x] = 2 * h
        new = clusters[a] + clusters[b]
        for c in list(clusters):
            if c in (a, b):
                continue
            da = dist[(min(a, c), max(a, c))]; db = dist[(min(b, c), max(b, c))]
            dist[(c, nxt)] = (da * len(clusters[a]) + db * len(clusters[b])) / len(new)
        for key in [k for k in dist if a in k or b in k]:
            del dist[key]
        del clusters[a], clusters[b]
        clusters[nxt] = new; height[nxt] = h
        nxt += 1
    return T


def kimura(obs, L):
    p = obs / L
    inner = 1 - p - 0.2 * p * p
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(inner > 0, -np.log(np.clip(inner, 1e-12, None)) * L, np.nan)
    finite = d[np.isfinite(d)]
    return np.where(np.isfinite(d), d, (finite.max() if finite.size else L) * 1.5)


def rms(T, true):
    iu = np.triu_indices(len(T), 1)
    return math.sqrt(np.mean((T[iu] - true[iu]) ** 2))


# main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trees", type=int, default=50)
    ap.add_argument("--leaves", type=int, default=20)
    ap.add_argument("--length", type=int, default=100)
    ap.add_argument("--times", type=int, nargs="+", default=[50, 100, 200])
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--matrix", default=os.path.join(here, "..", "matrices", "BLOSUM62"))
    a = ap.parse_args()

    rng = random.Random(a.seed)
    P1, q = pam1_from_blosum(a.matrix)
    rows = []
    for T in a.times:
        ps, pe = default_rates(T, a.leaves)
        diffs, ratio, r_obs, r_kim = [], [], [], []
        for _ in range(a.trees):
            tree, names, seqs, tD, oD = simulate(a.length, T, a.leaves, ps, pe, P1, q, rng)
            tl, pl = true_length(tree), fitch_length(tree, seqs)
            diffs.append(tl - pl); ratio.append(pl / tl)
            r_obs.append(rms(upgma(oD), tD))
            r_kim.append(rms(upgma(kimura(oD, a.length)), tD))
            rows.append((T, tl, pl, r_obs[-1], r_kim[-1]))
        d = np.array(diffs)
        t = ttest_1samp(d, 0)
        print(f"\n=== {T} PAM, {a.trees} trees, {a.leaves} leaves, {a.length} residues ===")
        print(f"parsimony: true length mean {np.mean([r[1] for r in rows if r[0] == T]):.1f}, "
              f"parsimony length mean {np.mean([r[2] for r in rows if r[0] == T]):.1f}")
        print(f"  true minus parsimony: mean {d.mean():.1f}, sd {d.std(ddof=1):.1f}, "
              f"parsimony recovers {100 * np.mean(ratio):.1f}% of true changes; t = {t.statistic:.1f}, p = {t.pvalue:.1e}")
        print(f"UPGMA RMS difference (tree distance vs true mutations): observed distances mean {np.mean(r_obs):.1f}, "
              f"sd {np.std(r_obs, ddof=1):.1f}; Kimura corrected mean {np.mean(r_kim):.1f}, sd {np.std(r_kim, ddof=1):.1f}")
    with open("results.tsv", "w") as f:
        f.write("pam\ttrue_length\tparsimony_length\tupgma_rms_observed\tupgma_rms_kimura\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.2f}\t{r[4]:.2f}\n")


if __name__ == "__main__":
    main()
