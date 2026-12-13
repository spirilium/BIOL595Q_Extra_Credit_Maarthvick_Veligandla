#!/usr/bin/env python3
"""P7: rearrange a tree by rotating internal nodes so that the distance
between adjacent leaves is minimized.

Data. PP5 (PAM1 evolution) is not done, so test trees are made here: a random
binary tree with N leaves is grown by repeatedly splitting a random leaf,
each branch gets an exponential number of mutations, and a real protein (gene
g9 from the BP4 fungal genome, 449 aa) is evolved down the tree. A mutation
replaces a random residue i by j with probability proportional to the
BLOSUM62 target frequency p(i, j), j != i. The target frequencies are those
implied by the matrix, p(i,j) = q_i q_j 2^(s_ij / 2), with q solved from the
matrix itself. The sequences stay aligned because there are no indels.

Distance. d(x, y) = 1 - S(x, y) / ((S(x, x) + S(y, y)) / 2), where S is the
ungapped BLOSUM62 score of the aligned sequences.

Objective. Sum of d over neighbouring leaves in the drawn leaf order.

Methods
  greedy  hill climbing: visit internal nodes in random order and rotate a
          node whenever that lowers the cost; repeat until no rotation helps.
  ga      genetic algorithm on the vector of rotation bits: tournament
          selection, uniform crossover, bit flip mutation, elitism.
  optimal exact optimal leaf ordering by dynamic programming
          (Bar-Joseph et al. 2001), used to judge how close the others get.

Usage
  python3 tree_arrange.py --taxa 50 --reps 20 --seed 1 --draw
"""
import argparse
import math
import os
import random
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from seqio import read_fasta, read_matrix  # noqa: E402

AA = "ARNDCQEGHILKMFPSTWYV"


# matrix

def blosum_arrays(path):
    m = read_matrix(path)
    S = np.array([[m[a][b] for b in AA] for a in AA], dtype=float)
    E = 2.0 ** (S / 2.0)                    # BLOSUM62 is in half bit units
    q = np.linalg.solve(E, np.ones(len(AA)))  # sum_j q_j 2^(s_ij/2) = 1
    q = np.clip(q, 1e-6, None); q /= q.sum()
    P = q[:, None] * q[None, :] * E
    P /= P.sum()
    R = P.copy(); np.fill_diagonal(R, 0)
    R /= R.sum(axis=1, keepdims=True)       # replacement probabilities i -> j
    return S, q, R


# tree

class Node:
    __slots__ = ("left", "right", "leaf", "name", "length", "seq")

    def __init__(self, leaf=None, name=None):
        self.left = self.right = None
        self.leaf, self.name, self.length, self.seq = leaf, name, 0, None


def random_tree(n, rng, mean_branch):
    root = Node()
    leaves = [root]
    while len(leaves) < n:
        v = leaves.pop(rng.randrange(len(leaves)))
        v.left, v.right = Node(), Node()
        leaves += [v.left, v.right]
    for i, v in enumerate(leaves):
        v.leaf, v.name = i, f"T{i + 1}"
    stack = [root]
    while stack:
        v = stack.pop()
        for c in (v.left, v.right):
            if c is not None:
                c.length = max(1, int(round(rng.expovariate(1 / mean_branch))))
                stack.append(c)
    return root, leaves


def evolve(root, root_seq, R, rng):
    idx = {a: i for i, a in enumerate(AA)}
    cum = np.cumsum(R, axis=1)
    root.seq = [idx[c] for c in root_seq if c in idx]
    stack = [root]
    while stack:
        v = stack.pop()
        for c in (v.left, v.right):
            if c is None:
                continue
            s = list(v.seq)
            for _ in range(c.length):
                k = rng.randrange(len(s))
                s[k] = int(np.searchsorted(cum[s[k]], rng.random(), side="right"))
            c.seq = s
            stack.append(c)


def internal_nodes(root):
    out, stack = [], [root]
    while stack:
        v = stack.pop()
        if v.leaf is None:
            out.append(v); stack += [v.left, v.right]
    return out


def leaf_order(root, flips=None):
    """Leaf order with optional rotation bits (dict node id -> bool)."""
    order, stack = [], [root]
    while stack:
        v = stack.pop()
        if v.leaf is not None:
            order.append(v.leaf); continue
        a, b = v.left, v.right
        if flips and flips.get(id(v)):
            a, b = b, a
        stack += [b, a]          # a is visited first
    return order


def newick(v, flips=None):
    if v.leaf is not None:
        return f"{v.name}:{v.length}"
    a, b = (v.right, v.left) if flips and flips.get(id(v)) else (v.left, v.right)
    return f"({newick(a, flips)},{newick(b, flips)}):{v.length}"


# distance

def distance_matrix(leaves, S):
    X = np.array([l.seq for l in leaves])
    n = len(leaves)
    self_s = np.array([S[x, x].sum() for x in X])
    D = np.zeros((n, n))
    for i in range(n):
        sc = S[X[i][None, :], X].sum(axis=1)
        D[i] = 1 - sc / ((self_s[i] + self_s) / 2)
    np.fill_diagonal(D, 0)
    return D


# sum of distances between neighboring leaves
def cost(order, D):
    return float(sum(D[a, b] for a, b in zip(order, order[1:])))


# methods

# hill climbing: keep a flip only if it lowers the cost
def greedy(root, D, rng, start=None):
    nodes = internal_nodes(root)
    flips = dict(start or {})
    best = cost(leaf_order(root, flips), D)
    improved = True
    while improved:
        improved = False
        rng.shuffle(nodes)
        for v in nodes:
            flips[id(v)] = not flips.get(id(v), False)
            c = cost(leaf_order(root, flips), D)
            if c < best - 1e-12:
                best, improved = c, True
            else:
                flips[id(v)] = not flips[id(v)]
    return flips, best


def genetic(root, D, rng, pop=100, gens=300, pmut=None, tour=3, elite=2):
    nodes = internal_nodes(root)
    L = len(nodes)
    pmut = pmut if pmut is not None else 1.0 / L

    def fit(bits):
        return cost(leaf_order(root, {id(v): b for v, b in zip(nodes, bits)}), D)

    P = [[rng.random() < 0.5 for _ in range(L)] for _ in range(pop)]
    F = [fit(b) for b in P]
    history = []
    for g in range(gens):
        ranked = sorted(range(pop), key=lambda i: F[i])
        history.append(F[ranked[0]])
        new = [P[i][:] for i in ranked[:elite]]
        while len(new) < pop:
            a = min(rng.sample(range(pop), tour), key=lambda i: F[i])
            b = min(rng.sample(range(pop), tour), key=lambda i: F[i])
            child = [P[a][k] if rng.random() < 0.5 else P[b][k] for k in range(L)]
            child = [not x if rng.random() < pmut else x for x in child]
            new.append(child)
        P = new
        F = [fit(b) for b in P]
    i = min(range(pop), key=lambda i: F[i])
    return {id(v): b for v, b in zip(nodes, P[i])}, F[i], history


def optimal(root, D):
    """Exact optimal leaf ordering (Bar-Joseph et al. 2001), O(n^4) version.
    M[v][(i, j)] = best cost of subtree v drawn with leftmost leaf i and
    rightmost leaf j."""
    memo = {}

    def solve(v):
        if v.leaf is not None:
            memo[id(v)] = {(v.leaf, v.leaf): 0.0}
            return
        solve(v.left); solve(v.right)
        A, B = memo[id(v.left)], memo[id(v.right)]
        res = {}
        for X, Y in ((A, B), (B, A)):          # either child can be on the left
            for (i, h), c1 in X.items():
                for (l, j), c2 in Y.items():
                    c = c1 + D[h, l] + c2
                    if c < res.get((i, j), math.inf):
                        res[(i, j)] = c
        memo[id(v)] = res

    sys.setrecursionlimit(10000)
    solve(root)
    return min(memo[id(root)].values())


# draw

def draw(root, flips, D, path, title):
    """Draw the tree as a plain SVG file (opens in any web browser)."""
    order = leaf_order(root, flips)
    ypos = {leaf: k for k, leaf in enumerate(order)}
    lines, labels = [], []

    def place(v, x):
        if v.leaf is not None:
            y = ypos[v.leaf]
            lines.append((x - v.length, y, x, y))
            labels.append((x, y, v.name))
            return y
        a, b = (v.right, v.left) if flips.get(id(v)) else (v.left, v.right)
        ya, yb = place(a, x + a.length), place(b, x + b.length)
        lines.append((x, ya, x, yb))
        y = (ya + yb) / 2
        lines.append((x - v.length, y, x, y))
        return y

    place(root, 0)
    xmin = min(min(l[0], l[2]) for l in lines)
    xmax = max(max(l[0], l[2]) for l in lines)
    W, left, right, top, step = 560, 20, 70, 60, 16
    H = top + step * len(order) + 50
    sx = (W - left - right) / (xmax - xmin)
    X = lambda x: left + (x - xmin) * sx
    Y = lambda y: top + y * step
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="Arial" font-size="10">',
           f'<rect width="{W}" height="{H}" fill="white"/>',
           f'<text x="{W / 2}" y="20" text-anchor="middle" font-size="12">{title}</text>',
           f'<text x="{W / 2}" y="38" text-anchor="middle" font-size="12">sum of adjacent leaf distances = {cost(order, D):.3f}</text>']
    for x1, y1, x2, y2 in lines:
        out.append(f'<line x1="{X(x1):.1f}" y1="{Y(y1):.1f}" x2="{X(x2):.1f}" y2="{Y(y2):.1f}" stroke="black" stroke-width="1"/>')
    for x, y, name in labels:
        out.append(f'<text x="{X(x) + 3:.1f}" y="{Y(y) + 3.5:.1f}">{name}</text>')
    yb = top + step * len(order) + 10   # axis for mutations from root
    out.append(f'<line x1="{X(0):.1f}" y1="{yb}" x2="{X(xmax):.1f}" y2="{yb}" stroke="black"/>')
    tick = 10 if xmax < 120 else 20
    t = 0
    while t <= xmax:
        out.append(f'<line x1="{X(t):.1f}" y1="{yb}" x2="{X(t):.1f}" y2="{yb + 4}" stroke="black"/>')
        out.append(f'<text x="{X(t):.1f}" y="{yb + 15}" text-anchor="middle">{t}</text>')
        t += tick
    out.append(f'<text x="{(X(0) + X(xmax)) / 2:.1f}" y="{yb + 32}" text-anchor="middle">mutations from root</text>')
    out.append("</svg>")
    open(path, "w").write("\n".join(out) + "\n")


# main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--taxa", type=int, default=50)
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--mean-branch", type=float, default=15, help="mean mutations per branch")
    ap.add_argument("--root-seq", default=os.path.join(here, "..", "data", "fungal_proteins.fa"))
    ap.add_argument("--root-id", default="g9")
    ap.add_argument("--matrix", default=os.path.join(here, "..", "matrices", "BLOSUM62"))
    ap.add_argument("--pop", type=int, default=100)
    ap.add_argument("--gens", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--draw", action="store_true", help="draw replicate 1 before and after")
    ap.add_argument("--out", default="results.tsv")
    a = ap.parse_args()

    rng = random.Random(a.seed)
    S, q, R = blosum_arrays(a.matrix)
    root_seq = dict(read_fasta(a.root_seq))[a.root_id]
    rows = []
    for rep in range(1, a.reps + 1):
        root, leaves = random_tree(a.taxa, rng, a.mean_branch)
        evolve(root, root_seq, R, rng)
        D = distance_matrix(leaves, S)
        start = {id(v): rng.random() < 0.5 for v in internal_nodes(root)}   # random rotation = "original"
        c0 = cost(leaf_order(root, start), D)
        fg, cg = greedy(root, D, rng, start)
        fga, cga, hist = genetic(root, D, rng, a.pop, a.gens)
        copt = optimal(root, D)
        rows.append((rep, c0, cg, cga, copt))
        print(f"rep {rep:2d}: original {c0:.4f}  greedy {cg:.4f}  GA {cga:.4f}  optimal {copt:.4f}", flush=True)
        if rep == 1:
            with open("trees_rep1.nwk", "w") as f:
                f.write("original  " + newick(root, start) + ";\n")
                f.write("greedy    " + newick(root, fg) + ";\n")
                f.write("GA        " + newick(root, fga) + ";\n")
            with open("ga_history_rep1.tsv", "w") as f:
                f.write("generation\tbest_cost\n" + "".join(f"{i}\t{c:.5f}\n" for i, c in enumerate(hist)))
            if a.draw:
                draw(root, start, D, "tree_rep1_original.svg", "Replicate 1, original rotation")
                draw(root, fga, D, "tree_rep1_GA.svg", "Replicate 1, after GA rearrangement")
    with open(a.out, "w") as f:
        f.write("rep\toriginal\tgreedy\tGA\toptimal\n")
        for r in rows:
            f.write("\t".join([str(r[0])] + [f"{x:.5f}" for x in r[1:]]) + "\n")
    from scipy.stats import ttest_rel
    arr = np.array([r[1:] for r in rows])
    names = ["original", "greedy", "GA", "optimal"]
    print("\nmethod      mean     sd")
    for k, nme in enumerate(names):
        print(f"{nme:<9}{arr[:, k].mean():8.4f}{arr[:, k].std(ddof=1):8.4f}")
    for k, nme in ((1, "greedy"), (2, "GA")):
        t = ttest_rel(arr[:, 0], arr[:, k])
        print(f"paired t test original vs {nme}: t = {t.statistic:.2f}, p = {t.pvalue:.2e}")
    t = ttest_rel(arr[:, 1], arr[:, 2])
    print(f"paired t test greedy vs GA: t = {t.statistic:.2f}, p = {t.pvalue:.2e}")
    print(f"GA reached the exact optimum in {int(np.sum(np.isclose(arr[:, 2], arr[:, 3])))} of {len(rows)} replicates; "
          f"greedy in {int(np.sum(np.isclose(arr[:, 1], arr[:, 3])))}")


if __name__ == "__main__":
    main()
