#!/usr/bin/env python3
"""PP5: simulate protein evolution with speciation and extinction.

Mutation model. A one PAM matrix (1% expected change per step). I could not
get a clean copy of Dayhoff's PAM1 table here, so the matrix is derived from
BLOSUM62: the conditional substitution matrix implied by BLOSUM62,
M(i,j) = p(i,j) / q(i), is raised to the fractional power t that gives
exactly 1% expected change, sum_i q_i (1 - M^t(i,i)) = 0.01 (the same
"extrapolate to one percent" idea Dayhoff used). See pam1_from_blosum().

Process. Time runs in PAM steps. At every step every residue of every living
lineage mutates according to the matrix, every lineage splits with
probability p_speciation and dies with probability p_extinction. With
--gamma (bonus), the waiting times between events in each lineage are drawn
from gamma distributions with the same means instead (shape --gamma-shape),
so events are more regular (shape > 1) or more bursty (shape < 1) than the
constant probability (geometric) model. The tree is regrown until exactly
--leaves lineages survive at --time.

Output
  PREFIX_alignment.fa      leaf sequences (already aligned, no indels)
  PREFIX_tree.nwk          true tree, branch lengths = true mutation counts
  PREFIX_distances.tsv     n x n table, true mutations (upper right) and
                           observed differences (lower left)

Usage
  python3 evolve_tree.py --length 100 --time 100 --leaves 10 --seed 1 --out demo
"""
import argparse
import os
import random
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from seqio import read_fasta, read_matrix, write_fasta  # noqa: E402

AA = "ARNDCQEGHILKMFPSTWYV"


def pam1_from_blosum(path):
    from scipy.optimize import brentq
    m = read_matrix(path)
    S = np.array([[m[a][b] for b in AA] for a in AA], dtype=float)
    E = 2.0 ** (S / 2.0)
    q = np.linalg.solve(E, np.ones(20)); q = np.clip(q, 1e-9, None); q /= q.sum()
    P = q[:, None] * q[None, :] * E; P /= P.sum()
    M = P / P.sum(axis=1, keepdims=True)
    d = np.sqrt(q)
    A = d[:, None] * M / d[None, :]                      # symmetric because P is
    w, V = np.linalg.eigh((A + A.T) / 2)

    def power(t):
        return (V * w ** t) @ V.T / d[:, None] * d[None, :]

    t = brentq(lambda t: 1 - np.sum(q * np.diag(power(t))) - 0.01, 1e-5, 1)
    P1 = np.clip(power(t), 0, None)
    P1 /= P1.sum(axis=1, keepdims=True)
    return P1, q


class Node:
    __slots__ = ("children", "birth", "death", "seq", "muts", "name", "alive")

    def __init__(self, birth):
        self.children, self.birth, self.death = [], birth, None
        self.seq, self.muts, self.name, self.alive = None, 0, None, True


def grow_topology(T, n_leaves, p_spec, p_ext, rng, gamma_shape=None, max_tries=100000):
    """Event times only. Regrow until exactly n_leaves lineages survive."""
    def wait(p):
        if p <= 0:
            return float("inf")
        if gamma_shape:
            return max(1, int(round(rng.gammavariate(gamma_shape, (1 / p) / gamma_shape))))
        k = 1
        while rng.random() >= p:      # geometric number of steps
            k += 1
            if k > T + 1:
                break
        return k

    for _ in range(max_tries):
        root = Node(0)
        live = [root]
        events = []
        alive = 1
        # each lineage draws its next speciation and extinction time
        pending = [(root, root.birth + wait(p_spec), root.birth + wait(p_ext))]
        survivors = []
        too_many = False
        while pending:
            v, ts, te = pending.pop()
            if min(ts, te) > T:
                v.death = T; survivors.append(v); continue
            if te <= ts:                       # extinction first
                v.death, v.alive = te, False; continue
            v.death = ts
            for _ in range(2):
                c = Node(ts); v.children.append(c)
                pending.append((c, ts + wait(p_spec), ts + wait(p_ext)))
            if len(pending) + len(survivors) > 4 * n_leaves:
                too_many = True; break
        if not too_many and len(survivors) == n_leaves:
            return root, survivors
    raise RuntimeError("could not get the requested number of leaves; adjust the rates")


def evolve(root, root_seq, P1, rng_np):
    """Step every branch through its PAM steps, counting real changes."""
    cum = np.cumsum(P1, axis=1)
    root.seq = root_seq.copy()
    stack = [root]
    while stack:
        v = stack.pop()
        s = v.seq.copy()
        muts = 0
        for _ in range(v.death - v.birth):
            u = rng_np.random(len(s))
            new = np.minimum((u[:, None] > cum[s]).sum(axis=1), 19)
            muts += int((new != s).sum())
            s = new
        v.muts = muts
        if v.children:
            for c in v.children:
                c.seq = s.copy()
                stack.append(c)
        else:
            v.seq = s


def prune(root):
    """Remove extinct lineages and collapse single child nodes, adding up
    mutation counts. Returns a nested structure (name or [children], muts)."""
    def rec(v):
        if not v.children:
            return (v.name, v.muts) if v.alive else None
        kids = [k for k in (rec(c) for c in v.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            sub, m = kids[0]
            return (sub, m + v.muts)
        return (kids, v.muts)
    return rec(root)


def newick(t):
    sub, m = t
    if isinstance(sub, str):
        return f"{sub}:{m}"
    return "(" + ",".join(newick(k) for k in sub) + f"):{m}"


def path_mutations(t, names):
    """True number of mutations between every pair of leaves = sum of branch
    mutation counts on the path joining them."""
    idx = {n: i for i, n in enumerate(names)}
    n = len(names)
    D = np.zeros((n, n), dtype=int)

    def rec(t):
        sub, m = t
        if isinstance(sub, str):
            return {sub: m}
        groups = [rec(k) for k in sub]
        for a in range(len(groups)):
            for b in range(a + 1, len(groups)):
                for x, dx in groups[a].items():
                    for y, dy in groups[b].items():
                        D[idx[x], idx[y]] = D[idx[y], idx[x]] = dx + dy
        merged = {}
        for g in groups:
            for x, dx in g.items():
                merged[x] = dx + m
        return merged

    sub, _ = t
    rec((sub, 0))
    return D


def simulate(length, T, n_leaves, p_spec, p_ext, P1, q, rng, gamma_shape=None, root_seq=None):
    root, survivors = grow_topology(T, n_leaves, p_spec, p_ext, rng, gamma_shape)
    rng_np = np.random.default_rng(rng.randrange(2 ** 32))
    if root_seq is None:
        root_seq = rng_np.choice(20, size=length, p=q)
    evolve(root, root_seq, P1, rng_np)
    for i, v in enumerate(survivors):
        v.name = f"S{i + 1}"
    tree = prune(root)
    names = [v.name for v in survivors]
    seqs = {v.name: v.seq for v in survivors}
    true_D = path_mutations(tree, names)
    X = np.array([seqs[n] for n in names])
    obs_D = (X[:, None, :] != X[None, :, :]).sum(axis=2)
    return tree, names, seqs, true_D, obs_D


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--length", type=int, default=100, help="root length if no --root-fasta")
    ap.add_argument("--root-fasta", help="use the first protein in this FASTA as the root")
    ap.add_argument("--time", type=int, default=100, help="total evolution time in PAM steps (%% true mutations)")
    ap.add_argument("--leaves", type=int, default=10)
    ap.add_argument("--p-speciation", type=float, default=None, help="default: chosen from time and leaves")
    ap.add_argument("--p-extinction", type=float, default=None, help="default: 0.3 x speciation")
    ap.add_argument("--gamma", action="store_true", help="bonus: gamma distributed waiting times")
    ap.add_argument("--gamma-shape", type=float, default=3.0)
    ap.add_argument("--matrix", default=os.path.join(here, "..", "matrices", "BLOSUM62"))
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--out", default="sim")
    a = ap.parse_args()

    rng = random.Random(a.seed)
    P1, q = pam1_from_blosum(a.matrix)
    ps = a.p_speciation or default_rates(a.time, a.leaves)[0]
    pe = a.p_extinction if a.p_extinction is not None else 0.3 * ps
    root_seq = None
    if a.root_fasta:
        r = read_fasta(a.root_fasta)[0][1]
        root_seq = np.array([AA.index(c) for c in r if c in AA])
    tree, names, seqs, tD, oD = simulate(a.length, a.time, a.leaves, ps, pe, P1, q, rng,
                                         a.gamma_shape if a.gamma else None, root_seq)
    write_fasta([(n, "".join(AA[i] for i in seqs[n])) for n in names], f"{a.out}_alignment.fa")
    open(f"{a.out}_tree.nwk", "w").write(newick(tree) + ";\n")
    with open(f"{a.out}_distances.tsv", "w") as f:
        f.write("# upper right: true mutations from the simulation; lower left: observed differences\n")
        f.write("\t" + "\t".join(names) + "\n")
        for i, n in enumerate(names):
            f.write(n + "\t" + "\t".join(str(tD[i, j]) if j > i else (str(oD[i, j]) if j < i else "-")
                                         for j in range(len(names))) + "\n")
    print(f"{len(names)} leaves, time {a.time} PAM, p_speciation {ps:.4f}, p_extinction {pe:.4f}"
          f"{', gamma shape ' + str(a.gamma_shape) if a.gamma else ''}")
    iu = np.triu_indices(len(names), 1)
    print(f"mean true mutations between leaves {tD[iu].mean():.1f}, mean observed differences {oD[iu].mean():.1f}")
    print(f"wrote {a.out}_alignment.fa, {a.out}_tree.nwk, {a.out}_distances.tsv")


def default_rates(T, n):
    """Speciation probability so that the expected number of survivors is n:
    (p_s - p_e) T = ln n with p_e = 0.3 p_s."""
    ps = np.log(n) / (0.7 * T)
    return ps, 0.3 * ps


if __name__ == "__main__":
    main()
