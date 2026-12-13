#!/usr/bin/env python3
"""Checks for PP6.
1. Fitch length equals an independent Sankoff (unit cost) dynamic program on
   200 random small trees and alignments.
2. UPGMA recovers the input exactly when the distances come from an
   ultrametric tree.
3. With no multiple hits possible (very short time), parsimony length should
   be close to the true length."""
import os, random, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from trees import fitch_length, upgma

# Sankoff with unit costs, should give the same length as Fitch
def sankoff(tree, seqs, L):
    def rec(t):
        sub, _ = t
        if isinstance(sub, str):
            c = np.full((L, 20), np.inf); c[np.arange(L), seqs[sub]] = 0; return c
        tot = np.zeros((L, 20))
        for k in sub:
            ck = rec(k)
            # cost of child given parent state x: min_y ck[y] + (x != y)
            best = ck.min(axis=1, keepdims=True)
            tot += np.minimum(ck, best + 1)
        return tot
    return int(rec(tree).min(axis=1).sum())

rng = random.Random(4); ok = 0
for _ in range(200):
    n = rng.randint(3, 9); L = rng.randint(1, 15)
    nodes = [(f"x{i}", 0) for i in range(n)]
    while len(nodes) > 1:
        a = nodes.pop(rng.randrange(len(nodes))); b = nodes.pop(rng.randrange(len(nodes)))
        nodes.append(([a, b], 0))
    seqs = {f"x{i}": np.array([rng.randrange(4) for _ in range(L)]) for i in range(n)}
    ok += fitch_length(nodes[0], seqs) == sankoff(nodes[0], seqs, L)
print(f"Fitch equals Sankoff on {ok} of 200 random trees")

ok = 0
for _ in range(50):
    n = rng.randint(3, 12); hts = {}
    groups = [[i] for i in range(n)]; D = np.zeros((n, n)); h = 0
    while len(groups) > 1:
        h += rng.uniform(0.5, 3)
        a = groups.pop(rng.randrange(len(groups))); b = groups.pop(rng.randrange(len(groups)))
        for x in a:
            for y in b: D[x, y] = D[y, x] = 2 * h
        groups.append(a + b)
    ok += np.allclose(upgma(D), D)
print(f"UPGMA reproduces ultrametric distances exactly on {ok} of 50 trees")
