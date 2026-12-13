#!/usr/bin/env python3
"""Check the exact dynamic programming ordering against brute force (all
2^7 rotations) on 20 random eight taxon trees."""
import itertools, os, random, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from tree_arrange import blosum_arrays, random_tree, evolve, distance_matrix, internal_nodes, leaf_order, cost, optimal, read_fasta
S, q, R = blosum_arrays(os.path.join(here, "..", "matrices", "BLOSUM62"))
seq = dict(read_fasta(os.path.join(here, "..", "data", "fungal_proteins.fa")))["g9"]
rng = random.Random(3); ok = 0
# Small trees let us try every flip combination and check the minimum.
for _ in range(20):
    root, leaves = random_tree(8, rng, 15); evolve(root, seq, R, rng); D = distance_matrix(leaves, S)
    nodes = internal_nodes(root)
    bf = min(cost(leaf_order(root, {id(v): b for v, b in zip(nodes, bits)}), D) for bits in itertools.product([0, 1], repeat=len(nodes)))
    ok += abs(bf - optimal(root, D)) < 1e-9
print(f"optimal ordering equals brute force on {ok} of 20 trees")
