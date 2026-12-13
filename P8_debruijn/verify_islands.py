#!/usr/bin/env python3
"""With error free reads and no repeated (k-1)mers, the number of De Bruijn
contigs must equal the number of islands computed directly from read start
positions (a new island starts when the next read overlaps by < k-1 bases)."""
import os, random, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dbg_assembler as d
rng = random.Random(11); agree = trials = 0; sub_ok = True
# Check the assembly against the actual read positions.
for G in (3000, 10000, 30000):
    for c in (1, 2, 4, 6):
        for _ in range(5):
            g = d.random_genome(G, rng=rng); L, k = 100, 21
            n = max(1, round(c * G / L)); starts = sorted(rng.randrange(0, G - L + 1) for _ in range(n))
            contigs, _ = d.assemble([g[s:s + L] for s in starts], k)
            islands, end = 1, starts[0] + L
            for s in starts[1:]:
                islands += end - s < k - 1; end = max(end, s + L)
            if max(Counter(g[i:i + k - 1] for i in range(G - k + 2)).values()) > 1:
                continue
            trials += 1; agree += islands == len(contigs); sub_ok &= all(x["seq"] in g for x in contigs)
print(f"{trials} runs: contig count equals island count in {agree}; all contigs are genome substrings: {sub_ok}")
