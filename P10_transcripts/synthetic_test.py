#!/usr/bin/env python3
"""50 synthetic genes: exon 1 (ending in a random codon phase), a 66+ bp
GT...AG intron with stop codons in all three frames, exon 2 and a stop.
Checks that the predicted ORF equals the true coding sequence."""
import os, random, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.join(here, "..", "common")]
from longest_spliced_orf import longest_spliced_orf
rng = random.Random(2)
def codons(n):
    out = []
    while len(out) < n:
        c = "".join(rng.choices("ACGT", k=3))
        if c not in ("TAA", "TAG", "TGA"): out.append(c)
    return "".join(out)
exact = 0
# Here we know the sequence before splicing, so we can check what comes back.
for _ in range(50):
    ph = rng.choice(["", "A", "AC"])
    e1 = "ATG" + codons(30) + ph
    intron = "GTAAGT" + "TAAATAAATAA" * 5 + "TTTTCAG"
    e2 = {"": "", "A": "CC", "AC": "C"}[ph] + codons(40) + "TAA"
    r = longest_spliced_orf("TTAAGTTAGT" + e1 + intron + e2 + "T" * 10, "GT", "AG", 40, 1000)
    exact += r is not None and r["cds"] == e1 + e2
print(f"{exact}/50 synthetic genes recovered exactly")
