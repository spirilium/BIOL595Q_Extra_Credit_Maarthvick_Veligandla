#!/usr/bin/env python3
"""PP2 tests.
1. Rescore every reported alignment independently from its aligned strings
   (affine gap model) and check it equals the dynamic programming score.
2. Check that no letter pair is used by two alignments.
3. Significance: best local score of g7459 against 100 shuffles of g9831
   (letter and dipeptide content kept, using the PP3 Euler shuffle)."""
import os, random, statistics as st, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "common"), os.path.join(here, "..", "PP3_randomization")]
from suboptimal import suboptimal, fill, score_pair
from seqio import read_fasta, read_matrix
from shuffle_kmer import shuffle_euler

# rescore an alignment from its two strings (affine gaps)
def rescore(sa, sb, M, go, ge):
    s, gap_a, gap_b = 0, False, False
    for x, y in zip(sa, sb):
        if x == "-":
            s -= ge + (go if not gap_a else 0); gap_a, gap_b = True, False
        elif y == "-":
            s -= ge + (go if not gap_b else 0); gap_b, gap_a = True, False
        else:
            s += score_pair(M, x, y); gap_a = gap_b = False
    return s

# aligned (i, j) positions, to check that no pair is reused
def pairs_of(r):
    i, j, out = r["a_range"][0], r["b_range"][0], set()
    for x, y in zip(r["a"], r["b"]):
        if x != "-" and y != "-": out.add((i, j))
        i += x != "-"; j += y != "-"
    return out

d = os.path.join(here, "..", "data")
B62 = read_matrix(os.path.join(here, "..", "matrices", "BLOSUM62"))
DNA = read_matrix(os.path.join(here, "..", "matrices", "DNA_5_4"))
tests = [("protein paralogs g7459 vs g9831", "g7459_protein.fa", "g9831_protein.fa", B62, 11, 1),
         ("protein self comparison g9170", "g9170_protein.fa", "g9170_protein.fa", B62, 11, 1),
         ("DNA paralog CDS g7459 vs g9831", "g7459_cds.fa", "g9831_cds.fa", DNA, 10, 2)]
for label, fa, fb, M, go, ge in tests:
    A, B = read_fasta(os.path.join(d, fa))[0][1], read_fasta(os.path.join(d, fb))[0][1]
    res = suboptimal(A, B, M, go, ge, 5)
    seen = set(); ok_pairs = True
    print(f"{label}: lengths {len(A)} and {len(B)}")
    for k, r in enumerate(res, 1):
        rs = rescore(r["a"], r["b"], M, go, ge)
        p = pairs_of(r); ok_pairs &= not (p & seen); seen |= p
        print(f"  alignment {k}: score {r['score']:g}, rescored {rs:g}, length {r['length']}, "
              f"identity {100*r['identity']/r['length']:.1f}%, A {r['a_range']}, B {r['b_range']}")
        assert rs == r["score"]
    print(f"  no shared letter pairs: {ok_pairs}")
    assert ok_pairs

rng = random.Random(5)
A = read_fasta(os.path.join(d, "g7459_protein.fa"))[0][1]
B = read_fasta(os.path.join(d, "g9831_protein.fa"))[0][1]
null = [fill(A, shuffle_euler(B, 2, rng), B62, 11, 1, set())[0] for _ in range(100)]
null.sort()
print(f"null (100 shuffles of g9831, dipeptides kept): mean {st.mean(null):.1f}, sd {st.stdev(null):.1f}, "
      f"95th percentile {null[94]:g}, max {null[-1]:g}")
