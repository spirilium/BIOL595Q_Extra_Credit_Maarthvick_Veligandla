#!/usr/bin/env python3
"""Check that training sequences are not highly similar to each other.
Identity = identical aligned positions in the best local alignment divided by
the length of the shorter sequence (the coverage based identity used by most
redundancy filters). Proteins: 300 random pairs plus the 100 pairs sharing
the most 4 letter words. DNA: the 20 pairs sharing the most 10 letter words."""
import os, random, sys, itertools
from collections import Counter, defaultdict
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "common"), os.path.join(here, "..", "PP2_suboptimal")]
from seqio import read_fasta, read_matrix
from suboptimal import fill, traceback

def identity(A, B, M, go, ge):
    best, bi, bj, TH, TE, TF = fill(A, B, M, go, ge, set())
    sa, sb, *_ = traceback(A, B, bi, bj, TH, TE, TF)
    return 100 * sum(x == y and x != "-" for x, y in zip(sa, sb)) / min(len(A), len(B))

# rank pairs by number of shared w letter words
def top_pairs(seqs, w, n):
    idx = defaultdict(set)
    for i, s in enumerate(seqs):
        for j in range(len(s) - w + 1): idx[s[j:j + w]].add(i)
    c = Counter()
    for v in idx.values():
        if 1 < len(v) < 30:
            for a, b in itertools.combinations(sorted(v), 2): c[(a, b)] += 1
    return [p for p, _ in c.most_common(n)]

def main():
    rng = random.Random(3)
    P = [s for _, s in read_fasta(os.path.join(here, "protein_train.fa"))]
    B62 = read_matrix(os.path.join(here, "..", "matrices", "BLOSUM62"))
    pairs = set(top_pairs(P, 4, 100))
    while len(pairs) < 400:
        a, b = sorted(rng.sample(range(len(P)), 2)); pairs.add((a, b))
    ids = sorted(identity(P[a], P[b], B62, 11, 1) for a, b in pairs)
    print(f"protein: {len(ids)} pairs, max identity {ids[-1]:.1f}%, mean {sum(ids)/len(ids):.1f}%, pairs over 30%: {sum(x > 30 for x in ids)}")
    D = [s for _, s in read_fasta(os.path.join(here, "dna_train.fa"))]
    DNA = read_matrix(os.path.join(here, "..", "matrices", "DNA_5_4"))
    ids = sorted(identity(D[a], D[b], DNA, 10, 2) for a, b in top_pairs(D, 10, 20))
    print(f"DNA: {len(ids)} most similar pairs, max identity {ids[-1]:.1f}%, mean {sum(ids)/len(ids):.1f}%, pairs over 50%: {sum(x > 50 for x in ids)}")

if __name__ == '__main__':
    main()
