#!/usr/bin/env python3
"""Compare the Gotoh fill (and the second suboptimal alignment) with a
separately written O(n^3) Waterman, Smith and Beyer recursion that tries every
gap length explicitly, on 300 random sequence pairs."""
import os, random, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.join(here, "..", "common")]
from suboptimal import fill, suboptimal
from seqio import read_matrix
M = read_matrix(os.path.join(here, "..", "matrices", "BLOSUM62")); D = read_matrix(os.path.join(here, "..", "matrices", "DNA_5_4"))

# slow O(n^3) version that tries every gap length directly (no Gotoh)
def wsb(A, B, M, go, ge, used=frozenset()):
    n, m = len(A), len(B); H = [[0] * (m + 1) for _ in range(n + 1)]; best = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if (i, j) in used: continue
            v = max(0, H[i-1][j-1] + M[A[i-1]][B[j-1]])
            for k in range(1, i + 1): v = max(v, H[i-k][j] - go - ge * k)
            for l in range(1, j + 1): v = max(v, H[i][j-l] - go - ge * l)
            H[i][j] = v; best = max(best, v)
    return best

rng = random.Random(9); bad = n = 0
for alpha, mat, go, ge in (("ACDEFGHIKLMNPQRSTVWY", M, 11, 1), ("ACDEFGHIKLMNPQRSTVWY", M, 3, 1), ("ACGT", D, 10, 2), ("ACGT", D, 4, 1)):
    for _ in range(75):
        A = "".join(rng.choices(alpha, k=rng.randint(5, 30))); B = "".join(rng.choices(alpha, k=rng.randint(5, 30)))
        if rng.random() < 0.5: B = A[:len(A) // 2] + B
        n += 1; bad += fill(A, B, mat, go, ge, set())[0] != wsb(A, B, mat, go, ge)
        r = suboptimal(A, B, mat, go, ge, 2)
        if r:
            used, i, j = set(), r[0]["a_range"][0], r[0]["b_range"][0]
            for x, y in zip(r[0]["a"], r[0]["b"]):
                if x != "-" and y != "-": used.add((i, j))
                i += x != "-"; j += y != "-"
            ref = wsb(A, B, mat, go, ge, frozenset(used))
            got = r[1]["score"] if len(r) > 1 else 0
            bad += got != ref and not (len(r) == 1 and ref < 1)
print(f"{n} random pairs: {bad} mismatches between the two implementations")
