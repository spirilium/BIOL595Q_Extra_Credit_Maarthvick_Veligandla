#!/usr/bin/env python3
"""PP2: nonintersecting suboptimal local alignments (Waterman and Eggert 1987).

Local alignment with affine gaps (Smith-Waterman with Gotoh's three matrices).
After each alignment is reported, every letter pair (i, j) it used is marked,
the score matrix is recalculated with those cells forced to zero, and the next
best alignment is reported. Because a marked pair can never score again, the
n alignments never share a pair of aligned letters.

Gap penalty for a gap of length g is  open + extend * g  (BLAST convention, so
the defaults 11 and 1 match BLASTP with BLOSUM62).

Usage
  python3 suboptimal.py -a seqA.fa -b seqB.fa -m ../matrices/BLOSUM62 -n 5
  python3 suboptimal.py -a x.fa -b y.fa -m ../matrices/DNA_5_4 --open 10 --extend 2
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from seqio import read_fasta, read_matrix  # noqa: E402

NEG = float("-inf")
# traceback codes
STOP, DIAG, FROM_E, FROM_F = 0, 1, 2, 3


def score_pair(matrix, a, b, default=-1):
    row = matrix.get(a)
    if row is None or b not in row:
        return default
    return row[b]


def fill(A, B, matrix, go, ge, used):
    """Fill H, E, F and traceback matrices. Cells in `used` are forced to 0."""
    n, m = len(A), len(B)
    H = [[0.0] * (m + 1) for _ in range(n + 1)]
    E = [[NEG] * (m + 1) for _ in range(n + 1)]   # gap in A (B[j] against '-')
    F = [[NEG] * (m + 1) for _ in range(n + 1)]   # gap in B (A[i] against '-')
    TH = [[STOP] * (m + 1) for _ in range(n + 1)]
    TE = [[0] * (m + 1) for _ in range(n + 1)]    # 1 = E opened from H, 0 = extended
    TF = [[0] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0.0, 0, 0
    first = go + ge
    for i in range(1, n + 1):
        residue_a = A[i - 1]
        Hi, Hp, Ei, Fi, Fp = H[i], H[i - 1], E[i], F[i], F[i - 1]
        for j in range(1, m + 1):
            # E: gap in A, comes from the left
            o, x = Hi[j - 1] - first, Ei[j - 1] - ge
            if o >= x:
                Ei[j], TE[i][j] = o, 1
            else:
                Ei[j], TE[i][j] = x, 0
            # F: gap in B, comes from above
            o, x = Hp[j] - first, Fp[j] - ge
            if o >= x:
                Fi[j], TF[i][j] = o, 1
            else:
                Fi[j], TF[i][j] = x, 0
            if (i, j) in used:
                Hi[j], TH[i][j] = 0.0, STOP
                continue
            d = Hp[j - 1] + score_pair(matrix, residue_a, B[j - 1])
            h, t = 0.0, STOP
            if d > h:
                h, t = d, DIAG
            if Ei[j] > h:
                h, t = Ei[j], FROM_E
            if Fi[j] > h:
                h, t = Fi[j], FROM_F
            Hi[j], TH[i][j] = h, t
            if h > best:
                best, bi, bj = h, i, j
    return best, bi, bj, TH, TE, TF


def traceback(A, B, bi, bj, TH, TE, TF):
    """Return aligned strings, start/end coordinates (1 based) and the list
    of aligned letter pairs."""
    i, j, state = bi, bj, "H"
    a_out, b_out, pairs = [], [], []
    while True:
        if state == "H":
            t = TH[i][j]
            if t == STOP:
                break
            if t == DIAG:
                a_out.append(A[i - 1]); b_out.append(B[j - 1]); pairs.append((i, j))
                i, j = i - 1, j - 1
            elif t == FROM_E:
                state = "E"
            else:
                state = "F"
        elif state == "E":
            opened = TE[i][j]
            a_out.append("-"); b_out.append(B[j - 1]); j -= 1
            if opened:
                state = "H"
        else:
            opened = TF[i][j]
            a_out.append(A[i - 1]); b_out.append("-"); i -= 1
            if opened:
                state = "H"
    return "".join(reversed(a_out)), "".join(reversed(b_out)), (i + 1, bi), (j + 1, bj), pairs


def format_block(name_a, name_b, sa, sb, a_start, b_start, matrix, width=60):
    """Conventional pairs of lines: '|' identity, ':' positive score, ' ' other."""
    mid = []
    for x, y in zip(sa, sb):
        if x == "-" or y == "-":
            mid.append(" ")
        elif x == y:
            mid.append("|")
        elif score_pair(matrix, x, y) > 0:
            mid.append(":")
        else:
            mid.append(" ")
    mid = "".join(mid)
    lines, pa, pb = [], a_start, b_start
    w = max(len(name_a), len(name_b), 4)
    for k in range(0, len(sa), width):
        ca, cb, cm = sa[k:k + width], sb[k:k + width], mid[k:k + width]
        ea = pa + sum(c != "-" for c in ca) - 1
        eb = pb + sum(c != "-" for c in cb) - 1
        lines.append(f"{name_a[:w]:<{w}} {pa:>6} {ca} {ea}")
        lines.append(f"{'':<{w}} {'':>6} {cm}")
        lines.append(f"{name_b[:w]:<{w}} {pb:>6} {cb} {eb}")
        lines.append("")
        pa, pb = ea + 1, eb + 1
    return "\n".join(lines)


def suboptimal(A, B, matrix, go, ge, n, min_score=1):
    used, results = set(), []
    for _ in range(n):
        best, bi, bj, TH, TE, TF = fill(A, B, matrix, go, ge, used)
        if best < min_score:
            break
        sa, sb, ra, rb, pairs = traceback(A, B, bi, bj, TH, TE, TF)
        used.update(pairs)
        ident = sum(x == y for x, y in zip(sa, sb) if x != "-")
        results.append({"score": best, "a": sa, "b": sb, "a_range": ra, "b_range": rb,
                        "length": len(sa), "identity": ident, "pairs": len(pairs)})
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-a", required=True, help="FASTA with sequence A (first record used)")
    p.add_argument("-b", required=True, help="FASTA with sequence B (first record used)")
    p.add_argument("-m", "--matrix", required=True, help="scoring matrix file, NCBI format")
    p.add_argument("-n", type=int, default=5, help="number of alignments to report")
    p.add_argument("--open", type=float, default=11, help="gap open penalty")
    p.add_argument("--extend", type=float, default=1, help="gap extension penalty")
    p.add_argument("--min-score", type=float, default=1, help="stop when the best score drops below this")
    p.add_argument("--width", type=int, default=60)
    args = p.parse_args()

    na, A = read_fasta(args.a)[0]
    nb, B = read_fasta(args.b)[0]
    matrix = read_matrix(args.matrix)
    print(f"# A: {na} ({len(A)})  B: {nb} ({len(B)})  matrix: {os.path.basename(args.matrix)}  "
          f"gap open {args.open:g}, extend {args.extend:g}\n")
    res = suboptimal(A, B, matrix, args.open, args.extend, args.n, args.min_score)
    for k, r in enumerate(res, 1):
        print(f"## Alignment {k}: score {r['score']:g}, length {r['length']}, "
              f"identity {r['identity']}/{r['length']} ({100 * r['identity'] / r['length']:.1f}%), "
              f"A {r['a_range'][0]}-{r['a_range'][1]}, B {r['b_range'][0]}-{r['b_range'][1]}\n")
        print(format_block(na, nb, r["a"], r["b"], r["a_range"][0], r["b_range"][0], matrix, args.width))


if __name__ == "__main__":
    main()
