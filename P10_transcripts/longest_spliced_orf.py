#!/usr/bin/env python3
"""P10: find the spliced transcript with the longest open reading frame.

Given a DNA sequence (forward strand only), an intron is any stretch that
starts with the donor motif and ends with the acceptor motif (both included)
and whose length is within --min-intron and --max-intron. The program finds
the ORF (ATG ... stop) of greatest coding length that can be made by removing
any number of non overlapping introns. Splicing may join a codon across a
junction, so the reading frame is tracked through every junction and no
in frame stop codon is allowed anywhere except the final one.

The question states that introns begin with AG and end with GT. Real
spliceosomal introns follow the GT...AG rule, so both are available:
  --donor AG --acceptor GT   (as written in the question)
  --donor GT --acceptor AG   (biological rule, default)

Method: dynamic programming over (position, partial codon). best[i][p] is the
longest coding length of an ORF that started at an ATG and is about to read
position i holding the partial codon p (0 to 2 letters). From a state the
program either reads the next letter, or, if a donor starts at i, jumps over
an intron to the position after its acceptor. Ties are broken in favour of
fewer introns. Back pointers recover the exons.

Usage
  python3 longest_spliced_orf.py -i gene.fa [--donor GT --acceptor AG]
         [--min-intron 40 --max-intron 1000] [-o orf.fa]
"""
import argparse
import bisect
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from seqio import CODON_TABLE, read_fasta, write_fasta, translate  # noqa: E402

STOPS = {"TAA", "TAG", "TGA"}


# DP over (position, partial codon) so an intron can split a codon
def longest_spliced_orf(seq, donor="GT", acceptor="AG", min_intron=40, max_intron=1000, allow_splicing=True):
    n = len(seq)
    acc_ends = [j for j in range(1, n) if seq[j - 1:j + 1] == acceptor]  # j = last base of intron
    NEG = (-1, 0)
    # state key: partial codon string; value per position: dict partial -> (score, -introns)
    best = [dict() for _ in range(n + 1)]
    back = [dict() for _ in range(n + 1)]   # (i, p) -> (prev_i, prev_p, kind)
    finals = []                              # (score, -introns, end_pos, end_partial_key)

    def relax(i, p, val, src):
        cur = best[i].get(p, NEG)
        if val > cur:
            best[i][p] = val
            back[i][p] = src

    for i in range(n):
        # start a new ORF at an ATG
        if seq[i:i + 3] == "ATG":
            relax(i, "", (0, 0), None)
        for p, val in list(best[i].items()):
            # read the next letter
            c = seq[i]
            q = p + c
            if len(q) == 3:
                if q in STOPS:
                    finals.append(((val[0] + 3, val[1]), i + 1, (i, p)))
                elif q in CODON_TABLE:
                    relax(i + 1, "", (val[0] + 3, val[1]), (i, p, "read"))
            else:
                relax(i + 1, q, val, (i, p, "read"))
            # splice out an intron starting at i
            if allow_splicing and seq[i:i + len(donor)] == donor:
                lo = bisect.bisect_left(acc_ends, i + min_intron - 1)
                hi = bisect.bisect_right(acc_ends, i + max_intron - 1)
                for j in acc_ends[lo:hi]:
                    relax(j + 1, p, (val[0], val[1] - 1), (i, p, "intron"))
    if not finals:
        return None
    (score, neg_introns), end, (si, sp) = max(finals, key=lambda x: x[0])
    # trace back from the state that read the last stop codon letter. Every
    # "read" step adds one coding position (this also recovers the first two
    # stop codon letters even when a junction splits the codon).
    coding, introns = [si], []
    i, p = si, sp
    while back[i].get(p) is not None:
        pi, pp, kind = back[i][p]
        if kind == "read":
            coding.append(pi)
        else:
            introns.append((pi, i - 1))
        i, p = pi, pp
    coding = sorted(set(coding))
    # rebuild exons from coding positions
    exons, s = [], coding[0]
    for a, b in zip(coding, coding[1:]):
        if b != a + 1:
            exons.append((s, a)); s = b
    exons.append((s, coding[-1]))
    cds = "".join(seq[a:b + 1] for a, b in exons)
    return {"length": score, "exons": exons, "introns": sorted(introns), "cds": cds,
            "protein": translate(cds).rstrip("*")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="FASTA, every record is processed")
    ap.add_argument("-o", "--output", help="write the ORF proteins here")
    ap.add_argument("--donor", default="GT")
    ap.add_argument("--acceptor", default="AG")
    ap.add_argument("--min-intron", type=int, default=40)
    ap.add_argument("--max-intron", type=int, default=1000)
    ap.add_argument("--no-splicing", action="store_true", help="plain longest ORF, for comparison")
    a = ap.parse_args()
    out = []
    for name, seq in read_fasta(a.input):
        r = longest_spliced_orf(seq, a.donor, a.acceptor, a.min_intron, a.max_intron, not a.no_splicing)
        if r is None:
            print(f"{name}: no ORF found"); continue
        ex = ", ".join(f"{s + 1}-{e + 1}" for s, e in r["exons"])
        print(f"{name}: ORF {r['length']} nt, {len(r['protein'])} aa, {len(r['exons'])} exons ({ex})")
        out.append((f"{name}_orf len={len(r['protein'])} exons={ex}", r["protein"]))
    if a.output:
        write_fasta(out, a.output)


if __name__ == "__main__":
    main()
