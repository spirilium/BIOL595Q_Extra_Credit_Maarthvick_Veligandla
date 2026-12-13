#!/usr/bin/env python3
"""Run the spliced ORF finder on the 12 test genes and compare with the
annotated gene models, base by base and as proteins.

For each gene and rule (GT...AG, the AG...GT rule from the question, and no
splicing) it reports: fraction of predicted coding bases that are annotated
coding (precision), fraction of annotated coding bases recovered (recall),
extra predicted coding sequence before the annotated start (5' UTR) and after
the annotated stop (3' UTR), number and length of predicted coding stretches
inside annotated introns (retained introns), and protein identity from a
local alignment (identical residues / annotated protein length)."""
import os, statistics as st, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "common"), os.path.join(here, "..", "PP2_suboptimal")]
from longest_spliced_orf import longest_spliced_orf
from seqio import read_fasta, read_matrix, translate
from suboptimal import fill, traceback
B62 = read_matrix(os.path.join(here, "..", "matrices", "BLOSUM62"))

# sorted positions -> (start, end) runs
def segments(pos):
    pos = sorted(pos); out = []
    for p in pos:
        if out and p == out[-1][1] + 1: out[-1][1] = p
        else: out.append([p, p])
    return out

ann = {}
for l in list(open(os.path.join(here, "test_genes_annotation.tsv")))[1:]:
    g, L, ex = l.rstrip().split("\t")
    ann[g] = [tuple(int(x) - 1 for x in e.split("-")) for e in ex.split(",")]
genes = read_fasta(os.path.join(here, "test_genes.fa"))
rules = [("GT...AG", "GT", "AG", True), ("AG...GT (question)", "AG", "GT", True), ("no splicing", "GT", "AG", False)]
summary = {r[0]: [] for r in rules}
# Compare each splice rule against the same annotated genes.
with open(os.path.join(here, "test_results.tsv"), "w") as out:
    out.write("gene\trule\tpred_exons\tannot_exons\tprecision\trecall\textra_5prime\textra_3prime\tretained_intron_segments\tretained_intron_bp\tprotein_identity\n")
    for g, seq in genes:
        A = set(p for a, b in ann[g] for p in range(a, b + 1))
        a_start, a_end = min(A), max(A)
        a_intr = set(range(a_start, a_end + 1)) - A
        aprot = translate("".join(seq[a:b + 1] for a, b in ann[g])).rstrip("*")
        for name, d, acc, spl in rules:
            r = longest_spliced_orf(seq, d, acc, 40, 1000, spl)
            P = set(p for a, b in r["exons"] for p in range(a, b + 1))
            tp = len(P & A)
            ret = segments(P & a_intr)
            best, bi, bj, TH, TE, TF = fill(r["protein"], aprot, B62, 11, 1, set())
            sa, sb, *_ = traceback(r["protein"], aprot, bi, bj, TH, TE, TF)
            ident = 100 * sum(x == y and x != "-" for x, y in zip(sa, sb)) / len(aprot)
            row = dict(precision=100 * tp / len(P), recall=100 * tp / len(A),
                       e5=sum(p < a_start for p in P), e3=sum(p > a_end for p in P),
                       rs=len(ret), rbp=sum(b - a + 1 for a, b in ret), ident=ident,
                       exact=P == A)
            summary[name].append(row)
            out.write(f"{g}\t{name}\t{len(r['exons'])}\t{len(ann[g])}\t{row['precision']:.1f}\t{row['recall']:.1f}\t"
                      f"{row['e5']}\t{row['e3']}\t{row['rs']}\t{row['rbp']}\t{ident:.1f}\n")
print(f"{'rule':<18}{'precision %':>12}{'recall %':>10}{'exact':>7}{'5p extra bp':>12}{'3p extra bp':>12}"
      f"{'retained introns':>17}{'retained bp':>12}{'protein id %':>13}")
for name, rows in summary.items():
    m = lambda k: st.mean(x[k] for x in rows)
    print(f"{name:<18}{m('precision'):>12.1f}{m('recall'):>10.1f}{sum(x['exact'] for x in rows):>4}/12"
          f"{m('e5'):>12.1f}{m('e3'):>12.1f}{sum(x['rs'] for x in rows):>17}{m('rbp'):>12.1f}{m('ident'):>13.1f}")
