#!/usr/bin/env python3
"""Pick multi exon genes from the BP4 fungal assembly for testing. Criteria:
complete Augustus model (start and stop codon, the stop codon merged into the last exon), gene score >= 0.9, at least
two introns, all introns <= 1000 bp, and an annotated protein that translates
cleanly. Each gene is cut out with 300 bp of flank on both sides and put on
the forward strand. Writes test_genes.fa and test_genes_annotation.tsv."""
import collections, os, random, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "common"))
from seqio import read_fasta, write_fasta, revcomp, translate
import argparse
ap = argparse.ArgumentParser(description="Pick 12 multi exon test genes from the BP4 assembly.")
ap.add_argument("--gtf", required=True, help="augustus.gtf from BP4")
ap.add_argument("--genome", required=True, help="f12spades.gt1000.aug.fa from BP4")
args = ap.parse_args()
GTF, FA = args.gtf, args.genome
genome = dict(read_fasta(FA))
genes, cds, feats = {}, collections.defaultdict(list), collections.defaultdict(set)
for l in open(GTF):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    if f[2] == "gene": genes[f[8]] = (f[0], int(f[3]), int(f[4]), f[6], float(f[5]))
    elif 'gene_id "' in f[8]:
        g = f[8].split('gene_id "')[1].split('"')[0]; feats[g].add(f[2])
        if f[2] in ("CDS", "stop_codon"): cds[g].append((int(f[3]), int(f[4])))
cands = []
# Keep the strand info here so the gene ends up facing the right way.
for g, (ctg, s, e, strand, score) in genes.items():
    ex = []                       # merge the stop codon into its neighbouring CDS
    for a, b in sorted(cds[g]):
        if ex and a <= ex[-1][1] + 1: ex[-1] = (ex[-1][0], max(b, ex[-1][1]))
        else: ex.append((a, b))
    if score < 0.9 or len(ex) < 3 or not {"start_codon", "stop_codon"} <= feats[g]: continue
    if any(b2 - a1 - 1 > 1000 for (a0, a1), (b2, b3) in zip(ex, ex[1:])): continue
    seq = genome["NODE_" + ctg.replace("f12spades", "")]
    lo, hi = max(1, ex[0][0] - 300), min(len(seq), ex[-1][1] + 300)
    region = seq[lo - 1:hi]
    rel = [(a - lo, b - lo) for a, b in ex]                      # 0 based, inclusive
    if strand == "-":
        region = revcomp(region); L = len(region)
        rel = sorted((L - 1 - b, L - 1 - a) for a, b in rel)
    c = "".join(region[a:b + 1] for a, b in rel)
    p = translate(c)
    if set(region) - set("ACGT") or not p.startswith("M") or not p.endswith("*") or "*" in p[:-1]: continue
    cands.append((g, region, rel))
rng = random.Random(10); rng.shuffle(cands); pick = cands[:12]
write_fasta([(g, r) for g, r, _ in pick], os.path.join(here, "test_genes.fa"))
with open(os.path.join(here, "test_genes_annotation.tsv"), "w") as f:
    f.write("gene\tregion_length\tannotated_exons_1based\n")
    for g, r, rel in pick:
        f.write(f"{g}\t{len(r)}\t{','.join(f'{a + 1}-{b + 1}' for a, b in rel)}\n")
print(f"{len(cands)} genes met the criteria; wrote 12")
