#!/usr/bin/env python3
"""Build the PP4 protein training and test sets from the BP4 fungal genome.

For each Augustus gene, only the first transcript (.t1) is used, so
alternative transcripts of the same gene are never merged. A protein is kept
if the model has a start and a stop codon, translates to a protein that
begins with M, ends at the stop and has no internal stop or unknown residue,
and is 200 to 700 residues long. Proteins are then filtered for redundancy
in gene order: a protein is dropped if it shares 3 or more distinct 5 letter
words with any protein already kept. The kept proteins are shuffled with a
fixed seed and the first 1200 + 200 are taken. As a final check, the 300
pairs among them that share the most 4 letter words are aligned (BLOSUM62,
gaps 11 and 1), and one member of any pair above 30% identity is replaced by
the next protein in the shuffled list, repeating until no checked pair is
above 30%. The first 1200 become the training set and the next 200 the test
set.

Usage
  python3 make_protein_set.py --gtf augustus.gtf --genome f12spades.gt1000.aug.fa
Writes protein_train.fa and protein_test.fa in this folder.
"""
import argparse
import os
import random
import re
import sys
from collections import defaultdict

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from seqio import read_fasta, write_fasta, revcomp, translate, read_matrix  # noqa: E402
sys.path.insert(0, here)
from check_similarity import identity, top_pairs  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--gtf", required=True, help="Augustus GTF file from BP4")
ap.add_argument("--genome", required=True, help="genome FASTA from BP4 (contigs named NODE_n)")
ap.add_argument("--min-len", type=int, default=200)
ap.add_argument("--max-len", type=int, default=700)
ap.add_argument("--word", type=int, default=5, help="word length for the redundancy filter")
ap.add_argument("--max-shared", type=int, default=2, help="largest number of shared words allowed")
ap.add_argument("--train", type=int, default=1200)
ap.add_argument("--test", type=int, default=200)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--check-pairs", type=int, default=300, help="most similar pairs to align in the final check")
ap.add_argument("--max-identity", type=float, default=30.0)
args = ap.parse_args()

genome = {name.split()[0]: seq.upper() for name, seq in read_fasta(args.genome)}

order, cds, feats, info = [], defaultdict(list), defaultdict(set), {}
for line in open(args.gtf):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    if f[2] == "transcript":
        t = f[8].strip()
        if t.endswith(".t1"):
            order.append(t)
        continue
    m = re.search(r'transcript_id "([^"]+)"', f[8])
    if not m or not m.group(1).endswith(".t1"):
        continue
    t = m.group(1)
    feats[t].add(f[2])
    info[t] = ("NODE_" + f[0].replace("f12spades", ""), f[6])
    if f[2] in ("CDS", "stop_codon"):
        cds[t].append((int(f[3]), int(f[4])))

proteins = []
# Put the coding pieces in transcript order before translating.
for t in order:
    if not {"start_codon", "stop_codon"} <= feats[t]:
        continue
    ctg, strand = info[t]
    seq = genome[ctg]
    coding = "".join(seq[a - 1:b] for a, b in sorted(cds[t]))
    if strand == "-":
        coding = revcomp(coding)
    p = translate(coding)
    if not p.startswith("M") or not p.endswith("*"):
        continue
    p = p[:-1]
    if "*" in p or "X" in p or not args.min_len <= len(p) <= args.max_len:
        continue
    proteins.append((t.split(".")[0], p))
print(f"{len(proteins)} complete proteins of {args.min_len} to {args.max_len} residues")

kept, index = [], defaultdict(set)
for name, p in proteins:
    words = {p[i:i + args.word] for i in range(len(p) - args.word + 1)}
    shared = defaultdict(int)
    for w in words:
        for j in index[w]:
            shared[j] += 1
    if any(n > args.max_shared for n in shared.values()):
        continue
    for w in words:
        index[w].add(len(kept))
    kept.append((name, p))
print(f"{len(kept)} nonredundant proteins after the {args.word} letter word filter")

rng = random.Random(args.seed)
rng.shuffle(kept)
n = args.train + args.test
sel, pool = kept[:n], kept[n:]
B62 = read_matrix(os.path.join(here, "..", "matrices", "BLOSUM62"))
checked, replaced = set(), 0
while True:
    seqs = [p for _, p in sel]
    drop = set()
    for a, b in top_pairs(seqs, 4, args.check_pairs):
        key = (sel[a][0], sel[b][0])
        if key in checked or a in drop or b in drop:
            continue
        checked.add(key)
        if identity(seqs[a], seqs[b], B62, 11, 1) > args.max_identity:
            drop.add(b)
    if not drop:
        break
    replaced += len(drop)
    sel = [r for i, r in enumerate(sel) if i not in drop]
    sel += pool[:len(drop)]
    pool = pool[len(drop):]
print(f"alignment check: {len(checked)} pairs aligned, {replaced} proteins replaced for identity above {args.max_identity:g}%")
train, test = sel[:args.train], sel[args.train:n]
write_fasta(train, os.path.join(here, "protein_train.fa"))
write_fasta(test, os.path.join(here, "protein_test.fa"))
print(f"training: {len(train)} proteins, {sum(len(p) for _, p in train)} residues")
print(f"test: {len(test)} proteins, {sum(len(p) for _, p in test)} residues")
