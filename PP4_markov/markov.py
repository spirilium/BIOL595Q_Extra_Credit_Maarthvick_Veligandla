#!/usr/bin/env python3
"""PP4: Markov models of order 0 to N for protein or DNA sequences.

train     count (context, next letter) pairs in the training FASTA. An order N
          model gives P(letter | previous N letters). Each context gets a
          total pseudocount alpha (default 1) spread over the letters in
          proportion to their overall (order 0) frequency, so unseen contexts
          fall back to the background composition:
          P(c | ctx) = (n(ctx, c) + alpha * p0(c)) / (n(ctx) + alpha)
generate  sample new sequences from a trained model. The first N letters of
          each sequence are drawn from the lower order models, as is usual.
test      compare kmer counts of generated sequences with those of a real,
          held out test set with a chi square test of homogeneity (2 x K
          contingency table). Words seen fewer than 10 times in the test set
          are pooled into one "other" category, so expected counts stay
          above about 5 and all comparisons use the same categories. Because real sequences from
          different genes or regions also differ from each other, the same
          statistic is computed for random sets of real training sequences
          against the test set ("real" rows). A model counts as sufficient
          when its chi square is no larger than the 95th percentile of the
          real vs real values (last column = fraction of replicates above it).

Usage
  python3 markov.py --alphabet protein --train protein_train.fa \
      --test protein_test.fa --max-order 3 --test-k 1 2 --reps 20
"""
import argparse
import os
import random
import sys
from collections import Counter

import numpy as np
from scipy.stats import chi2_contingency

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from seqio import read_fasta, write_fasta  # noqa: E402

ALPHABETS = {"protein": "ACDEFGHIKLMNPQRSTVWY", "dna": "ACGT"}


class MarkovModel:
    def __init__(self, order, alphabet, alpha=1.0, background=None):
        self.order, self.alphabet, self.alpha = order, alphabet, alpha
        self.background = background
        self.index = {c: i for i, c in enumerate(alphabet)}
        self.counts = Counter()

    def train(self, seqs):
        n = self.order
        for s in seqs:
            for i in range(n, len(s)):
                ctx, nxt = s[i - n:i], s[i]
                if nxt in self.index and all(c in self.index for c in ctx):
                    self.counts[(ctx, nxt)] += 1
        return self

    def prob_table(self, ctx):
        row = np.array([self.counts[(ctx, c)] for c in self.alphabet], dtype=float)
        bg = self.background if self.background is not None else np.full(len(self.alphabet), 1 / len(self.alphabet))
        return (row + self.alpha * bg) / (row.sum() + self.alpha)

    def n_parameters(self):
        a = len(self.alphabet)
        return a ** self.order * (a - 1)


# order 0 frequencies double as the pseudocount background for higher orders
def train_models(seqs, max_order, alphabet, alpha=1.0):
    m0 = MarkovModel(0, alphabet, alpha).train(seqs)
    bg = m0.prob_table("")
    return [m0] + [MarkovModel(n, alphabet, alpha, bg).train(seqs) for n in range(1, max_order + 1)]


def generate(models, order, length, rng):
    """Sample one sequence of the given length from the order `order` model."""
    alphabet = models[0].alphabet
    cache = {}
    out = []
    for i in range(length):
        n = min(order, i)
        ctx = "".join(out[i - n:i]) if n else ""
        key = (n, ctx)
        if key not in cache:
            cache[key] = np.cumsum(models[n].prob_table(ctx))
        out.append(alphabet[int(np.searchsorted(cache[key], rng.random(), side="right"))])
    return "".join(out)


def kmer_counts(seqs, k, alphabet):
    ok = set(alphabet)
    c = Counter()
    for s in seqs:
        for i in range(len(s) - k + 1):
            w = s[i:i + k]
            if set(w) <= ok:
                c[w] += 1
    return c


def chi2_test(real, gen, keep):
    """Chi square test of homogeneity for two kmer count tables. Words in
    `keep` are their own category; every other word goes into one pooled
    category, so every comparison for a given k has the same categories."""
    row_r = [real[w] for w in keep] + [sum(real.values()) - sum(real[w] for w in keep)]
    row_g = [gen[w] for w in keep] + [sum(gen.values()) - sum(gen[w] for w in keep)]
    table = np.array([row_r, row_g], dtype=float)
    table = table[:, table.sum(axis=0) > 0]
    stat, p, dof, _ = chi2_contingency(table, correction=False)
    return stat, p, dof


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alphabet", choices=list(ALPHABETS), required=True)
    ap.add_argument("--train", required=True)
    ap.add_argument("--test", required=True, help="held out real sequences for the chi square tests")
    ap.add_argument("--max-order", type=int, default=3)
    ap.add_argument("--test-k", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--reps", type=int, default=20, help="generated replicate sets per model")
    ap.add_argument("--alpha", type=float, default=1.0, help="total pseudocount per context")
    ap.add_argument("--control-reps", type=int, default=100, help="real vs real comparisons")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--write-examples", help="write one generated set per order to this FASTA prefix")
    a = ap.parse_args()

    alphabet = ALPHABETS[a.alphabet]
    rng = random.Random(a.seed)
    train = [s for _, s in read_fasta(a.train)]
    test = [s for _, s in read_fasta(a.test)]
    models = train_models(train, a.max_order, alphabet, a.alpha)
    test_lens = [len(s) for s in test]
    real_counts = {k: kmer_counts(test, k, alphabet) for k in a.test_k}
    keep = {k: sorted(w for w, c in real_counts[k].items() if c >= 10) for k in a.test_k}

    print(f"# training: {len(train)} sequences, {sum(map(len, train))} letters; "
          f"test: {len(test)} sequences, {sum(test_lens)} letters")
    print("order\tparameters\tk\tmean_chi2\tmean_dof\tmedian_p\tfraction_p<0.05\tfraction_above_real95")
    # control: real vs real. Random sets of training sequences with about the
    # same total length as the test set, compared with the test set.
    total = sum(test_lens)
    ctrl = {k: [] for k in a.test_k}
    for r in range(a.control_reps):
        pick, L = [], 0
        for s in rng.sample(train, len(train)):
            if L >= total:
                break
            pick.append(s); L += len(s)
        for k in a.test_k:
            ctrl[k].append(chi2_test(real_counts[k], kmer_counts(pick, k, alphabet), keep[k]))
    real95 = {}
    for k in a.test_k:
        st = np.array([x[0] for x in ctrl[k]]); ps = np.array([x[1] for x in ctrl[k]])
        real95[k] = np.percentile(st, 95)
        print(f"real\t-\t{k}\t{st.mean():.1f}\t{np.mean([x[2] for x in ctrl[k]]):.0f}\t{np.median(ps):.3g}\t{(ps < 0.05).mean():.2f}\t(95th percentile {real95[k]:.1f})")
    for n, m in enumerate(models):
        results = {k: [] for k in a.test_k}
        for r in range(a.reps):
            gen = [generate(models, n, L, rng) for L in test_lens]   # same lengths as the real set
            if a.write_examples and r == 0:
                write_fasta([(f"order{n}_seq{i + 1}", s) for i, s in enumerate(gen)],
                            f"{a.write_examples}_order{n}.fa")
            for k in a.test_k:
                results[k].append(chi2_test(real_counts[k], kmer_counts(gen, k, alphabet), keep[k]))
        for k in a.test_k:
            st = np.array([x[0] for x in results[k]]); ps = np.array([x[1] for x in results[k]])
            dof = np.mean([x[2] for x in results[k]])
            print(f"{n}\t{m.n_parameters()}\t{k}\t{st.mean():.1f}\t{dof:.0f}\t{np.median(ps):.3g}\t{(ps < 0.05).mean():.2f}\t{(st > real95[k]).mean():.2f}")


if __name__ == "__main__":
    main()
