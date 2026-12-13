#!/usr/bin/env python3
"""PP3: randomize a sequence while preserving its kmer word content.

Two methods are implemented.

  sample : a Markov chain of order k-1 is built from the kmer counts of the
           input and a new sequence of the same length is generated from it.
           This is sampling WITH replacement, so kmer counts are only
           approximately preserved.

  euler  : exact method. Every (k-1)mer is a node and every kmer occurrence
           is an edge, so the original sequence is one Eulerian path through
           this multigraph. A random Eulerian path with the same start and end
           node is drawn by (1) choosing a random spanning arborescence of
           "last exit" edges that points at the end node, using Wilson's
           loop erased random walk, (2) shuffling the remaining out edges of
           every node, and (3) walking the graph, always leaving a node by its
           last exit edge last. Every kmer (and every shorter word) count is
           then exactly the same as in the input (Kandel et al. 1996;
           Jiang et al. 2008, uShuffle).

Usage:
  python3 shuffle_kmer.py -i input.fa -k 3 -m euler -n 5 -o shuffled.fa --report
"""
import argparse
import os
import random
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from seqio import read_fasta, write_fasta  # noqa: E402


def kmer_counts(seq, k):
    return Counter(seq[i:i + k] for i in range(len(seq) - k + 1))


def shuffle_sample(seq, k, rng):
    """Order k-1 Markov chain sampling (approximate)."""
    if k == 1:
        return "".join(rng.choice(seq) for _ in seq)
    trans = defaultdict(list)
    for i in range(len(seq) - k + 1):
        trans[seq[i:i + k - 1]].append(seq[i + k - 1])
    out = list(seq[:k - 1])          # start from the original first word
    while len(out) < len(seq):
        ctx = "".join(out[-(k - 1):])
        if ctx not in trans:         # dead end (only the very last word): restart
            ctx = rng.choice(list(trans))
            out.extend(ctx)
            continue
        out.append(rng.choice(trans[ctx]))
    return "".join(out[:len(seq)])


def shuffle_euler(seq, k, rng):
    """Exact kmer preserving shuffle with a random Eulerian path."""
    if k == 1:
        s = list(seq)
        rng.shuffle(s)
        return "".join(s)
    if len(seq) <= k:
        return seq
    w = k - 1
    edges = defaultdict(list)           # node -> list of next letters (multigraph)
    for i in range(len(seq) - w):
        edges[seq[i:i + w]].append(seq[i + w])
    start, end = seq[:w], seq[-w:]

    # Wilson's algorithm: random arborescence oriented toward `end`.
    # Walking forward along random out edges until we hit the tree gives a
    # tree of "last exit" edges in which every node can reach `end`.
    in_tree = {end}
    last = {}
    nodes = list(edges.keys())
    for u in nodes:
        nxt = {}
        v = u
        while v not in in_tree:
            nxt[v] = rng.randrange(len(edges[v]))   # index of chosen out edge
            v = v[1:] + edges[v][nxt[v]]
        v = u
        while v not in in_tree:                     # loop erased path joins tree
            last[v] = nxt[v]
            in_tree.add(v)
            v = v[1:] + edges[v][nxt[v]]

    # Shuffle the other out edges and put the last exit edge at the end.
    order = {}
    for v, outs in edges.items():
        if v in last:
            keep = outs[last[v]]
            rest = outs[:last[v]] + outs[last[v] + 1:]
            rng.shuffle(rest)
            order[v] = rest + [keep]
        else:                                       # the end node
            rest = outs[:]
            rng.shuffle(rest)
            order[v] = rest
    pos = {v: 0 for v in order}

    out = list(start)
    v = start
    for _ in range(len(seq) - w):
        c = order[v][pos[v]]
        pos[v] += 1
        out.append(c)
        v = v[1:] + c
    return "".join(out)


def compare(orig, shuf, k):
    """Total absolute difference in counts of words of length 1..k."""
    diffs = {}
    for j in range(1, k + 1):
        a, b = kmer_counts(orig, j), kmer_counts(shuf, j)
        diffs[j] = sum(abs(a[x] - b[x]) for x in set(a) | set(b))
    return diffs


def word_table(orig, shuf, k, top=12):
    a, b = kmer_counts(orig, k), kmer_counts(shuf, k)
    words = sorted(set(a) | set(b), key=lambda x: (-a[x], x))[:top]
    lines = [f"  {'word':<8}{'original':>9}{'shuffled':>9}"]
    for x in words:
        lines.append(f"  {x:<8}{a[x]:>9}{b[x]:>9}")
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="input FASTA file")
    p.add_argument("-o", "--output", help="output FASTA (default: stdout)")
    p.add_argument("-k", type=int, default=2, help="word length to preserve (1 or more)")
    p.add_argument("-m", "--method", choices=["sample", "euler"], default="euler")
    p.add_argument("-n", type=int, default=1, help="shuffled copies per input sequence")
    p.add_argument("-s", "--seed", type=int, default=None, help="random seed")
    p.add_argument("--report", action="store_true", help="print original vs shuffled word counts")
    args = p.parse_args()
    if args.k < 1:
        p.error("k must be at least 1")

    rng = random.Random(args.seed)
    fn = shuffle_euler if args.method == "euler" else shuffle_sample
    out = []
    for name, seq in read_fasta(args.input):
        for r in range(args.n):
            s = fn(seq, args.k, rng)
            out.append((f"{name}_shuf{r + 1} method={args.method} k={args.k}", s))
            if args.report:
                d = compare(seq, s, args.k)
                print(f"# {name} copy {r + 1}: length {len(seq)} -> {len(s)}", file=sys.stderr)
                print("# total |count difference| by word length: " +
                      ", ".join(f"{j}:{d[j]}" for j in d), file=sys.stderr)
                print(word_table(seq, s, args.k), file=sys.stderr)
    text = write_fasta(out)
    if args.output:
        open(args.output, "w").write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
