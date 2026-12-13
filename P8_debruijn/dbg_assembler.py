#!/usr/bin/env python3
"""P8: simulate a sequencing project and assemble it with a De Bruijn graph.

Pipeline
  1. random_genome   random DNA with chosen letter frequencies, optionally with
                     copies of a random repeat inserted (bonus)
  2. simulate_reads  fixed length reads at uniform random positions to a chosen
                     coverage, with random substitution errors
  3. count_kmers     kmers (with counts) from all reads
  4. build_graph     nodes are (k-1)mers, edges are distinct kmers
  5. unitigs         contigs are maximal unbranched paths; contigs break at
                     every node with more than one way in or out
  6. report / plot   contig sequences, the connections between contig ends, and
                     a drawing of the condensed graph (bonus)

Reads are taken from the forward strand only, so reverse complements are not
merged. This keeps the graph easy to follow and does not change the contig
counting that the Lander-Waterman comparison is about.

Example
  python3 dbg_assembler.py --length 5000 --read-length 100 --coverage 5 \
      --error-rate 0.0 -k 21 --seed 3 --out-prefix demo --plot
"""
import argparse
import math
import random
from collections import Counter, defaultdict


# 1. genome

def random_genome(length, freqs=(0.25, 0.25, 0.25, 0.25), rng=random,
                  repeat_length=0, repeat_copies=0):
    """Random DNA. freqs are the probabilities of A, C, G, T. If repeat_length
    and repeat_copies are set, one random repeat is generated and that many
    copies are written over random, nonoverlapping positions."""
    g = rng.choices("ACGT", weights=freqs, k=length)
    if repeat_length and repeat_copies:
        rep = rng.choices("ACGT", weights=freqs, k=repeat_length)
        slots = length // repeat_length
        if repeat_copies > slots:
            raise ValueError("too many repeat copies for this genome length")
        for s in rng.sample(range(slots), repeat_copies):
            g[s * repeat_length:(s + 1) * repeat_length] = rep
    return "".join(g)


# 2. reads

def simulate_reads(genome, read_length, coverage, error_rate, rng=random):
    """N = coverage * G / L reads at uniform random start positions. Each base
    is replaced by one of the other three bases with probability error_rate."""
    G = len(genome)
    n = max(1, round(coverage * G / read_length))
    other = {b: [x for x in "ACGT" if x != b] for b in "ACGT"}
    reads = []
    for _ in range(n):
        s = rng.randrange(0, G - read_length + 1)
        r = list(genome[s:s + read_length])
        if error_rate > 0:
            for i in range(read_length):
                if rng.random() < error_rate:
                    r[i] = rng.choice(other[r[i]])
        reads.append("".join(r))
    return reads


# 3. kmers

# kmer -> times seen in the reads (--min-count filtering happens later)
def count_kmers(reads, k):
    c = Counter()
    for r in reads:
        for i in range(len(r) - k + 1):
            c[r[i:i + k]] += 1
    return c


# 4. graph

def build_graph(kmers):
    """Return out edges and in degree for the (k-1)mer graph."""
    out = defaultdict(list)
    indeg = defaultdict(int)
    for km in kmers:
        a, b = km[:-1], km[1:]
        out[a].append(b)
        indeg[b] += 1
        indeg.setdefault(a, indeg.get(a, 0))
    return out, indeg


# 5. contigs

def unitigs(out, indeg):
    """Maximal unbranched paths. Returns a list of node paths."""
    nodes = sorted(set(indeg) | set(out))

    def simple(n):
        return indeg.get(n, 0) == 1 and len(out.get(n, ())) == 1

    paths, used = [], set()
    for n in nodes:
        if simple(n):
            continue
        for nxt in out.get(n, ()):
            p = [n, nxt]
            used.add((n, nxt))
            while simple(p[-1]):
                step = out[p[-1]][0]
                used.add((p[-1], step))
                p.append(step)
            paths.append(p)
    # isolated cycles made only of simple nodes
    for n in nodes:
        for nxt in out.get(n, ()):
            if (n, nxt) in used:
                continue
            p = [n, nxt]
            used.add((n, nxt))
            while p[-1] != n:
                step = out[p[-1]][0]
                used.add((p[-1], step))
                p.append(step)
            paths.append(p)
    return paths


# node path -> sequence (neighbors overlap, so add one base per step)
def spell(path):
    return path[0] + "".join(x[-1] for x in path[1:])


def assemble(reads, k, min_count=1):
    counts = count_kmers(reads, k)
    solid = [km for km, c in counts.items() if c >= min_count]
    out, indeg = build_graph(solid)
    paths = unitigs(out, indeg)
    contigs = []
    for i, p in enumerate(paths):
        s = spell(p)
        contigs.append({"id": f"ctg{i + 1}", "seq": s, "first": p[0], "last": p[-1],
                        "cov": sum(counts[s[j:j + k]] for j in range(len(p) - 1)) / (len(p) - 1)})
    # connections: contig A -> contig B when A's last node is B's first node
    starts = defaultdict(list)
    for c in contigs:
        starts[c["first"]].append(c["id"])
    for c in contigs:
        c["next"] = starts.get(c["last"], [])
    return contigs, counts


def n50(lengths):
    s = sorted(lengths, reverse=True)
    half, run = sum(s) / 2, 0
    for x in s:
        run += x
        if run >= half:
            return x
    return 0


def lander_waterman_contigs(G, L, coverage, k):
    """Expected number of islands N * exp(-c * sigma) with sigma = 1 - T/L,
    where T = k - 1 is the overlap two reads need in order to share a node."""
    n = round(coverage * G / L)
    c = n * L / G
    return n * math.exp(-c * (1 - (k - 1) / L))


# 6. output

def write_report(contigs, prefix):
    with open(prefix + "_contigs.fa", "w") as f:
        for c in contigs:
            f.write(f">{c['id']} len={len(c['seq'])} cov={c['cov']:.1f}\n{c['seq']}\n")
    with open(prefix + "_connections.tsv", "w") as f:
        f.write("contig\tlength\tmean_kmer_count\tconnects_to\n")
        for c in contigs:
            f.write(f"{c['id']}\t{len(c['seq'])}\t{c['cov']:.1f}\t{','.join(c['next']) or '-'}\n")


def plot_graph(contigs, prefix, max_nodes=300):
    """Draw the condensed graph with Graphviz (dot). Boxes are contigs, sized
    by length; arrows are shared (k-1)mers."""
    import subprocess
    if len(contigs) > max_nodes:
        print(f"graph has {len(contigs)} contigs, only drawing the {max_nodes} longest")
        keep = {c["id"] for c in sorted(contigs, key=lambda c: -len(c["seq"]))[:max_nodes]}
    else:
        keep = {c["id"] for c in contigs}
    lines = ["digraph DBG {", "  rankdir=LR; node [shape=box, style=filled, fontname=Helvetica, fontsize=9];"]
    longest = max(len(c["seq"]) for c in contigs)
    for c in contigs:
        if c["id"] not in keep:
            continue
        L = len(c["seq"])
        shade = "#9ecae1" if L >= 100 else "#fdd0a2"
        w = 0.4 + 2.5 * L / longest
        lines.append(f'  {c["id"]} [label="{c["id"]}\\n{L} bp\\ncov {c["cov"]:.1f}", width={w:.2f}, fillcolor="{shade}"];')
    for c in contigs:
        for n in c["next"]:
            if c["id"] in keep and n in keep:
                lines.append(f"  {c['id']} -> {n};")
    lines.append("}")
    open(prefix + "_graph.dot", "w").write("\n".join(lines))
    try:
        subprocess.run(["dot", "-Tpng", "-Gdpi=130", prefix + "_graph.dot", "-o", prefix + "_graph.png"], check=True)
    except (OSError, subprocess.CalledProcessError):
        print("Graphviz (dot) not found, so only " + prefix + "_graph.dot was written")
        return False
    return True


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--length", type=int, default=10000, help="genome length")
    p.add_argument("--freqs", default="0.25,0.25,0.25,0.25", help="A,C,G,T frequencies")
    p.add_argument("--repeat-length", type=int, default=0, help="bonus: length of an inserted repeat")
    p.add_argument("--repeat-copies", type=int, default=0, help="bonus: number of repeat copies")
    p.add_argument("--read-length", type=int, default=100)
    p.add_argument("--coverage", type=float, default=5)
    p.add_argument("--error-rate", type=float, default=0.0, help="per base substitution rate")
    p.add_argument("-k", type=int, default=21)
    p.add_argument("--min-count", type=int, default=1, help="drop kmers seen fewer times")
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("--out-prefix", default="assembly")
    p.add_argument("--plot", action="store_true", help="draw the condensed graph (needs Graphviz)")
    a = p.parse_args()

    rng = random.Random(a.seed)
    freqs = [float(x) for x in a.freqs.split(",")]
    genome = random_genome(a.length, freqs, rng, a.repeat_length, a.repeat_copies)
    reads = simulate_reads(genome, a.read_length, a.coverage, a.error_rate, rng)
    contigs, counts = assemble(reads, a.k, a.min_count)
    with open(a.out_prefix + "_genome.fa", "w") as f:
        f.write(f">genome len={len(genome)}\n{genome}\n")
    write_report(contigs, a.out_prefix)
    lens = [len(c["seq"]) for c in contigs]
    lw = lander_waterman_contigs(a.length, a.read_length, a.coverage, a.k)
    print(f"genome {a.length} bp, {len(reads)} reads of {a.read_length} bp, coverage {a.coverage}, "
          f"error rate {a.error_rate}, k = {a.k}")
    print(f"distinct kmers {len(counts)}, contigs {len(contigs)}, "
          f"contigs >= {a.read_length} bp {sum(x >= a.read_length for x in lens)}, "
          f"longest {max(lens) if lens else 0}, N50 {n50(lens)}, total {sum(lens)}")
    print(f"Lander-Waterman expected contigs: {lw:.2f}")
    print(f"wrote {a.out_prefix}_contigs.fa and {a.out_prefix}_connections.tsv")
    if a.plot and contigs:
        if plot_graph(contigs, a.out_prefix):
            print(f"wrote {a.out_prefix}_graph.png")


if __name__ == "__main__":
    main()
