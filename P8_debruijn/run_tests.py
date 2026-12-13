#!/usr/bin/env python3
"""P8 testing: assemble many simulated genomes and compare the number of
contigs with the Lander-Waterman prediction, with and without read errors.
Writes lw_test_results.tsv, error_test_results.tsv and lw_comparison.svg."""
import random, statistics as st, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dbg_assembler import random_genome, simulate_reads, assemble, lander_waterman_contigs

REPS, L, K = 20, 100, 21
rng = random.Random(2026)

def run(G, c, err, min_count=1):
    g = random_genome(G, rng=rng)
    reads = simulate_reads(g, L, c, err, rng)
    contigs, _ = assemble(reads, K, min_count)
    lens = [len(x["seq"]) for x in contigs]
    return len(contigs), sum(x >= L for x in lens)

# Start with clean reads to check the coverage prediction.
with open("lw_test_results.tsv", "w") as f:
    f.write("genome_length\tcoverage\tLW_expected\tmean_contigs\tsd_contigs\n")
    for G in (5000, 20000, 50000):
        for c in (1, 2, 3, 4, 5, 6, 8):
            obs = [run(G, c, 0.0)[0] for _ in range(REPS)]
            lw = lander_waterman_contigs(G, L, c, K)
            f.write(f"{G}\t{c}\t{lw:.2f}\t{st.mean(obs):.2f}\t{st.stdev(obs):.2f}\n")
            print(G, c, round(lw, 2), st.mean(obs), round(st.stdev(obs), 2), flush=True)

# Now add errors and see what happens when we drop rare kmers.
with open("error_test_results.tsv", "w") as f:
    f.write("coverage\terror_rate\tmin_count\tLW_expected\tmean_all_contigs\tmean_contigs_ge_100bp\tsd_contigs_ge_100bp\n")
    G = 20000
    for c in (2, 4, 8):
        lw = lander_waterman_contigs(G, L, c, K)
        for err in (0.0, 0.001, 0.005, 0.01):
            for mc in (1, 2):
                r = [run(G, c, err, mc) for _ in range(REPS)]
                a = [x[0] for x in r]; b = [x[1] for x in r]
                f.write(f"{c}\t{err}\t{mc}\t{lw:.2f}\t{st.mean(a):.1f}\t{st.mean(b):.1f}\t{st.stdev(b):.1f}\n")
                print(c, err, mc, round(lw, 2), st.mean(a), st.mean(b), flush=True)

# plot as a plain SVG file (no plotting library needed, opens in any web browser)
import math
rows = [l.rstrip().split("\t") for l in open("lw_test_results.tsv")][1:]
W, H, left, right, top, bottom = 650, 420, 70, 190, 40, 50
xs = [float(x[1]) for x in rows]
ys = [float(x[2]) for x in rows] + [float(x[3]) + float(x[4]) for x in rows] + \
     [max(float(x[3]) - float(x[4]), 0.3) for x in rows] + [max(float(x[2]), 0.3) for x in rows]
x0, x1 = 0.5, max(xs) + 0.5
y0, y1 = math.floor(math.log10(min(ys))), math.ceil(math.log10(max(ys)))
def px(x): return left + (x - x0) / (x1 - x0) * (W - left - right)
def py(y): return top + (y1 - math.log10(max(y, 10 ** y0))) / (y1 - y0) * (H - top - bottom)
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="Arial" font-size="11">',
       f'<rect width="{W}" height="{H}" fill="white"/>',
       f'<text x="{(W - right + left) / 2}" y="22" text-anchor="middle" font-size="12">Contigs vs Lander-Waterman prediction (no errors, k = 21, L = 100)</text>',
       f'<rect x="{left}" y="{top}" width="{W - left - right}" height="{H - top - bottom}" fill="none" stroke="black"/>']
for e in range(y0, y1 + 1):   # log axis ticks
    y = py(10 ** e)
    svg.append(f'<line x1="{left - 4}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="black"/>')
    svg.append(f'<text x="{left - 7}" y="{y + 4:.1f}" text-anchor="end">{10 ** e:g}</text>')
for c in sorted(set(xs)):
    x = px(c)
    svg.append(f'<line x1="{x:.1f}" y1="{H - bottom}" x2="{x:.1f}" y2="{H - bottom + 4}" stroke="black"/>')
    svg.append(f'<text x="{x:.1f}" y="{H - bottom + 17}" text-anchor="middle">{c:g}</text>')
svg.append(f'<text x="{(W - right + left) / 2}" y="{H - 12}" text-anchor="middle">coverage (c)</text>')
svg.append(f'<text x="18" y="{(H - bottom + top) / 2}" text-anchor="middle" transform="rotate(-90 18 {(H - bottom + top) / 2})">number of contigs</text>')
for n, (G, col) in enumerate(zip(("5000", "20000", "50000"), ("#3182bd", "#e6550d", "#31a354"))):
    r = [x for x in rows if x[0] == G]
    pts = " ".join(f"{px(float(x[1])):.1f},{py(float(x[2])):.1f}" for x in r)
    svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="1.5"/>')
    for x in r:
        cx, m, sd = px(float(x[1])), float(x[3]), float(x[4])
        lo, hi = py(max(m - sd, 10 ** y0)), py(m + sd)
        svg.append(f'<line x1="{cx:.1f}" y1="{lo:.1f}" x2="{cx:.1f}" y2="{hi:.1f}" stroke="{col}"/>')
        for yy in (lo, hi):
            svg.append(f'<line x1="{cx - 3:.1f}" y1="{yy:.1f}" x2="{cx + 3:.1f}" y2="{yy:.1f}" stroke="{col}"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{py(m):.1f}" r="3.5" fill="{col}"/>')
    ly = top + 15 + 36 * n   # legend
    lx = W - right + 12
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx + 20}" y2="{ly}" stroke="{col}" stroke-width="1.5"/>')
    svg.append(f'<text x="{lx + 26}" y="{ly + 4}">LW expected, G = {int(G) // 1000} kb</text>')
    svg.append(f'<circle cx="{lx + 10}" cy="{ly + 16}" r="3.5" fill="{col}"/>')
    svg.append(f'<text x="{lx + 26}" y="{ly + 20}">observed, G = {int(G) // 1000} kb</text>')
svg.append("</svg>")
open("lw_comparison.svg", "w").write("\n".join(svg) + "\n")
