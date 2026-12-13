# P8: De Bruijn Graph

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*Provide a program that generates a random DNA text (parameters: letter frequencies, length; bonus: simulate addition of repetitive sequences), simulates a sequencing project that generates reads of a fixed length (parameters: read_length, coverage, error rate), generates kmers from the reads (parameter: kmer length), and from the kmers constructs the De Bruijn graph and traces the resulting contigs, breaking the contigs at ambiguous connections. Provide a function to report the sequence fragments and connections between them. Bonus: plot a graph of the sequences and their connections. Testing: generate and assemble test sequences of varying lengths. Do sufficient repetitions to allow the calculation of robust average values. Compare and discuss the number of contigs to the number of contigs predicted by the Lander Waterman equation. Does error rate affect the accuracy of the Lander Waterman prediction?*

## 2 Introduction

I used the Lander-Waterman model to predict contig counts for clean reads with no repeats. The expected number of contigs is N e^(-cσ), where N is the read count and c = NL/G is coverage for read length L and genome length G. I used σ = 1 - T/L, with T = k - 1, because each graph node represents k - 1 bases.

I simulated reads from a random genome with optional repeats and substitution errors. Each distinct kmer connects its first and last k - 1 bases in the graph. The assembler follows each unbranched path to form a contig and records connections between contigs. With --plot, the program writes the graph in DOT format. Graphviz converts that file to PNG when the dot executable is available.

## 3 Results

In a 5 kb example at 5X coverage with k = 21, the error free assembly gave 4 contigs against an expected 4.6. In a second 5 kb genome with three copies of a 300 bp repeat (8X coverage), the repeat collapsed into one 301 bp contig with a mean kmer count of 23.1, compared with 4.1 to 8.4 for the other long contigs, and the graph branched at both of its ends (Figure 1).

![Figure 1. Condensed De Bruijn graph of the repeat genome. Each box is a contig labeled with its length and mean kmer count, blue for contigs of at least 100 bp and orange for shorter ones, and arrows show which contigs connect. ctg9 is the collapsed repeat, entered from two contigs and leaving to two.](demo_repeats_graph.png)

For error free reads, I ran 20 replicates at each of 3 genome lengths and 7 coverages, for 420 assemblies in total (Figure 2 and the table below).

![Figure 2. Mean number of contigs from error free reads (points, 20 replicates, error bars one standard deviation) compared with the Lander-Waterman prediction (lines) for three genome lengths, with 100 bp reads and k = 21.](lw_comparison.svg)

| G | c = 1 | c = 3 | c = 5 | c = 8 |
|---|---|---|---|---|
| 5 kb, expected / observed | 22.5 / 23.1 | 13.6 / 13.4 | 4.6 / 4.4 | 0.7 / 1.5 |
| 50 kb, expected / observed | 224.7 / 225.1 | 136.1 / 133.4 | 45.8 / 44.9 | 6.7 / 7.7 |

I then added errors to a 20 kb genome (20 replicates each):

| Coverage | Expected | 0% | 0.1% | 1% | 1%, singletons removed |
|---|---|---|---|---|---|
| 2X | 80.8 | 79.7 | 162.2 | 721.2 | 199.7 |
| 8X | 2.7 | 2.9 | 418.9 | 3309.1 | 101.0 |

To check the program, I compared its contig count with an island count calculated directly from the read positions in 60 error free runs. The two agreed every time, and every contig was an exact piece of the genome.

## 4 Discussion and answers

Without errors, the observed counts fall within one standard deviation of the Lander-Waterman prediction in 20 of the 21 settings. The one exception is 8X coverage on the 5 kb genome (1.45 contigs observed against 0.66 expected), because the formula approaches zero while an assembly always has at least one contig.

One wrong base can affect up to k overlapping kmers. Each new branch can end a contig, which explains how a small error rate broke the assembly into hundreds of pieces at 8X. More reads also gave errors more chances to add branches. At 1% error and 8X, removing singletons cut the mean from 3,309 to 101 contigs. At 2X, a correct stretch of the genome might have only one read covering it. The same filter then threw out real sequence along with the errors.

## 5 How to run

From the P8_debruijn folder, `python3 run_tests.py` reproduces both tables and Figure 2 (about 1.5 minutes). A single assembly is run with `python3 dbg_assembler.py --length 5000 --read-length 100 --coverage 5 --error-rate 0.0 -k 21 --seed 3 --out-prefix demo_clean --plot`, and `python3 verify_islands.py` repeats the island check. All options are in README.md.
