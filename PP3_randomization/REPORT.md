# PP3: Sequence Randomization

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*Randomize a sequence preserving its kmer word content (i.e., 1 letter, 2 letter, 3 letter, ...). This may be solved simply using sampling with or without replacement, but the kmer content of the randomized sequence will not exactly match the original sequence. A more complicated approach is to provide an exact solution using Euler's method. Input and output in FastA format. Your program should work for any alphanumeric letter sequence, but especially DNA and protein alphabets. kmer should be selectable in range 1 to 6 (or more). Additional output should show original and randomized kmer word content. Bonus: implement both a sampling solution and an exact solution using Euler's algorithm.*

## 2 Introduction

Shuffled sequences are the usual null model for judging alignment scores, but a plain letter shuffle destroys features like dinucleotide bias. I implemented both methods, so this covers the bonus. The sampling method builds a Markov chain of order k - 1 from the input and generates a new sequence of the same length, which only keeps word frequencies on average. The exact method makes every (k - 1) letter word a node and every kmer occurrence an edge, so the original sequence is one Eulerian path through that graph. Any other Eulerian path with the same start and end has identical counts for every word of length k or shorter. To pick one at random, the program first draws a random tree of "last exit" edges pointing toward the final node, using Wilson's random walk algorithm. It then shuffles the other edges at each node and walks the graph, taking each node's last exit edge last, the same strategy uShuffle uses (Jiang et al. 2008). The `--report` option prints original and shuffled word counts.

## 3 Results

I tested both methods on the first 3 kb of contig NODE_1 and the 449 residue protein g9, both from the BP4 fungal genome, using 20 shuffles for each k from 1 to 6.

| Data | k | Sampling: mean count difference | Euler: difference | Euler: % identity |
|---|---|---|---|---|
| DNA | 2 | 136 | 0 | 40.2 |
| DNA | 6 | 889 | 0 | 40.5 |
| Protein | 2 | 233 | 0 | 7.0 |
| Protein | 4 | 288 | 0 | 15.4 |
| Protein | 5 | 0 | 0 | 100.0 |

All 240 Euler shuffles preserved the kmer counts. I also listed every valid shuffle for three short sequences and ran at least 20,000 draws per sequence. Every valid shuffle came up. The chi square tests were consistent with equal frequencies in those three examples.

## 4 Discussion and answers

For an alignment control, I would use the Euler method because it keeps the word counts fixed. The sampling method drifted by hundreds of counts at higher k. I also expected more matches by chance in the DNA. About 89% of the bases were A or T, giving a baseline near 40% identity compared with about 6% for the protein.

At k = 5 and above, both methods kept giving me the original 449 residue protein. Almost every four residue stretch occurred only once, so there were very few places to choose a different next residue. Even at k = 4, identity was 15%, well above the 6% baseline. For this protein I would stick with k = 2 or 3 and check how much the sequence changes.

## 5 How to run

From the PP3_randomization folder, `python3 run_tests.py` reproduces the results table (a few seconds; expected output in expected_test_output.txt), and `python3 verify_uniform.py` repeats the uniformity check. A single shuffle is run with `python3 shuffle_kmer.py -i ../data/fungal_proteins.fa -k 2 -m euler -n 1 -s 7 --report -o out.fa`. All options are in README.md.
