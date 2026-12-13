# P7: Tree Arrangement

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*Given a tree, such as one from P5 or P6, write a program to rearrange the tree by rotating around internal nodes so that the distance between adjacent terminal nodes is minimized. Use at least 50 taxa. Use a Blosum62 scoring table to calculate distances. Report trees before and after rearrangement (draw trees), and sum of the pairwise distances between leaf nodes. Do enough replicates, probably at least 20, to compare the mean and standard deviation between the original and rearranged and show that the distance is significantly decreased. You could use a genetic algorithm (GA) for this optimization, but you can use any approach you want. +25 pts: compare a greedy approach to a GA approach.*

## 2 Introduction

Rotating an internal node swaps its two subtrees. This changes the order in which the leaves are drawn without changing the tree itself, so a 50 taxon tree has 2^49 possible drawings. Instead of calling the PP5 simulator, tree_arrange.py builds its own test trees, which keeps every tree at exactly 50 leaves and makes 20 replicates quick to generate. It grows a random binary tree with 50 leaves, assigns each branch an exponentially distributed number of mutations (mean 15), and evolves a real 449 residue fungal protein (g9 from BP4) down the tree. Each mutation replaces a residue using the substitution frequencies implied by BLOSUM62. The distance between leaves x and y is d = 1 - S(x, y) / ((S(x, x) + S(y, y)) / 2), where S is the BLOSUM62 score summed over all positions, and the objective is the sum of distances between adjacent leaves.

The greedy search visits internal nodes in random order and keeps a flip if it lowers the score. It stops when no single flip helps. The genetic algorithm (GA) encodes 49 flips as bits. I used 100 individuals, tournament selection, uniform crossover, a mutation probability of 1/49 per bit and elitism for 300 generations.

For a benchmark, I used the exact ordering method of Bar-Joseph et al. (2001). For each subtree, I kept the lowest score for each possible pair of left and right endpoints. When joining two subtrees, only the two tips at their shared boundary add a new distance. I checked the result by trying all 128 rotations on each of 20 eight tip trees. Both methods gave the same minimum every time.

## 3 Results

Each of 20 replicate trees started from a random rotation, which is the "original" (results.tsv).

| Ordering | Mean sum of adjacent distances | SD |
|---|---|---|
| Original | 6.293 | 0.484 |
| Greedy | 5.948 | 0.457 |
| GA | 5.861 | 0.456 |
| Exact optimum | 5.849 | 0.452 |

Both methods lowered the distance in every replicate. In paired t tests, the decrease from the original was significant for greedy (t = 15.5, p = 3.1 × 10^-12) and for the GA (t = 18.1, p = 1.9 × 10^-13), and the GA beat greedy (t = 6.3, p = 4.5 × 10^-6). The GA reached the exact optimum in 4 of 20 trees and was within 0.2% of it on average, while greedy never reached it and averaged 1.7% above it. Figures 1 and 2 show replicate 1 before and after rearrangement (6.958 to 6.560), and trees_rep1.nwk has the same trees in Newick format.

![Figure 1. Replicate 1 before rearrangement, in its original random rotation (sum of adjacent leaf distances 6.958).](tree_rep1_original.svg)

![Figure 2. The same tree after GA rearrangement (6.560). The branching structure is unchanged; only the order of the subtrees differs.](tree_rep1_GA.svg)

## 4 Discussion and answers

Across 20 trees, the genetic algorithm lowered the mean sum of distances between neighboring tips from 6.293 to 5.861, a drop of 6.9%. The exact method gave a mean of 5.849, so the genetic algorithm finished 0.2% above it. Both searches changed which tips sat next to each other while preserving the branching structure.

A single flip can make the score worse even when a second flip would bring it below the starting score. The greedy search rejects that first move. The genetic algorithm can combine flips from different solutions, and it came closer to the minimum on 19 of the 20 trees. Greedy did slightly better on the other one. The tradeoff was about 30,000 score calculations for the genetic algorithm versus a few hundred for greedy. For these 50 tip trees I would use the exact method. It found the minimum in under a second.

## 5 How to run

From the P7_tree_arrangement folder, `python3 tree_arrange.py --taxa 50 --reps 20 --seed 1 --draw` reproduces the table, the t tests and both figures (about 20 seconds; expected output in expected_output.txt). `python3 verify_optimal.py` repeats the brute force check. All options are in README.md.
