# PP6: Parsimony/UPGMA Trees

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*6.1 Parsimony: implement the parsimony algorithm as described in class. For 50 random trees with 20 leaf nodes, calculate the tree lengths and report the true tree lengths (known from the simulation) and estimated tree length (from parsimony). Calculate the mean and standard deviation of the difference between the known and estimated tree lengths. Repeat for evolutionary distances of 50%, 100%, 200%. Are there significant differences between the known and estimated trees? 6.2 UPGMA: do the same for UPGMA trees. Use 50 random trees with 20 leaf nodes. Use the observed mutational distances to construct trees, and compare the estimated distances from the tree to the known true distances from the simulation. Calculate the mean and standard deviation of the RMS difference between the known and estimated numbers of mutations. Repeat for evolutionary distances of 50%, 100%, 200%. Are there significant differences between the known and estimated trees?*

## 2 Introduction and methods

I used the substitution matrix from PP5, derived from BLOSUM62, scaled to 1% expected change per step. Each simulation started with a random 100 residue protein. I repeated the branching and extinction process until 20 tips survived. At each time point (50, 100 and 200 PAM steps from root to tip), I simulated 50 trees.

For parsimony, I used Fitch's algorithm on the true topology. Moving from the leaves toward the root, each node gets the intersection of its children's residue sets if that is not empty. Otherwise it gets the union, and one change is counted. The parsimony length is the total over all 100 sites. The true length is the number of mutations that really happened on all branches below the root.

For UPGMA, I built a tree from the observed number of differences, repeatedly joining the closest pair and averaging distances weighted by cluster size. The tree distance between two leaves is twice the height of their common ancestor. For each tree I calculated the RMS difference between these tree distances and the true pairwise mutation counts. As an extra comparison, I repeated UPGMA with distances corrected by Kimura's protein formula, d = -ln(1 - p - 0.2p²).

verify.py checks both algorithms. Fitch gave the same length as an independent Sankoff calculation on 200 random trees, and UPGMA reproduced ultrametric input distances exactly on 50 trees.

## 3 Results

| Distance | True length | Parsimony length | True minus parsimony, mean (SD) | Share recovered | t test |
|---|---|---|---|---|---|
| 50 PAM | 260.8 | 231.7 | 29.1 (11.6) | 89.1% | t = 17.8, p = 4.5 × 10^-23 |
| 100 PAM | 516.1 | 405.7 | 110.4 (34.8) | 79.0% | t = 22.4, p = 1.9 × 10^-27 |
| 200 PAM | 1036.2 | 658.8 | 377.4 (126.2) | 64.4% | t = 21.2, p = 2.7 × 10^-26 |

| Distance | UPGMA RMS, observed distances, mean (SD) | UPGMA RMS, Kimura corrected, mean (SD) |
|---|---|---|
| 50 PAM | 20.1 (6.4) | 7.3 (2.7) |
| 100 PAM | 60.1 (17.4) | 22.8 (17.3) |
| 200 PAM | 158.1 (41.3) | 222.0 (93.9) |

## 4 Discussion and answers

Parsimony underestimated tree length significantly at all three distances. For parsimony, the t statistics ranged from about 18 to 22. At 50 PAM, parsimony missed 11% of the recorded changes. At 200 PAM, it missed 36%. Fitch's algorithm gives the minimum number of changes needed to explain the residues at the tips. A second substitution at the same site can erase the first one, so even with the correct branching order I could only recover part of the history.

For UPGMA, I compared the distances in the reconstructed tree with the recorded numbers of mutations between tips. The root mean square (RMS) error rose from 20.1 mutations at 50 PAM to 158.1 at 200 PAM. I then applied the Kimura correction to account for repeated changes at the same site. At 50 PAM the error dropped to 7.3, and at 100 PAM it dropped from 60.1 to 22.8. At 200 PAM it rose to 222.0. About 30% of the tip pairs differed at too many sites for the formula to give a valid distance. The code assigns those pairs 1.5 times the largest valid distance. That choice affects the final error, so I would be cautious about using the 200 PAM result to judge UPGMA itself. The simulation used the same rate across lineages, which also leaves open how well UPGMA would handle unequal rates.

## 5 How to run

From the PP6_parsimony_upgma folder, `python3 trees.py --trees 50 --leaves 20 --length 100 --times 50 100 200 --seed 1` reproduces both tables (about 6 seconds; expected output in expected_output.txt, per tree values in results.tsv). `python3 verify.py` repeats the Fitch and UPGMA checks.
