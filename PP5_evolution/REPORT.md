# PP5: Evolution/Trees

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*Generate a series of sequences related by a simulated evolutionary process. Starting with a protein sequence (at least 100 residues), apply a random mutation process based on the PAM1 model. At random times, duplicate the sequence creating speciation events. At random times, remove some species (extinctions). This is your known tree. Input parameters should include total evolution time (% true mutations), and number of leaf sequences to be generated. Speciation and extinction events can follow a simple probability (bonus: 15 pts, a distribution such as normal or gamma). Report the final set of sequences as a multiple alignment, the tree in Newick format, and the true number of mutations between each pair of sequences and the observed number of differences (n x n table).*

## 2 Introduction and the mutation matrix

The assignment specifies PAM1. My simulation approximates its average rate using BLOSUM62. I divided aligned pair frequencies by background frequencies to estimate the probability of each replacement given the starting residue. I then raised the matrix to a fractional power that gives 1% expected change per step. Individual replacement probabilities can differ from Dayhoff's PAM1 matrix. Throughout PP5 and PP6, PAM labels refer to these simulated steps. In verify_output.txt, the simulated change rate was 1.002% per step. Expected identity was 48.3% at 80 steps and 16.3% at 250 steps.

## 3 Methods

Time runs in PAM steps. At every step, every residue of every living lineage is mutated according to the matrix, and each lineage splits with probability p_s or dies with probability p_e. By default, p_s is set so the expected number of survivors equals the requested number of leaves, and p_e = 0.3 p_s. The tree is regrown until exactly the requested number of lineages survive to the end. Extinct lineages are pruned, and every branch keeps a count of the mutations that actually happened on it, so the Newick branch lengths are true mutation counts. The true distance between two leaves is the sum of the branch counts on the path between them, and the observed distance is the number of positions where they differ. For the bonus, `--gamma` draws each lineage's waiting time to its next speciation or extinction from a gamma distribution with the same mean (shape 3).

## 4 Results

A 100 residue run with 10 leaves at 100 PAM (demo_*) gave a mean of 43.2 true mutations between leaves but only 32.5 observed differences. That mean is lower than the averages in the table below because most leaves in this particular tree split from each other only recently, so 15 of its 45 pairs differ by fewer than 20 mutations. verify.py confirmed three things. The matrix changes 1.000% per step in theory and 1.002% in a simulated 2,000 residue lineage. The Newick path lengths matched the true distance table for every pair in 10 trees. And, as noted above, identity drops at about the expected rate.

| Event model (50 trees, 10 leaves, 100 PAM) | Mean true distance between leaves | Variation of terminal branches (CV) |
|---|---|---|
| Constant probability | 106.4 (SD 28.4) | 0.97 |
| Gamma waiting times, shape 3 | 115.6 (SD 18.7) | 0.78 |

## 5 Discussion

A change from alanine to valine and back to alanine counts twice in the simulation. Comparing the two endpoints gives zero differences at that site. This helps explain why the distances used in PP6 fall short as the branches get longer. I also compared how often the lineages split. With a fixed probability per step, a lineage can split again almost immediately. The gamma model with shape 3 spaced events more evenly. The coefficient of variation for terminal branch length fell from 0.97 to 0.78. That result describes the simulated trees. To decide which waiting time fits a real group of organisms, I would need data on their branching times. Both versions leave out insertions and deletions, so I could compare residues position by position without estimating an alignment.

## 6 How to run

From the PP5_evolution folder, `python3 evolve_tree.py --length 100 --time 100 --leaves 10 --seed 1 --out demo` writes the alignment, Newick tree and distance table (a few seconds; add `--gamma` for the bonus model). `python3 verify.py` and `python3 compare_gamma.py` reproduce the checks and the table above. All options are in README.md.
