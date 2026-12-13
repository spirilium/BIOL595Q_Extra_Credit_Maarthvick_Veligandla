# P7 Tree Arrangement

Rotates internal nodes of a 50 taxon tree to minimize the summed BLOSUM62 distance between neighboring leaves, using greedy hill climbing, a genetic algorithm, and an exact dynamic programming optimum for reference.

## Requirements

Python 3.8+, numpy, scipy (`pip install numpy scipy`). No plotting library is needed, since the drawings are written as SVG files that open in any web browser. Uses `../common`, `../matrices/BLOSUM62` and the root protein in `../data/fungal_proteins.fa`.

## Run

```
python3 tree_arrange.py --taxa 50 --reps 20 --seed 1 --draw
```

| Option | Meaning |
|---|---|
| `--taxa` | leaves per tree |
| `--reps` | replicate trees |
| `--mean-branch` | mean mutations per branch |
| `--root-seq`, `--root-id` | FASTA and id of the protein evolved down the tree |
| `--pop`, `--gens` | GA population size and generations |
| `--draw` | draw replicate 1 before and after |
| `--out` | results table |

## Output and expected results

`expected_output.txt` is the screen output of the command above (about 20 seconds). `results.tsv` holds the cost of each replicate under every method, `trees_rep1.nwk` holds replicate 1 in Newick format (original, greedy and GA rotations), `tree_rep1_original.svg` and `tree_rep1_GA.svg` are the drawings, and `ga_history_rep1.tsv` is the GA's best cost per generation. `python3 verify_optimal.py` checks the exact algorithm against brute force (`verify_optimal_output.txt`).
