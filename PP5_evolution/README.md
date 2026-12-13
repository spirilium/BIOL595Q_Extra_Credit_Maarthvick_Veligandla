# PP5 Evolution/Trees

Simulates protein evolution with an approximation derived from BLOSUM62 and scaled to 1% expected change per step, random speciation and extinction, and writes the leaf alignment, the true Newick tree, and true vs observed distances.

## Requirements

Python 3.8+, numpy, scipy. Uses `../common` and `../matrices/BLOSUM62`.

## Run

```
python3 evolve_tree.py --length 100 --time 100 --leaves 10 --seed 1 --out demo
python3 evolve_tree.py --length 100 --time 100 --leaves 10 --seed 1 --gamma --out demo_gamma
```

| Option | Meaning |
|---|---|
| `--length` or `--root-fasta` | random root of this length, or a real protein as the root |
| `--time` | total evolution time in PAM steps (% true mutations) |
| `--leaves` | number of leaf sequences |
| `--p-speciation`, `--p-extinction` | per step event probabilities (defaults chosen from time and leaves) |
| `--gamma`, `--gamma-shape` | bonus: gamma distributed waiting times |
| `--seed`, `--out` | random seed and output prefix |

Outputs: `PREFIX_alignment.fa`, `PREFIX_tree.nwk` (branch lengths are true mutation counts), `PREFIX_distances.tsv` (true mutations above the diagonal, observed differences below).

## Test data and expected results

`demo_*` and `demo_gamma_*` are the outputs of the two commands, with screen output in `demo_output.txt` and `demo_gamma_output.txt`. `python3 verify.py` reproduces `verify_output.txt`, and `python3 compare_gamma.py` reproduces `compare_gamma_output.txt`.
