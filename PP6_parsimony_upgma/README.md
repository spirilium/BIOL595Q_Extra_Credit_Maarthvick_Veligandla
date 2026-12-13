# PP6 Parsimony/UPGMA Trees

Runs Fitch parsimony and UPGMA on trees simulated with PP5 and compares them with the true history.

## Requirements

Python 3.8+, numpy, scipy. Imports the simulator from `../PP5_evolution`, so keep the folder layout.

## Run

```
python3 trees.py --trees 50 --leaves 20 --length 100 --times 50 100 200 --seed 1
```

| Option | Meaning |
|---|---|
| `--trees` | random trees per distance |
| `--leaves` | leaves per tree |
| `--length` | protein length |
| `--times` | evolutionary distances in PAM |
| `--seed` | random seed |

## Expected results

`expected_output.txt` is the screen output of the command above (about 5 seconds), and `results.tsv` holds every tree's true length, parsimony length and UPGMA RMS values. `python3 verify.py` checks Fitch against Sankoff and UPGMA on ultrametric data (`verify_output.txt`).
