# PP2 Suboptimal Alignment

Reports n nonintersecting local alignments (Waterman and Eggert) with affine gaps and a scoring matrix read from a file.

## Requirements

Python 3.8 or newer, standard library only. Keep the folder layout: the program uses `../common/seqio.py`, the matrices in `../matrices`, and `run_tests.py` also imports the PP3 shuffler from `../PP3_randomization`.

## Run

```
python3 suboptimal.py -a A.fa -b B.fa -m ../matrices/BLOSUM62 -n 5 --open 11 --extend 1
python3 suboptimal.py -a ../data/g7459_cds.fa -b ../data/g9831_cds.fa -m ../matrices/DNA_5_4 --open 10 --extend 2
```

| Option | Meaning |
|---|---|
| `-a`, `-b` | FASTA files (first record of each is used) |
| `-m` | scoring matrix in NCBI format |
| `-n` | number of alignments |
| `--open`, `--extend` | gap of length g costs open + extend × g |
| `--min-score` | stop early when the best remaining score is below this |
| `--width` | residues per output line |

In the output, `|` marks identical letters and `:` marks pairs with a positive score.

## Matrices

* `../matrices/BLOSUM62`: standard BLOSUM62 values for the 20 amino acids (Henikoff and Henikoff 1992), the same as in NCBI's BLOSUM62 file. Letters not in the file score -1.
* `../matrices/DNA_5_4`: +5 match, -4 mismatch, -2 for N.

## Test data and expected results

Proteins and CDS from the BP4 fungal assembly in `../data` (g7459, g9831, g9170). `example_protein_output.txt` and `example_self_repeats_output.txt` are the saved screen output of these two commands:

```
python3 suboptimal.py -a ../data/g7459_protein.fa -b ../data/g9831_protein.fa -m ../matrices/BLOSUM62 -n 5 > example_protein_output.txt
python3 suboptimal.py -a ../data/g9170_protein.fa -b ../data/g9170_protein.fa -m ../matrices/BLOSUM62 -n 6 > example_self_repeats_output.txt
```

`python3 run_tests.py` reproduces `expected_test_output.txt`.

## Verification

`python3 verify_independent.py` compares the scores with a separately written O(n³) recursion on 300 random pairs (output in `verify_independent_output.txt`).
