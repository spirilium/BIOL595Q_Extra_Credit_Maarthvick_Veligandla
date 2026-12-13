# PP4 Markov Models

Trains order 0 to N Markov models, generates sequences, and compares their kmer frequencies with real held out sequences by chi square.

## Requirements

Python 3.8+, numpy, scipy (`pip install numpy scipy`). Uses `../common`, and `check_similarity.py` and `filter_dna.py` also use `../PP2_suboptimal` and `../PP3_randomization`.

## Run

```
python3 markov.py --alphabet dna --train dna_train.fa --test dna_test.fa --max-order 4 --test-k 1 2 3 4 5 --reps 20 --write-examples generated_dna
python3 markov.py --alphabet protein --train protein_train.fa --test protein_test.fa --max-order 3 --test-k 1 2 3 --reps 20 --write-examples generated_protein
```

| Option | Meaning |
|---|---|
| `--alphabet` | `dna` or `protein` |
| `--train`, `--test` | training FASTA and held out real FASTA |
| `--max-order` | highest model order |
| `--test-k` | word lengths to test |
| `--reps` | generated replicate sets per model |
| `--control-reps` | real vs real comparisons (default 100) |
| `--alpha` | total pseudocount per context |
| `--write-examples` | save one generated set per order |

Output columns: model order, number of free parameters, k, mean chi square, degrees of freedom, median p, fraction of replicates with p < 0.05, and fraction above the 95th percentile of real vs real chi square (the sufficiency criterion). Rows labeled `real` are the real vs real control.

## Data and expected results

Training and test sets were built from the BP4 fungal genome (see REPORT.md). The protein sets were made with

```
python3 make_protein_set.py --gtf augustus.gtf --genome f12spades.gt1000.aug.fa
```

using the two BP4 files from the Extra Credit page on Brightspace (about 1 minute; its screen output is in `make_protein_set_log.txt`). The DNA windows are named by contig and position, for example `NODE_171_11820_13819` is bases 11,820 to 13,819 of NODE_171. `dna_results.tsv` and `protein_results.tsv` are the expected output of the two commands (seed 1). `similarity_check.txt` is the output of `python3 check_similarity.py` (about 1 minute), and `dna_filter_log.txt` records the DNA redundancy filter that was already applied to `dna_train.fa`. `generated_*_order*.fa` are example generated sequences.
