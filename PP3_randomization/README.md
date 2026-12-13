# PP3 Sequence Randomization

Shuffles FASTA sequences while preserving kmer content, by Markov sampling (approximate) or a random Eulerian path (exact).

## Requirements

Python 3.8 or newer. No extra packages. The shared FASTA reader is in `../common/seqio.py`, so keep the folder layout as it is.

## Run

```
python3 shuffle_kmer.py -i INPUT.fa -k 3 -m euler -n 5 -s 1 -o shuffled.fa --report
```

| Option | Meaning |
|---|---|
| `-i` | input FASTA (any alphanumeric alphabet) |
| `-o` | output FASTA (stdout if omitted) |
| `-k` | word length to preserve, 1 or more |
| `-m` | `euler` (exact) or `sample` (Markov chain, approximate) |
| `-n` | shuffled copies per sequence |
| `-s` | random seed for reproducible output |
| `--report` | print original vs shuffled word counts to stderr |

## Test data and expected results

* `../data/fungal_dna_3kb.fa`: first 3000 bp of contig NODE_1 from the BP4 fungal assembly
* `../data/fungal_proteins.fa`: three proteins translated from Augustus genes g8, g9, g10

`python3 run_tests.py` reproduces `expected_test_output.txt` (seeded). `example_out.fa` and `example_report.txt` are the output of the example command in REPORT.md.

## Verification

`python3 verify_uniform.py` (needs scipy) enumerates every valid shuffle of three short sequences and tests that the Euler method samples them uniformly (output in `verify_uniform_output.txt`).
