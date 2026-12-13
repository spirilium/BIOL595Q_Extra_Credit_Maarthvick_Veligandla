# P8 De Bruijn Graph

Simulates a genome and reads, builds a De Bruijn graph from the read kmers, and reports contigs, their connections and a drawing of the condensed graph.

## Requirements

* Python 3.8 or newer (standard library only for the assembler)
* Optional: Graphviz `dot` on the PATH, so `--plot` can turn the graph into a PNG (Ubuntu: `sudo apt install graphviz`, Mac: `brew install graphviz`). Without it, `--plot` still writes `PREFIX_graph.dot` and the run finishes normally.
* No plotting library is needed for `run_tests.py`; its figure is written as an SVG file that opens in any web browser.

## Run one assembly

```
python3 dbg_assembler.py --length 5000 --read-length 100 --coverage 5 --error-rate 0.0 -k 21 --seed 3 --out-prefix demo_clean --plot
```

| Option | Meaning |
|---|---|
| `--length` | genome length |
| `--freqs` | A,C,G,T frequencies, default 0.25,0.25,0.25,0.25 |
| `--repeat-length`, `--repeat-copies` | insert copies of one random repeat (bonus) |
| `--read-length`, `--coverage`, `--error-rate` | sequencing simulation |
| `-k` | kmer length |
| `--min-count` | discard kmers seen fewer times (error filter) |
| `--seed` | random seed |
| `--out-prefix` | prefix for output files |
| `--plot` | draw the condensed graph |

Outputs: `PREFIX_genome.fa`, `PREFIX_contigs.fa`, `PREFIX_connections.tsv` (each contig and the contigs its end connects to), `PREFIX_graph.dot` and, if Graphviz is installed, `PREFIX_graph.png`. The run summary (contig count, N50, Lander-Waterman expectation) prints to the screen.

## Test data and expected results

`demo_output.txt` holds the printed output of the three example runs (`demo_clean`, `demo_errors`, `demo_repeats`), whose files are included. `python3 run_tests.py` (about 1.5 minutes) reproduces `lw_test_results.tsv`, `error_test_results.tsv`, `lw_comparison.svg` and `test_log.txt`.

## Verification

`python3 verify_islands.py` checks in 60 error free runs that the contig count equals the island count computed directly from read positions (output in `verify_islands_output.txt`).
