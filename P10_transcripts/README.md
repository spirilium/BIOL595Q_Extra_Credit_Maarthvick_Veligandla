# P10 Longest Spliced ORF

Finds the spliced transcript with the longest open reading frame on the forward strand.

## Requirements

Python 3.8+, standard library only. Uses `../common`, and `run_tests.py` also uses `../PP2_suboptimal` and `../matrices`.

## Run

```
python3 longest_spliced_orf.py -i test_genes.fa -o orfs.fa                  # GT...AG introns (default)
python3 longest_spliced_orf.py -i test_genes.fa --donor AG --acceptor GT    # rule as written in the question
python3 longest_spliced_orf.py -i test_genes.fa --no-splicing               # plain longest ORF
```

| Option | Meaning |
|---|---|
| `-i` | FASTA, every record is processed |
| `-o` | write the ORF proteins to this FASTA |
| `--donor`, `--acceptor` | intron start and end motifs (included in the intron) |
| `--min-intron`, `--max-intron` | allowed intron lengths (default 40 and 1000) |
| `--no-splicing` | plain longest ORF, for comparison |

The screen output lists the ORF length and exon coordinates (1 based) for each sequence.

## Test data and expected results

`make_test_genes.py` picks the 12 genes from the BP4 fungal assembly and writes `test_genes.fa` (gene plus 300 bp flanks, forward strand) and `test_genes_annotation.tsv` (annotated exons). Both outputs are included, so the original genome files are not needed. To remake them, run `python3 make_test_genes.py --gtf augustus.gtf --genome f12spades.gt1000.aug.fa` with the two BP4 files from Brightspace. `python3 run_tests.py` reproduces `expected_test_output.txt` and `test_results.tsv`.

## Synthetic check

`python3 synthetic_test.py` runs 50 synthetic two exon genes (output in `synthetic_test_output.txt`).
