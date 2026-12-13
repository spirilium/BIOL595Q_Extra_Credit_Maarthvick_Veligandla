# PP2: Suboptimal Alignment

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*For DNA or protein sequences, report n nonintersecting suboptimal alignments. As discussed in class, suboptimal alignments use no pair of letters used in earlier alignments. This can be achieved by recalculating the score matrix, setting the score for all letter pairs in previous alignments to be zero. Allow selection of an appropriate scoring table for DNA or protein read from a file. Use a local algorithm with affine gap penalties. Display aligned sequences in conventional pairs of lines format, i.e. in blocks with the aligned sequences above each other.*

## 2 Introduction

The best local alignment can miss a second region of similarity, such as a repeated domain. Following Waterman and Eggert, suboptimal.py runs a Smith-Waterman local alignment with affine gaps (Gotoh's three matrices). After each alignment it records the aligned pairs and recalculates the matrix with those cells forced to zero, so no later alignment can reuse them. A gap of length g costs open + extend × g. The scoring matrix is read from a file in NCBI format: BLOSUM62 for proteins (gaps 11 and 1, as in BLASTP), and +5 for a match and -4 for a mismatch for DNA (gaps 10 and 2).

I chose g7459 and g9831 (261 and 265 residues) because they shared many stretches of five amino acids. For the self alignment, I looked for a different pattern. In g9170, a 352 residue protein, the same four residue stretches kept appearing at regular intervals.

## 3 Results

| Comparison | Aln 1 | Aln 2 | Aln 3 | Aln 4 | Aln 5 |
|---|---|---|---|---|---|
| g7459 vs g9831 (protein) | 940, 72.1% id | 32 | 25 | 22 | 21 |
| g9170 vs itself | 1763, 100% | 1248, 84.6% | 1248 | 1077, 84.7% | 1077 |
| g7459 vs g9831 (DNA) | 1592, 67.5% | 197 | 168 | 135 | 134 |

As a baseline, aligning g7459 against 100 shuffles of g9831 that keep its dipeptide content (the PP3 Euler shuffle) gave best scores averaging 38.4 (SD 5.8).

For g9170, alignments 2 and 3 paired residues 1 to 305 with 43 to 347, a shift of 42 residues. Alignments 4 and 5 shifted by 84 residues (1 to 261 against 85 to 345). The sixth hit in example_self_repeats_output.txt shifted by 126 residues (score 879, 83.6% identity). The first 336 residues fit eight blocks of 42, followed by a 16 residue tail.

To check correctness, run_tests.py rescores each alignment from its aligned strings and confirms that no letter pair is reused. I also compared the first and second alignment scores against a separately written O(n³) gap length recursion on 300 random sequence pairs. All of them matched.

## 4 Discussion and answers

The two paralogs aligned almost end to end at 72% identity. Every later protein hit scored below the mean best score for the 100 shuffles (38.4). I found little support for a second shared region. I would also be cautious about the later DNA hits since even a long alignment can pick up chance matches with just four bases.

Each later self alignment shifted the sequence by a multiple of 42 residues. Neighboring copies were 76 to 93% identical. That pattern supports a tandem repeat, although the alignment alone cannot rule out an assembly artifact. Alignments 2 and 3 are mirror images, as are 4 and 5, so each pair provides evidence for only one shift.

## 5 How to run

From the PP2_suboptimal folder, `python3 run_tests.py` reproduces the results table, the shuffle baseline and the correctness checks (about 6 seconds; expected output in expected_test_output.txt). The sixth self alignment comes from `python3 suboptimal.py -a ../data/g9170_protein.fa -b ../data/g9170_protein.fa -m ../matrices/BLOSUM62 -n 6 > example_self_repeats_output.txt`. A single comparison is run with `python3 suboptimal.py -a ../data/g7459_protein.fa -b ../data/g9831_protein.fa -m ../matrices/BLOSUM62 -n 5`. All options are in README.md.
