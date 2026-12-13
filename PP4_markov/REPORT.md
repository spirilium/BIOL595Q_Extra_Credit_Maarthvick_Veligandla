# PP4: Sequence Evolution (Markov models, DNA and protein)

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*A zero order Markov model can be generated from the frequencies of the letters in DNA or protein sequences. It is widely believed that a simple i.i.d. model is adequate for proteins, but DNA requires a much higher order model. Using real sequences, calculate order 0 to 3 models for proteins or 0 to 4 for DNA. Make sure that the sequences you use to tabulate frequencies are not highly similar (< 50% for DNA, < 30% for protein). Use these models to generate sequences. Good models should generate kmer word frequencies similar to real sequence; this can be tested using a chi2 test. If the chi2 does not allow us to reject the hypothesis that the observed and generated come from the same distribution, we will say that the model is sufficient. Scoring: selection of training sequences (justify number and independence), generation of models, statistical tests (consider how many replicates you need).*

## 2 Training sequences

All sequences came from the BP4 fungal genome. For the protein models, I translated the first transcript of each Augustus gene, kept complete proteins of 200 to 700 residues, and removed any protein sharing three or more 5 letter words with one already kept. That left 1,700 nonredundant proteins. After shuffling them, I used 1,200 for training (413,358 residues) and held out 200 for testing (67,027). As a last step, make_protein_set.py aligned the 300 pairs among these 1,400 proteins that share the most 4 letter words and replaced one member of any pair above 30% identity, which removed 2 proteins. For DNA, I took one 2 kb window from each contig longer than 4 kb, dropped windows sharing long words, and kept 109 for training (218 kb) and 31 for testing (62 kb).

I checked for similar sequences by aligning 400 protein pairs from the training set. I picked the 100 pairs with the most shared 4 letter words and another 300 at random. Mean identity was 3.7%, with a maximum of 29.2%. The highest identity among the 20 DNA pairs I checked was 49.9%. Shuffling these AT rich windows already gave about 44% identity. This screen could still miss related pairs. The order 3 protein model alone has 152,000 parameters, so even with about 400,000 residues some contexts may have very few observations.

## 3 Methods

markov.py counts each letter after every context of length N. To avoid zero probabilities, each context also gets one pseudocount spread according to the overall letter frequencies. Sequences are generated with the same lengths as the test set. For each order, I generated 20 replicate sets and compared their kmer counts with the real test set using a 2 × K chi square test of homogeneity. Words seen fewer than 10 times were pooled into one category.

I first checked how often two samples of real BP4 sequences would pass the same test. In 100 comparisons per condition, the chi square test gave p < 0.05 in 91% to 100% of trials. Even real samples differed enough to fail routinely. I used the 95th percentile of those chi square values as the cutoff for the generated sequences.

## 4 Results

Fraction of the 20 replicates worse than the real vs real 95th percentile:

| Model | k = 1 | k = 2 | k = 3 | k = 4 | k = 5 |
|---|---|---|---|---|---|
| DNA order 0 | 0.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| DNA order 1 | 0.00 | 0.00 | 0.00 | 0.90 | 1.00 |
| DNA order 2 | 0.00 | 0.00 | 0.00 | 0.15 | 0.85 |
| DNA order 3 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| DNA order 4 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| Protein order 0 | 0.00 | 1.00 | 1.00 | | |
| Protein order 1 | 0.15 | 0.25 | 0.70 | | |
| Protein order 2 | 0.00 | 0.15 | 0.75 | | |
| Protein order 3 | 0.05 | 0.10 | 0.90 | | |

## 5 Discussion and answers

In the DNA runs, order 0 matched base composition but failed every test for longer words. The largest change for 5 letter words came between orders 2 and 3. The failure rate fell from 85% to zero when I included one more base of context.

In 20 replicates, the order 0 protein model exceeded the real versus real cutoff for dipeptide counts every time, so the i.i.d. model was not sufficient for these proteins. Orders 1 to 3 exceeded it in 10 to 25% of runs, but tripeptides still failed in 70 to 90%. Going from order 1 to 3 lowered the dipeptide failure rate from 25% to 10% while raising the tripeptide rate from 70% to 90%. I think this is overfitting, since the order 3 model has 152,000 parameters and the training set has only about 413,000 residues.

## 6 How to run

From the PP4_markov folder, `python3 markov.py --alphabet dna --train dna_train.fa --test dna_test.fa --max-order 4 --test-k 1 2 3 4 5 --reps 20` and `python3 markov.py --alphabet protein --train protein_train.fa --test protein_test.fa --max-order 3 --test-k 1 2 3 --reps 20` reproduce dna_results.tsv and protein_results.tsv (about 1 minute together). `python3 check_similarity.py` repeats the independence check. All options are in README.md.
