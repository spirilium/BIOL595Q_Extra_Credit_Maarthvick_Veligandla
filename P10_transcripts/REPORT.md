# P10: Generate Potential Transcripts

Maarthvick Veligandla, BIOL 595Q

## 1 Question

*Given a DNA sequence identify ORFs on the forward strand. Assuming that introns can be removed at sequences beginning AG and ending GT (inclusive), identify the spliced sequence with the longest open reading frame. Note that the splicing may change the reading frame when you cross the splice junction; make sure the ORF contains no stop codons. Generate the final amino acid sequence of the longest ORF. Testing: choose real DNA sequences containing introns and generate the longest ORFs. Match the ORF sequence to the gene sequence (Blast or MSA). What fraction of predicted ORF is correct? What are the number and length of extra regions at the end (UTRs) and internally (retained introns)? Test on at least 10 real genes.*

## 2 Introduction

An intron can interrupt a codon. If an exon ends in TG and the next one starts with A, joining them gives TGA, a stop codon. To catch cases like this, longest_spliced_orf.py keeps track of the current position and up to two bases of an unfinished codon. The program can read the next base or skip a possible intron of 40 to 1,000 bp. Either way, it keeps the partial codon until it has all three bases. When several paths reach the same position with the same partial codon, I keep the longest coding sequence and use fewer introns to break ties. Tracing that path back gives the predicted exons.

I ran both the AG...GT rule in the question and the usual GT...AG splice sites. To check the code, I added an intron with stop codons to each of 50 synthetic genes. The program recovered 49 coding sequences exactly. For the remaining gene, the program chose a nearby splice site that gave an ORF of the same length, so its protein differed from the true one at the two residues next to the junction.

## 3 Test genes

I tested 12 multiexon genes from the BP4 fungal assembly, chosen at random from complete Augustus models with a gene score of at least 0.9 and at least two introns. Each was cut out with 300 bp of flank and placed on the forward strand. These models are predictions rather than experimentally confirmed genes, so they serve as a reasonable reference but not a perfect one. I compared predictions with the annotation base by base, and also aligned each predicted protein to the annotated protein with my PP2 local alignment code.

## 4 Results

Means over the 12 genes (per gene values in test_results.tsv):

| Rule | Fraction of ORF correct | Annotation recovered | 5' extra (bp) | 3' extra (bp) | Retained intron regions (total) | Protein identity |
|---|---|---|---|---|---|---|
| GT...AG | 78.6% | 95.4% | 111 | 194 | 22 | 91.9% |
| AG...GT (question) | 77.3% | 92.8% | 104 | 191 | 35 | 90.9% |
| No splicing | 92.6% | 51.9% | 0 | 8 | 12 | 51.1% |

With GT...AG splicing, the predicted ORFs had 4 to 10 exons, compared with 3 to 7 in the gene models.

## 5 Discussion and answers

Averaged across the 12 genes, the usual GT...AG rule recovered 95.4% of the annotated coding bases, compared with 51.9% without splicing. It also included more sequence outside the annotation. Only 78.6% of the predicted bases overlapped the annotated coding region, and none of the 12 predictions matched the full model.

In g8375, the program skipped a 40 bp segment containing the annotated stop codon. This was the shortest intron allowed, and removing it extended the ORF into the downstream flank. Across the 12 genes, the predictions extended an average of 111 bp upstream and 194 bp downstream. They also retained 22 stretches of annotated introns, about 86 bp per gene.

The result that surprised me was how close AG...GT came to GT...AG. Both rules gave the program plenty of ways to skip a stop codon. I would next check the bases around each splice site, the intron length and the codon usage in the proposed exons. Gene prediction programs such as AUGUSTUS use these signals to evaluate a gene model.

## 6 How to run

From the P10_transcripts folder, `python3 run_tests.py` reproduces the results table (about 7 seconds; expected output in expected_test_output.txt, per gene values in test_results.tsv), and `python3 synthetic_test.py` repeats the synthetic check. A single run is `python3 longest_spliced_orf.py -i test_genes.fa -o orfs.fa`. All options are in README.md.
