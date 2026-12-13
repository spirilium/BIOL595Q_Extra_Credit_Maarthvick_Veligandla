# BIOL 595Q Extra Credit

**Maarthvick Veligandla**

This repository holds my eight extra credit programming projects. Each project has its own folder with the report, the code, the test data and the expected output.

## Start here

* **All eight reports in one file:** [Extra_Credit_Reports_FINAL.pdf](Extra_Credit_Reports_FINAL.pdf) (a Word copy is in [Extra_Credit_Reports_FINAL.docx](Extra_Credit_Reports_FINAL.docx))
* **One project at a time:** click a report or folder in the table below. Each report opens right here on GitHub with its tables and figures.

| Project | Report | Code and data | Points listed | Bonus parts done |
|:--|:--|:--|:--|:--|
| PP2 Suboptimal alignment | [Report](PP2_suboptimal/REPORT.md) | [PP2_suboptimal](PP2_suboptimal) | 30 | |
| PP3 Sequence randomization | [Report](PP3_randomization/REPORT.md) | [PP3_randomization](PP3_randomization) | 20 to 40, +20 bonus | sampling and exact Euler methods |
| PP4 Markov models, DNA and protein | [Report](PP4_markov/REPORT.md) | [PP4_markov](PP4_markov) | 40 each | |
| PP5 Evolution/Trees | [Report](PP5_evolution/REPORT.md) | [PP5_evolution](PP5_evolution) | 40 to 55 | gamma distributed waiting times |
| PP6 Parsimony (6.1) and UPGMA (6.2) | [Report](PP6_parsimony_upgma/REPORT.md) | [PP6_parsimony_upgma](PP6_parsimony_upgma) | 40 + 30 | |
| P7 Tree arrangement | [Report](P7_tree_arrangement/REPORT.md) | [P7_tree_arrangement](P7_tree_arrangement) | 50 to 75 | greedy vs GA comparison |
| P8 De Bruijn graph | [Report](P8_debruijn/REPORT.md) | [P8_debruijn](P8_debruijn) | 100 to 130 | repeats, graph plotting |
| P10 Generate potential transcripts | [Report](P10_transcripts/REPORT.md) | [P10_transcripts](P10_transcripts) | 75 | |

Inside every project folder you will find:

* `REPORT.md`: the question, introduction, results, discussion and answers
* `README.md`: what each script does, its options, and how to run it
* the Python scripts, the test data, and the saved expected output

Shared files sit at the top level: `common/` (FASTA reading and writing, scoring matrix files, translation), `matrices/` (BLOSUM62 and the DNA scoring table) and `data/` (test sequences from the BP4 fungal assembly).

## Running the code

**1. Download it.** Click the green **Code** button near the top of this page and choose **Download ZIP**, then unzip it. If you use git, you can clone the repository instead.

**2. Install the two packages it needs.** Python 3.8 or newer on Linux or macOS:

```
pip install numpy scipy
```

No plotting library is needed. The P7 tree drawings and the P8 coverage plot are written as SVG files, which open in any web browser. Graphviz is optional and only turns the P8 contig graphs into PNG pictures; without it the program writes the graph as a `.dot` file and everything else runs normally.

**3. Check everything at once.** From the top folder, run

```
bash run_all.sh
```

This runs the main test for every project in a temporary copy and compares the output with the expected results saved in each folder. It prints PASS or FAIL for each of the ten checks and takes about 3 minutes. Nothing in the folder is changed.

## Running a single project

Each project runs from inside its own folder. Every command below sets a fixed random seed (the test scripts set their own), so the output should match the saved expected results exactly, and each folder also has a verification script that checks the program against an independent method.

| Project | Command to run inside the folder | Time |
|:--|:--|:--|
| PP2 | `python3 run_tests.py` | about 6 seconds |
| PP3 | `python3 run_tests.py` | a few seconds |
| PP4 | the two commands in [PP4_markov/README.md](PP4_markov/README.md) | about 1 minute |
| PP5 | `python3 evolve_tree.py --length 100 --time 100 --leaves 10 --seed 1 --out demo` | a few seconds |
| PP6 | `python3 trees.py --trees 50 --leaves 20 --length 100 --times 50 100 200 --seed 1` | about 6 seconds |
| P7 | `python3 tree_arrange.py --taxa 50 --reps 20 --seed 1 --draw` | about 20 seconds |
| P8 | `python3 run_tests.py` | about 1.5 minutes |
| P10 | `python3 run_tests.py` | about 7 seconds |
