#!/usr/bin/env bash
# Runs every project's main test in a temporary copy of this folder and checks
# the output against the expected results saved in each project folder.
# Nothing in this folder is changed. Takes about 3 minutes in total.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="$(mktemp -d)"
cp -r "$HERE"/. "$WORK"/
cd "$WORK"
pass=0; fail=0

result() {
  if [ "$1" -eq 0 ]; then echo "PASS"; pass=$((pass+1)); else echo "FAIL"; fail=$((fail+1)); fi
}

# name, folder, expected file, command...
check() {
  local name="$1" dir="$2" exp="$3"; shift 3
  printf '%-40s' "$name"
  ( cd "$dir" && "$@" > "$WORK/out.txt" 2>&1 ) &&
  diff -q "$WORK/out.txt" "$HERE/$dir/$exp" > /dev/null
  result $?
}

echo "Checking all projects against their expected output (about 3 minutes)"
check "PP2 Suboptimal alignment"          PP2_suboptimal      expected_test_output.txt python3 run_tests.py
check "PP3 Sequence randomization"        PP3_randomization   expected_test_output.txt python3 run_tests.py
check "PP4 Markov models, protein"        PP4_markov          protein_results.tsv python3 markov.py --alphabet protein --train protein_train.fa --test protein_test.fa --max-order 3 --test-k 1 2 3 --reps 20
check "PP4 Markov models, DNA"            PP4_markov          dna_results.tsv python3 markov.py --alphabet dna --train dna_train.fa --test dna_test.fa --max-order 4 --test-k 1 2 3 4 5 --reps 20
check "PP5 Evolution/Trees"               PP5_evolution       demo_output.txt python3 evolve_tree.py --length 100 --time 100 --leaves 10 --seed 1 --out demo
check "PP5 matrix and tree checks"        PP5_evolution       verify_output.txt python3 verify.py
check "PP6 Parsimony and UPGMA"           PP6_parsimony_upgma expected_output.txt python3 trees.py --trees 50 --leaves 20 --length 100 --times 50 100 200 --seed 1
check "P7 Tree arrangement"               P7_tree_arrangement expected_output.txt python3 tree_arrange.py --taxa 50 --reps 20 --seed 1
check "P10 Longest spliced ORF"           P10_transcripts     expected_test_output.txt python3 run_tests.py

printf '%-40s' "P8 De Bruijn graph testing"
( cd P8_debruijn && python3 run_tests.py > /dev/null 2>&1 ) &&
diff -q P8_debruijn/lw_test_results.tsv "$HERE/P8_debruijn/lw_test_results.tsv" > /dev/null && \
diff -q P8_debruijn/error_test_results.tsv "$HERE/P8_debruijn/error_test_results.tsv" > /dev/null
result $?

echo
echo "$pass passed, $fail failed"
rm -rf "$WORK"
exit "$fail"
