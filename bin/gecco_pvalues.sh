#!/usr/bin/env bash
# Run GECCO src/calculate_pvalues.sh on one split file.
#   asis : the original script, unchanged
#   fixed: three documented patches, applied with sed to a copy
#     1. remove the `break` inside the "every 100 TFPs" block, which stops each split after
#        its first 100 TFPs (the following `echo` is unreachable in the original)
#     2. remove `| grep -v "E-"`, which drops expression values written in scientific notation
#        (the smallest values) from both groups
#     3. calculate_pvalues.py skips a row whose gene has no expression values in EXP (the gene
#        is in genes_ensembl but not in the expression matrix). The original raises IndexError
#        on such a row and stops: every later row of the split is lost (611-donor run: in
#        split_000, 6 of 1,325 mapped rows were tested). The statistic itself (|Welch-type t|
#        with population variances, permutation P = #(perm > obs) / n_perm) is unchanged.
#   asis keeps the early stop, as in the original, and the log says where it stopped.
# The number of permutations (100000 in the original) is changed only when n_perm differs.
# Usage: gecco_pvalues.sh <GECCO src dir> <split file> <mode> <n_perm> [strict]
#   strict (given for fixed): a failure of calculate_pvalues.py fails the task
set -euo pipefail
G=$(readlink -f "$1"); split=$2; mode=$3; nperm=$4; strict=${5:-}
mkdir -p gsrc && cp ${G}/calculate_pvalues.sh ${G}/calculate_pvalues.py gsrc/
cp ${G}/genes_ensembl ${G}/gene_converter gsrc/
if [ "$mode" = "fixed" ]; then
  sed -i '/^    break$/d' gsrc/calculate_pvalues.sh
  sed -i 's/ | grep -v "E-"//g' gsrc/calculate_pvalues.sh
  grep -q 'break' gsrc/calculate_pvalues.sh && { echo "patch 1 failed"; exit 1; }
  grep -q 'E-' gsrc/calculate_pvalues.sh && { echo "patch 2 failed"; exit 1; }
  awk '{print} /fields = row.strip\(\).split/ {print "  if len(fields) < 10 or not fields[9].strip(): continue  # patch 3"}' \
    gsrc/calculate_pvalues.py > gsrc/p3.py && mv gsrc/p3.py gsrc/calculate_pvalues.py
  [ "$(grep -c '# patch 3' gsrc/calculate_pvalues.py)" = 1 ] || { echo "patch 3 failed"; exit 1; }
fi
if [ "$nperm" != "100000" ]; then
  sed -i "s/_done 100000\$/_done ${nperm}/" gsrc/calculate_pvalues.sh
  grep -q "_done ${nperm}" gsrc/calculate_pvalues.sh || { echo "n_perm patch failed"; exit 1; }
fi
export GECCO_PATH=$PWD/gsrc ICGC_PATH=$PWD IN=$split
# The original crashes in python when no TFP of the split maps to a gene (no _mapped file);
# that case is written as an empty result. Any other failure of calculate_pvalues.py fails the
# task in strict mode; in asis it is the original early stop and is logged.
if bash gsrc/calculate_pvalues.sh; then
  :
elif [ ! -s ${split}_mapped ]; then
  : > ${split}_done
elif [ "$strict" = strict ]; then
  echo "calculate_pvalues failed on ${split} with mapped rows" >&2; exit 1
else
  echo "asis: calculate_pvalues.py stopped early, as the original does" >&2
fi
test -f ${split}_done
# A split with no mapped TFP has no _mapped file (pipefail would turn the missing file into a failure)
mapped=0; noexp=0
if [ -f ${split}_mapped ]; then
  mapped=$(wc -l < ${split}_mapped)
  noexp=$(awk -F '\t' 'NF < 10 || $10 == ""' ${split}_mapped | wc -l)
fi
echo "PVSTATS mapped=${mapped} done=$(wc -l < ${split}_done) mapped_without_expression=${noexp}"
