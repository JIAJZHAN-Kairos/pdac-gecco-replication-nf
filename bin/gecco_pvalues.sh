#!/usr/bin/env bash
# Run GECCO src/calculate_pvalues.sh on one split file.
#   asis : the original script, unchanged
#   fixed: three documented patches, applied with sed to a copy
#     1. remove the `break` inside the "every 100 TFPs" block, which stops each split after
#        its first 100 TFPs (the following `echo` is unreachable in the original)
#     2. remove `| grep -v "E-"`, which drops expression values written in scientific notation
#        (the smallest values) from both groups
#     3. none to the statistic itself (|Welch-type t| with population variances, permutation
#        P = #(perm > obs) / n_perm), so that the two modes differ only by 1 and 2
# The number of permutations (100000 in the original) is changed only when n_perm differs.
# Usage: gecco_pvalues.sh <GECCO src dir> <split file> <mode> <n_perm>
set -euo pipefail
G=$(readlink -f "$1"); split=$2; mode=$3; nperm=$4
mkdir -p gsrc && cp ${G}/calculate_pvalues.sh ${G}/calculate_pvalues.py gsrc/
cp ${G}/genes_ensembl ${G}/gene_converter gsrc/
if [ "$mode" = "fixed" ]; then
  sed -i '/^    break$/d' gsrc/calculate_pvalues.sh
  sed -i 's/ | grep -v "E-"//g' gsrc/calculate_pvalues.sh
  grep -q 'break' gsrc/calculate_pvalues.sh && { echo "patch 1 failed"; exit 1; }
  grep -q 'E-' gsrc/calculate_pvalues.sh && { echo "patch 2 failed"; exit 1; }
fi
if [ "$nperm" != "100000" ]; then
  sed -i "s/_done 100000\$/_done ${nperm}/" gsrc/calculate_pvalues.sh
  grep -q "_done ${nperm}" gsrc/calculate_pvalues.sh || { echo "n_perm patch failed"; exit 1; }
fi
export GECCO_PATH=$PWD/gsrc ICGC_PATH=$PWD IN=$split
# the original crashes in python when no TFP of the split maps to a gene (no _mapped file);
# that case is written as an empty result
bash gsrc/calculate_pvalues.sh || { [ ! -s ${split}_mapped ] && : > ${split}_done; }
test -f ${split}_done
wc -l ${split}_mapped ${split}_done || true
