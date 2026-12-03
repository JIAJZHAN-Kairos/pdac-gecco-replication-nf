#!/usr/bin/env bash
# GECCO src/gecco.sh (schatzlab/GECCO e2730d1), up to the qsub fan-out, plus the TFP_stats
# step of src/install_funseq2.sh. Commands are copied verbatim; only paths are parameters.
# Usage: gecco_tfp.sh <GECCO src dir> Recur.Summary ENCODE.annotation.gz <n_splits>
set -euo pipefail
G=$(readlink -f "$1"); recur=$2; enc=$3; nsplit=$4

# install_funseq2.sh
zcat "$enc" | grep TFP | sed 's/TFP.//g' > ENCODE.annotation.TFP
python ${G}/calculate_tfp_stats.py ENCODE.annotation.TFP TFP_stats

# gecco.sh
grep TFP "$recur" | awk -F "\t" '{print $1}' | tr '()|:-' '\t' | awk '{print $3"\t"$4"\t"$5"\t"$2}' > temp1
grep TFP "$recur" | awk -F "\t" '{print $2}' | tr '()' '\t' | awk -F "\t" '{print $2}' > temp2
grep TFP "$recur" | awk -F "\t" '{print $3}' > temp3
paste temp1 temp2 temp3 > Recur.Summary.TFP.bed
rm temp1 temp2 temp3

awk '{print $4}' Recur.Summary.TFP.bed | sort | uniq -c | awk '{print $2"\t"$1}' > temp
while read line; do
  grep -w `echo $line | awk '{print $1}'` TFP_stats
done < temp | awk '{print $2}' > temp2
paste temp temp2 | awk '{print $1"\t"$2"\t"$3"\t"100*$2/$3}' | sort -k4,4rg > TFP_mutation_rates
rm temp temp2

mkdir split_files
cnt=$((1+`wc -l < Recur.Summary.TFP.bed`/${nsplit}))
split -d -a 3 -l $cnt Recur.Summary.TFP.bed split_
mv split_[0-9]* split_files
wc -l Recur.Summary.TFP.bed TFP_mutation_rates
ls split_files | wc -l
