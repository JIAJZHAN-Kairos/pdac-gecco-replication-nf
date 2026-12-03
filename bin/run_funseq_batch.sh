#!/usr/bin/env bash
# Run FunSeq2 2.1.0 (gersteinlab/FunSeq2 dc0c857, funseq2.1.0.tar.gz) on a batch of donor BEDs,
# with the command GECCO used: run.sh -f <comma list> -inf bed -nc  (default -outf vcf).
# Usage: run_funseq_batch.sh funseq2.1.0.tar.gz <FunSeq2.1.0_data dir> <bed dir> <parallel> <out vcf>
#  * intersectBed / fastaFromBed: legacy bedtools names, mapped onto bedtools 2.23.0 subcommands.
#  * TFMpvalue-sc2pv: only called by FunSeq2's indel motif code. Inputs are SNV-only, so it is
#    never reached; the placeholder fails loudly if it is.
set -euo pipefail
code=$(readlink -f "$1"); data=$(readlink -f "$2"); beds=$(readlink -f "$3"); par=$4; out=$5
work=$PWD
# funseq2.1.0.tar.gz in the FunSeq2 repo is gzip-compressed twice
mkdir -p fs && pigz -dc "$code" | pigz -dc | tar xf - -C fs
cd fs/funseq2-1.0
rmdir data   # the code archive ships an empty data/ directory
ln -s "$data" data
test -s data/1kg.phase1.snp.bed.gz
mkdir -p wbin
printf '#!/usr/bin/env bash\nexec bedtools intersect "$@"\n' > wbin/intersectBed
printf '#!/usr/bin/env bash\nexec bedtools getfasta "$@"\n' > wbin/fastaFromBed
printf '#!/usr/bin/env bash\necho "TFMpvalue-sc2pv called: indel motif path is not supported here" >&2\nexit 1\n' > wbin/TFMpvalue-sc2pv
chmod +x wbin/*
export PATH=$PWD/wbin:$PATH PERL5LIB=$PWD/Funseq2/lib
files=$(ls "$beds"/*.bed | paste -sd, -)
bash run.sh -f "$files" -inf bed -nc -o out -p "$par" > "$work/funseq.log" 2>&1 || { tail -50 "$work/funseq.log"; exit 1; }
test -s out/Output.vcf
cp out/Output.vcf "$work/$out"
[ -f out/Error.log ] && cp out/Error.log "$work/${out%.vcf}.error.log" || true
grep -c "SAMPLE=" out/Output.vcf
