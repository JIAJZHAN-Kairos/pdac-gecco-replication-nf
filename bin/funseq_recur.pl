#!/usr/bin/env perl
# Recompute FunSeq2's Recur.Summary over all donors at once.
# FunSeq2 runs donors in batches here; its own recurrence step (Funseq_SNV::recur, called at the
# end of scripts/funseq2.pl) only reads the concatenated per-donor Output.vcf, so calling it on the
# concatenation of every batch gives the same file as one run over all donors.
# Arguments are those funseq2.pl passes with GECCO's settings (cancer_type all, score_cut 1.5,
# default user annotation dir data_add/user_annotations, recurrence database off).
# Usage: funseq_recur.pl <Funseq2/lib> Output.vcf <data dir> Recur.Summary Candidates.Summary
use strict;
my ($lib, $detail, $data, $recur, $driver) = @ARGV;
unshift @INC, $lib;
require Funseq_SNV;
Funseq_SNV::recur($detail, $recur, $driver, "vcf", "$data/cancer_recurrence", "all", 1.5,
                  "data_add/user_annotations", "$data/weighted.score.txt", 0);
