#!/usr/bin/env Rscript
# Mutations for the GECCO replication (Feigin et al. 2017, schatzlab/GECCO e2730d1).
# Mirrors src/process_SSMs.sh on our GRCh38 MAF:
#   1. one record per unique (chr, start, end, ref, alt) per donor        ("sort | uniq")
#   2. drop donors with < 100 records                                     ("low")
#   3. drop donors with > 3 * SD records (population SD over all donors;  ("high")
#      GECCO compares the count with 3*SD, not mean + 3*SD)
# Then keeps single-base substitutions only (FunSeq2 sends everything else to its indel
# branch, which GECCO's Recur.Summary does not use) and lifts them to hg19
# (one chain hit, width 1, same chromosome class).
# Args: mutations.maf hg38ToHg19.over.chain.gz
# Out:  snv_hg19.tsv (donor chrom pos1 ref alt), donor_filter.tsv, prep_summary.tsv
suppressPackageStartupMessages({ library(data.table); library(rtracklayer); library(GenomicRanges) })
a <- commandArgs(TRUE)
m <- fread(a[1], select = c("DONOR", "Chromosome", "Start_Position", "End_Position",
                             "Reference_Allele", "Tumor_Seq_Allele2", "SOURCE"),
           colClasses = list(character = c("Chromosome", "Reference_Allele", "Tumor_Seq_Allele2")))
setnames(m, c("donor", "chrom", "start", "end", "ref", "alt", "source"))
m[, chrom := sub("^chr", "", chrom)]
summ <- list(maf_rows = nrow(m), maf_donors = uniqueN(m$donor))
m <- unique(m, by = c("donor", "chrom", "start", "end", "ref", "alt"))
summ$unique_rows <- nrow(m)

cnt <- m[, .(n = .N, source = source[1]), by = donor]
sd_pop <- sqrt(mean(cnt$n^2) - mean(cnt$n)^2)
cnt[, `:=`(low = n < 100, high = n > 3 * sd_pop)]
cnt[, keep := !low & !high]
cnt[, gecco_id := paste0("DO", donor)]
fwrite(cnt[order(-n)], "donor_filter.tsv", sep = "\t")
summ$sd_pop <- round(sd_pop, 1); summ$high_cut <- round(3 * sd_pop, 1)
summ$donors_low <- sum(cnt$low); summ$donors_high <- sum(cnt$high); summ$donors_kept <- sum(cnt$keep)

s <- m[donor %in% cnt[keep == TRUE, donor] & nchar(ref) == 1 & nchar(alt) == 1 &
       ref %in% c("A", "C", "G", "T") & alt %in% c("A", "C", "G", "T") & start == end]
summ$snv_kept_donors <- nrow(s)
gr <- GRanges(paste0("chr", s$chrom), IRanges(s$start, width = 1))
chain_txt <- file.path(tempdir(), "hg38ToHg19.over.chain")
system(paste("gzip -dc", shQuote(a[2]), ">", shQuote(chain_txt)))
lo <- liftOver(gr, import.chain(chain_txt))
ok <- lengths(lo) == 1
u <- unlist(lo[ok])
ok_idx <- which(ok)
same <- width(u) == 1 & sub("_.*", "", as.character(seqnames(u))) == as.character(seqnames(gr))[ok_idx] &
        !grepl("_", as.character(seqnames(u)))
out <- s[ok_idx[same], .(donor = paste0("DO", donor), chrom = sub("^chr", "", as.character(seqnames(u))[same]),
                         pos1 = start(u)[same], ref, alt)]
# segments that are inverted in hg19: report alleles on the hg19 + strand
flip <- as.character(strand(u))[same] == "-"
cmp <- c(A = "T", C = "G", G = "C", T = "A")
out[flip, `:=`(ref = cmp[ref], alt = cmp[alt])]
summ$snv_strand_flipped <- sum(flip)
summ$snv_lifted <- nrow(out); summ$snv_not_lifted <- nrow(s) - nrow(out)
fwrite(out, "snv_hg19.tsv", sep = "\t")
fwrite(data.table(item = names(summ), value = unlist(summ)), "prep_summary.tsv", sep = "\t")
print(unlist(summ))
