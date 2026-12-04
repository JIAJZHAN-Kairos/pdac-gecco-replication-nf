#!/usr/bin/env Rscript
# Expression modulation score (EMS), Feigin et al. 2017 Online Methods section 8. The code is not
# in schatzlab/GECCO, so this follows the text:
#   * genes with 0 expression in >= 90% of donors are ignored;
#   * for each TFP (CRR) class and each donor: log2( mean expression of genes proximal to a TFP of the
#     class / mean expression of all other genes ); EMS = mean over donors;
#   * "proximal" = the GECCO rule: TFP within 2 kb of the gene (genes_ensembl, hg19);
#   * activators / repressors: EMS more than 1 SD above / below the mean EMS; their TFP class
#     mutation rates (TFP_mutation_rates) are compared with the remaining ("balanced") classes.
#     Note: GECCO's TFP_mutation_rates (gecco.sh) divides recurrent TFPs by the number of TFP
#     elements of the class in TFP_stats (column 2), not by their total length.
# Expression is FPKM, as in the paper: raw counts / (GENCODE v41 union exon length in kb) /
# (library size in millions).
# Args: mode EXP/exp_seq.cleaned expr_donors.tsv gencode.gtf.gz ENCODE.annotation.gz genes_ensembl TFP_mutation_rates
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); mode <- a[1]
ex <- fread(a[2], header = FALSE, col.names = c("donor", "raw", "ensg"), select = c(1, 3, 4))
ed <- fread(a[3])
gt <- fread(cmd = paste("gzip -dc", shQuote(a[4]), "| awk -F'\\t' '$3==\"exon\"'"), header = FALSE, sep = "\t",
            select = c(1, 4, 5, 9))
gt[, ensg := sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", V9))]
gt <- gt[!grepl("_PAR_Y", V9), .(chr = V1, s = V4, e = V5, ensg)]
setkey(gt, ensg, chr, s)
gt[, grp := cumsum(c(1, (s[-1] > cummax(e)[-.N] + 1))), by = .(ensg, chr)]
len <- gt[, .(s = min(s), e = max(e)), by = .(ensg, chr, grp)][, .(len = sum(e - s + 1)), by = ensg]
ex <- merge(ex, len, by = "ensg")
ex <- merge(ex, ed[, .(donor = gecco_id, libsize)], by = "donor")
ex[, fpkm := raw / (len / 1e3) / (libsize / 1e6)]
nd <- uniqueN(ex$donor)
z <- ex[, .(zero = mean(fpkm == 0)), by = ensg]
act <- z[zero < 0.9, ensg]
ex <- ex[ensg %in% act]

ge <- fread(a[6], header = FALSE, col.names = c("chr", "s", "e", "ensg"))
ge <- ge[ensg %in% act]
ge[, `:=`(s2 = s - 2000, e2 = e + 2000)]
tf <- fread(cmd = paste("gzip -dc", shQuote(a[5]), "| grep -E '[[:space:]]TFP[.]' | sed 's/TFP.//g'"), header = FALSE, select = 1:4,
            col.names = c("chr", "s", "e", "class"))
setkey(ge, chr, s2, e2)
ov <- foverlaps(tf[, .(chr, s2 = s, e2 = e, class)], ge, by.x = c("chr", "s2", "e2"), nomatch = NULL)
prox <- unique(ov[, .(class, ensg)])
cat(mode, "donors", nd, "active genes", length(act), "genes in genes_ensembl", uniqueN(ge$ensg),
    "classes", uniqueN(prox$class), "\n")

ex <- ex[ensg %in% ge$ensg]
E <- dcast(ex, ensg ~ donor, value.var = "fpkm", fill = 0)
m <- as.matrix(E[, -1]); rownames(m) <- E$ensg
ems <- rbindlist(lapply(split(prox$ensg, prox$class), function(gs) {
  p <- rownames(m) %in% gs
  if (sum(p) == 0 || all(p)) return(data.table(ems = NA_real_, n_prox = sum(p)))
  r <- log2(colMeans(m[p, , drop = FALSE]) / colMeans(m[!p, , drop = FALSE]))
  data.table(ems = mean(r[is.finite(r)]), n_prox = sum(p))
}), idcol = "class")
mu <- mean(ems$ems, na.rm = TRUE); sdv <- sd(ems$ems, na.rm = TRUE)
ems[, group := fifelse(ems > mu + sdv, "activator", fifelse(ems < mu - sdv, "repressor", "balanced"))]
rt <- fread(a[7], header = FALSE, col.names = c("class", "n_recurrent_tfp", "class_bp", "mutation_rate"))
ems <- merge(ems, rt, by = "class", all.x = TRUE)
ems[is.na(mutation_rate), `:=`(n_recurrent_tfp = 0L, mutation_rate = 0)]
setorder(ems, ems)
fwrite(ems, paste0("ems.", mode, ".tsv"), sep = "\t")
cmp <- function(g) {
  x <- ems[group == g, mutation_rate]; y <- ems[group == "balanced", mutation_rate]
  data.table(mode = mode, group = g, n_classes = length(x), n_balanced = length(y),
             median_rate = median(x), median_rate_balanced = median(y),
             wilcox_p = tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_),
             t_p = tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_))
}
s <- rbind(cmp("activator"), cmp("repressor"))
fwrite(s, paste0("ems_groups.", mode, ".tsv"), sep = "\t")
print(s); print(head(ems, 10)); print(tail(ems, 10))
