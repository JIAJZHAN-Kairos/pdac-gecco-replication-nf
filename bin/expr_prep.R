#!/usr/bin/env Rscript
# Expression input in the shape GECCO reads (ICGC_PATH/EXP/exp_seq.cleaned):
#   donor_id  normalized_read_count  raw_read_count  ensembl_gene_id   (no header)
# GECCO used ICGC FPKM. A per-gene t-test across donors is unchanged by a per-gene
# constant, so within-sample CPM gives the same statistic as FPKM (gene length cancels).
# Values are written with %.6G so that very small values carry "E-", as the
# `grep -v "E-"` in GECCO's calculate_pvalues.sh expects to meet.
# Symbols are mapped to Ensembl IDs with GENCODE v41 (symbols with one gene ID only).
# Args: counts.tsv.gz sample_sheet.tsv gencode.gtf.gz donors_used.tsv
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
cnt <- fread(cmd = paste("gzip -dc", shQuote(a[1])))
setnames(cnt, 1, "symbol")
ss <- fread(a[2])
du <- fread(a[4])
g <- fread(cmd = paste("gzip -dc", shQuote(a[3]), "| awk -F'\\t' '$3==\"gene\"'"), header = FALSE, sep = "\t")
g <- g[V1 %in% paste0("chr", c(1:22, "X", "Y", "M"))]
g[, `:=`(ensg = sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", V9)),
         symbol = sub('.*gene_name "([^"]+)".*', "\\1", V9))]
g <- unique(g[!grepl("_PAR_Y", V9), .(symbol, ensg)])
g <- g[, if (uniqueN(ensg) == 1) .SD, by = symbol]

keep <- du[as.character(has_rna) %in% c("True", "TRUE"), patient]
ss <- ss[patient %in% keep & col %in% names(cnt)]
stopifnot(!anyDuplicated(ss$patient))
mat <- as.matrix(cnt[, ss$col, with = FALSE]); rownames(mat) <- cnt$symbol
lib <- colSums(mat)
cpm <- sweep(mat, 2, lib, "/") * 1e6
cpm <- cpm[rownames(cpm) %in% g$symbol, , drop = FALSE]
raw <- mat[rownames(cpm), , drop = FALSE]
ensg <- g$ensg[match(rownames(cpm), g$symbol)]
dir.create("EXP")
out <- data.table(donor = rep(paste0("DO", ss$patient), each = nrow(cpm)),
                  norm = sprintf("%.6G", as.vector(cpm)),
                  raw = as.vector(raw),
                  ensg = rep(ensg, times = ncol(cpm)))
fwrite(out, "EXP/exp_seq.cleaned", sep = "\t", col.names = FALSE, quote = FALSE)
fwrite(data.table(item = c("donors", "genes", "symbols_dropped_no_unique_ensg", "values_with_E-"),
                  value = c(ncol(cpm), nrow(cpm), nrow(mat) - nrow(cpm), sum(grepl("E-", out$norm)))),
       "expr_summary.tsv", sep = "\t")
fwrite(ss[, .(gecco_id = paste0("DO", patient), patient, col, batch, libsize = lib)], "expr_donors.tsv", sep = "\t")
