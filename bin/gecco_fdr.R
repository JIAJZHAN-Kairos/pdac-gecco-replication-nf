#!/usr/bin/env Rscript
# GECCO src/calculate_false_discovery.sh + .R on all *_done files of one mode.
#   rows with expression data in >= 3 mutated donors (column 11) -> qvalue(p) (column 14)
#   asis : drops rows with P = 0, as the original `awk '{if ($1 > 0) print $0}'` on the
#          q-value report does (P = 0 gives q = 0); fixed: keeps them
# Columns of a *_done row (calculate_pvalues.sh + .py):
#   1-3 TFP chr/start/end, 4 TFP class, 5 % donors, 6 donor(mutations) list, 7 Ensembl gene,
#   8 UCSC symbol, 9 expr in mutated donors, 10 expr in others, 11 n mutated with expr,
#   12 mean mutated, 13 mean others, 14 permutation P
# Args: mode cutoff done_files...
suppressPackageStartupMessages({ library(data.table); library(qvalue) })
a <- commandArgs(TRUE); mode <- a[1]; cutoff <- as.integer(a[2]); files <- a[-(1:2)]
cols <- c("chr", "start", "end", "tfp_class", "pct_donors", "donor_mutations", "ensg", "symbol",
          "expr_mut", "expr_wt", "n_mut", "mean_mut", "mean_wt", "p")
rd <- function(f) if (file.size(f) > 0) fread(f, header = FALSE, sep = "\t", col.names = cols,
                                                colClasses = list(character = c(9, 10))) else NULL
x <- rbindlist(lapply(files, rd))
fwrite(x[, !c("expr_mut", "expr_wt")], paste0("Recur.Summary.TFP.processed.", mode, ".tsv"), sep = "\t")
y <- x[n_mut >= cutoff]
note <- "qvalue default"
q <- tryCatch(qvalue(y$p)$qvalues, error = function(e) { note <<- paste("qvalue failed:", conditionMessage(e), "-> pi0 = 1 (BH)"); qvalue(y$p, pi0 = 1)$qvalues })
y[, q := q]
if (mode == "asis") y <- y[p > 0]
setorder(y, q, p)
fwrite(y[, !c("expr_mut", "expr_wt")], paste0("Recur.Summary.TFP.processed_", cutoff, ".", mode, ".tsv"), sep = "\t")
s <- data.table(mode = mode, tfp_rows_tested = nrow(x), rows_ge_cutoff = nrow(x[n_mut >= cutoff]),
                rows_reported = nrow(y), p_lt_0.05 = sum(y$p < 0.05), q_lt_0.25 = sum(y$q < 0.25),
                q_lt_0.25_p_lt_0.05 = sum(y$q < 0.25 & y$p < 0.05), qvalue_note = note)
fwrite(s, paste0("fdr_summary.", mode, ".tsv"), sep = "\t")
print(s)
