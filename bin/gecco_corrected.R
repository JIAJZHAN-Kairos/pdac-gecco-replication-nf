#!/usr/bin/env Rscript
# Corrected expression test (not part of GECCO): same TFP -> gene links and mutated-donor sets as
# GECCO (Recur.Summary.TFP.processed.<mode>.tsv), tested with
#   voom log-CPM + precision weights (edgeR filterByExpr genes only),
#   weighted linear model  expr ~ batch [+ purity + gene CN] + mutated,
#   P from permuting "mutated" within strata = RNA batch x mutation-burden tertile (within batch),
#   adaptive: 1,000 permutations, more (10,000 then 100,000) while P stays small.
# Unlinked-gene negative control: each mutated-donor set is also tested against random expressed
# genes on other chromosomes (same model, 1,000 permutations); a well-calibrated test gives
# uniform P there. Rows are tested once per unique (gene, donor set).
# Models: full  = batch + purity + gene CN, donors with covariates
#         batch = batch only, all donors with RNA
# Args: model processed.tsv EXP/exp_seq.cleaned cov_donors.tsv gene_cn.tsv.gz donors_used.tsv
#       genes_ensembl n_control cpus min_mut
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR); library(qvalue); library(parallel) })
a <- commandArgs(TRUE)
model <- a[1]; n_ctrl <- as.integer(a[8]); cpus <- as.integer(a[9]); min_mut <- as.integer(a[10])
set.seed(20261204)
rows <- fread(a[2])
cov <- fread(a[4]); du <- fread(a[6])
ex <- fread(a[3], header = FALSE, col.names = c("donor", "raw", "ensg"), select = c(1, 3, 4))
cnt <- dcast(ex, ensg ~ donor, value.var = "raw", fill = 0); rm(ex)
M <- as.matrix(cnt[, -1]); rownames(M) <- cnt$ensg; rm(cnt)

cov <- cov[gecco_id %in% colnames(M)]
if (model == "full") cov <- cov[has_cov == TRUE]
cov <- merge(cov, du[, .(gecco_id, n_snv)], by = "gecco_id")
cov[, burden := as.integer(cut(rank(n_snv, ties.method = "first"), 3)), by = batch]
cov[, stratum := paste(batch, burden)]
M <- M[, cov$gecco_id]
batch <- factor(cov$batch)
X0 <- if (nlevels(batch) > 1) model.matrix(~ batch) else matrix(1, ncol(M), 1)
if (model == "full") X0 <- cbind(X0, purity = cov$purity)
dge <- DGEList(M)
keep <- filterByExpr(dge, X0)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
v <- voom(dge, X0)
E <- v$E; W <- v$weights; rownames(W) <- rownames(E)
cat(model, "donors", ncol(E), "genes kept", nrow(E), "of", nrow(M), "\n")
if (model == "full") {
  gcn <- fread(cmd = paste("gzip -dc", shQuote(a[5])))
  CN <- as.matrix(gcn[, cov$gecco_id, with = FALSE]); rownames(CN) <- gcn$ensg
}
strata <- split(seq_len(ncol(E)), cov$stratum)
perm <- function(x, B) {
  P <- matrix(x, length(x), B)
  for (s in strata) if (length(s) > 1) P[s, ] <- apply(P[s, , drop = FALSE], 2, sample)
  P
}
tstat <- function(qrX, y, Xm, df) {
  ry <- qr.resid(qrX, y); rx <- qr.resid(qrX, Xm)
  sxx <- colSums(rx * rx); b <- colSums(rx * ry) / sxx
  rss <- sum(ry * ry) - b^2 * sxx
  b / sqrt(pmax(rss, 1e-12) / df / sxx)
}
test1 <- function(g, x, Bs = c(1000, 10000, 100000)) {
  if (!g %in% rownames(E) || sum(x) < min_mut) return(c(NA, NA, NA, NA))
  w <- sqrt(W[g, ]); Xg <- X0
  if (model == "full") Xg <- cbind(Xg, cn = if (g %in% rownames(CN)) CN[g, ] else 0)
  Xg <- Xg[, apply(Xg, 2, function(z) var(z) > 0) | seq_len(ncol(Xg)) == 1, drop = FALSE]
  qrX <- qr(Xg * w); y <- E[g, ] * w
  df <- ncol(E) - qrX$rank - 1
  t0 <- tstat(qrX, y, matrix(x * w), df)
  hits <- 0; n <- 0
  for (B in Bs) {
    tp <- tstat(qrX, y, perm(x, B) * w, df)
    hits <- hits + sum(abs(tp) >= abs(t0)); n <- n + B
    if ((hits + 1) / (n + 1) > 10 / B) break
  }
  c(t0, (hits + 1) / (n + 1), n, 2 * pt(-abs(t0), df))
}

rows[, row_id := .I]
rows[, donors := sapply(strsplit(donor_mutations, ","), function(z) paste(sort(unique(sub("\\(.*", "", z))), collapse = ","))]
rows[, n_mut_model := sapply(strsplit(donors, ","), function(z) sum(z %in% cov$gecco_id))]
u <- unique(rows[n_mut_model >= min_mut, .(ensg, donors, chr)])
cat("rows", nrow(rows), "rows with >=", min_mut, "mutated donors in model:", rows[n_mut_model >= min_mut, .N],
    "unique tests", nrow(u), "\n")
finish_empty <- function(reason) {
  # nothing testable (e.g. a small pilot): write empty outputs and a summary instead of failing
  cat(reason, "\n")
  fwrite(rows[, !c("p", "row_id")], paste0("corrected_", model, ".tsv"), sep = "\t")
  fwrite(data.table(donors = character(), ensg = character(), t = numeric(), p_perm = numeric()),
         paste0("corrected_", model, "_unlinked_control.tsv"), sep = "\t")
  fwrite(data.table(model = model, donors = ncol(E), genes_voom = nrow(E), rows_in = nrow(rows), unique_tests = 0L,
                    qvalue_note = reason), paste0("corrected_", model, "_summary.tsv"), sep = "\t")
  quit(save = "no", status = 0)
}
if (nrow(u) == 0) finish_empty(paste("no row with >=", min_mut, "mutated donors in this model"))
xs <- lapply(strsplit(u$donors, ","), function(z) as.numeric(cov$gecco_id %in% z))
res <- mclapply(seq_len(nrow(u)), function(i) test1(u$ensg[i], xs[[i]]), mc.cores = cpus)
res <- do.call(rbind, res)
u[, `:=`(t = res[, 1], p_perm = res[, 2], n_perm = res[, 3], p_param = res[, 4])]
u[, status := ifelse(is.na(t), ifelse(ensg %in% rownames(E), "too_few_mut", "low_expr"), "tested")]
note <- "qvalue default"
ok <- u$status == "tested"
if (!any(ok)) finish_empty("no testable row (genes filtered as low expression)")
u[ok, q := tryCatch(qvalue(p_perm)$qvalues, error = function(e) {
  note <<- paste("qvalue failed:", conditionMessage(e), "-> pi0 = 1 (BH)"); qvalue(p_perm, pi0 = 1)$qvalues })]

# unlinked-gene control
ge <- fread(a[7], header = FALSE, col.names = c("gchr", "gs", "ge", "ensg"))
ge <- unique(ge[ensg %in% rownames(E), .(ensg, gchr)], by = "ensg")
ud <- unique(u[ok, .(donors, chr)])
ctl <- mclapply(seq_len(nrow(ud)), function(i) {
  x <- as.numeric(cov$gecco_id %in% strsplit(ud$donors[i], ",")[[1]])
  gs <- sample(ge[gchr != ud$chr[i], ensg], n_ctrl)
  r <- t(sapply(gs, function(g) test1(g, x, Bs = 1000)))
  data.table(donors = ud$donors[i], ensg = gs, t = r[, 1], p_perm = r[, 2])
}, mc.cores = cpus)
ctl <- rbindlist(ctl)

out <- merge(rows[, !c("p")], u[, .(ensg, donors, t, p_perm, n_perm, p_param, q, status)], by = c("ensg", "donors"), all.x = TRUE)
out[n_mut_model < min_mut, status := "too_few_mut"]
setorder(out, q, p_perm, row_id)
fwrite(out[, !c("row_id")], paste0("corrected_", model, ".tsv"), sep = "\t")
fwrite(ctl, paste0("corrected_", model, "_unlinked_control.tsv"), sep = "\t")
fr <- function(p, cut) round(mean(p < cut, na.rm = TRUE), 4)
s <- data.table(model = model, donors = ncol(E), genes_voom = nrow(E), rows_in = nrow(rows),
                unique_tests = sum(ok), low_expr = sum(u$status == "low_expr"),
                p_lt_0.05 = sum(u$p_perm < 0.05, na.rm = TRUE), q_lt_0.25 = sum(u$q < 0.25, na.rm = TRUE),
                q_lt_0.1 = sum(u$q < 0.1, na.rm = TRUE),
                frac_p_lt_0.05_tfp = fr(u$p_perm, 0.05), frac_p_lt_0.05_control = fr(ctl$p_perm, 0.05),
                frac_p_lt_0.01_tfp = fr(u$p_perm, 0.01), frac_p_lt_0.01_control = fr(ctl$p_perm, 0.01),
                control_tests = sum(!is.na(ctl$p_perm)), qvalue_note = note)
fwrite(s, paste0("corrected_", model, "_summary.tsv"), sep = "\t")
print(s)
