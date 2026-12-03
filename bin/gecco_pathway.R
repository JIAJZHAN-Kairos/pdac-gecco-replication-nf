#!/usr/bin/env Rscript
# Pathway analysis in the manner of Feigin et al. 2017 (Online Methods section 4; DAVID with Bonferroni
# P < 0.05). DAVID is replaced by an offline hypergeometric test on MSigDB 7.5.1 (msigdbr):
# GO biological process (in place of GOTERM_BP_FAT) and KEGG; DAVID's SP_PIR_KEYWORDS, PANTHER and
# SMART categories have no offline equivalent here. Bonferroni within each collection.
# Gene lists (TFP -> gene by the GECCO rule: TFP +/- 2 kb overlapping genes_ensembl; the gene with the
# most overlaps, ties to the larger Ensembl ID, as `sort -rg | head -1` does):
#   clusters_gt5   genes near TFPs mutated in > 5 donors (paper Fig. 3c)
#   suz12_mutated  genes near recurrently mutated SUZ12 TFPs (paper Fig. 7a)
#   suz12_never    genes near SUZ12 TFPs never recurrently mutated, minus suz12_mutated
# Universes: genome (all genes_ensembl genes in the collection, as DAVID's default) and
# tfp_proximal (genes with any ENCODE TFP within 2 kb), the second as a sensitivity check.
# Args: mode Recur.Summary.TFP.bed genes_ensembl ENCODE.annotation.gz min_donors
suppressPackageStartupMessages({ library(data.table); library(msigdbr) })
a <- commandArgs(TRUE); mode <- a[1]; min_d <- as.integer(a[5])
ge <- fread(a[3], header = FALSE, col.names = c("chr", "s", "e", "ensg"))
ge[, `:=`(s2 = s, e2 = e)]
setkey(ge, chr, s2, e2)
map_gene <- function(tf) {
  q <- tf[, .(id, chr, s2 = s - 2000, e2 = e + 2000)]
  ov <- foverlaps(q, ge, by.x = c("chr", "s2", "e2"), nomatch = NULL)
  ov <- ov[, .N, by = .(id, ensg)]
  setorder(ov, id, -N, -ensg)
  ov[, .SD[1], by = id][, .(id, ensg)]
}
rs <- fread(a[2], header = FALSE, sep = "\t", select = c(1:4, 6), col.names = c("chr", "s", "e", "class", "donors"))
rs[, n_donors := sapply(strsplit(donors, ","), function(z) uniqueN(sub("\\(.*", "", z[grepl("^DO", z)])))]
rs[, id := .I]
rs <- merge(rs, map_gene(rs), by = "id", all.x = TRUE)
tf <- fread(cmd = paste("gzip -dc", shQuote(a[4]), "| grep TFP | sed 's/TFP.//g'"), header = FALSE, select = 1:4,
            col.names = c("chr", "s", "e", "class"))
tf[, id := .I]
suz <- tf[class == "SUZ12"]
suz <- merge(suz, map_gene(suz), by = "id")
suz_rec <- unique(rs[class == "SUZ12" & !is.na(ensg), ensg])
setkey(rs, chr, s, e)
tfu <- tf[, .(chr, s2 = s - 2000, e2 = e + 2000)]
prox_all <- unique(foverlaps(tfu, ge, by.x = c("chr", "s2", "e2"), nomatch = NULL)$ensg)
lists <- list(clusters_gt5 = unique(rs[n_donors > min_d & !is.na(ensg), ensg]),
              suz12_mutated = suz_rec,
              suz12_never = setdiff(unique(suz$ensg), suz_rec))

cols <- list(GO_BP = msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP"),
             KEGG = msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG"))
idcol <- if ("ensembl_gene" %in% names(cols[[1]])) "ensembl_gene" else "human_ensembl_gene"
res <- list()
for (cn in names(cols)) {
  m <- unique(as.data.table(cols[[cn]])[, .(term = gs_name, ensg = get(idcol))])
  for (un in c("genome", "tfp_proximal")) {
    U <- intersect(unique(ge$ensg), m$ensg)
    if (un == "tfp_proximal") U <- intersect(U, prox_all)
    mm <- m[ensg %in% U]
    sizes <- mm[, .(K = .N), by = term][K >= 5 & K <= 2000]
    for (ln in names(lists)) {
      L <- intersect(lists[[ln]], U)
      if (length(L) < 3) next
      h <- mm[ensg %in% L, .(k = .N, genes = paste(sort(ensg), collapse = ",")), by = term]
      h <- merge(h, sizes, by = "term")
      h[, `:=`(collection = cn, universe = un, list = ln, n_list = length(L), N = length(U))]
      h[, p := phyper(k - 1, K, N - K, n_list, lower.tail = FALSE)]
      h[, fold := (k / n_list) / (K / N)]
      h[, p_bonf := pmin(1, p * nrow(sizes))]
      res[[length(res) + 1]] <- h
    }
  }
}
res <- rbindlist(res)
setorder(res, list, universe, collection, p)
fwrite(res[, .(mode = mode, list, universe, collection, term, k, K, n_list, N, fold, p, p_bonf, genes)],
       paste0("pathway.", mode, ".tsv"), sep = "\t")
s <- res[, .(n_list = n_list[1], terms_tested = .N, bonf_lt_0.05 = sum(p_bonf < 0.05),
             top = paste(head(term[p_bonf < 0.05], 5), collapse = "; ")), by = .(list, universe, collection)]
fwrite(cbind(mode = mode, s), paste0("pathway_summary.", mode, ".tsv"), sep = "\t")
fwrite(data.table(mode = mode, list = names(lists), n_genes = lengths(lists)), paste0("pathway_lists.", mode, ".tsv"), sep = "\t")
print(s)
