#!/usr/bin/env Rscript
# Covariates for the corrected expression model (not part of GECCO).
#   purity, ploidy : PURPLE (hmf / internal / apgi) or PCAWG consensus (PACA-AU / PACA-CA PCAWG donors)
#   gene CN        : PURPLE gene table (mean of minCopyNumber and maxCopyNumber) or PCAWG consensus
#                    gene-level total CN; stored as log2((CN + 0.1) / (ploidy + 0.1)); a gene with no
#                    call in a donor gets 0 (CN = ploidy)
# Donors without CN/purity (ICGC samples outside PCAWG) keep NA and enter only the batch-only model.
# Args: cov_manifest.tsv purple_cnv_gene_dir purple_purity_dir pcawg_gene_cn.gz pcawg_purity.gz
#       gencode.gtf.gz expr_donors.tsv
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
man <- fread(a[1]); ed <- fread(a[7])
man <- man[gecco_id %in% ed$gecco_id]
man <- merge(man, ed[, .(gecco_id, batch)], by = "gecco_id")

g <- fread(cmd = paste("gzip -dc", shQuote(a[6]), "| awk -F'\\t' '$3==\"gene\"'"), header = FALSE, sep = "\t")
g[, `:=`(ensg = sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", V9)),
         symbol = sub('.*gene_name "([^"]+)".*', "\\1", V9))]
g <- unique(g[!grepl("_PAR_Y", V9), .(symbol, ensg)])
g <- g[, if (uniqueN(ensg) == 1) .SD, by = symbol]

pur <- list(); cn <- list()
for (i in which(man$cn_type == "purple")) {
  s <- man$cn_key[i]; id <- man$gecco_id[i]
  p <- fread(file.path(a[3], paste0(s, ".purple.purity.tsv")))
  pur[[id]] <- data.table(gecco_id = id, purity = p$purity, ploidy = p$ploidy)
  x <- fread(file.path(a[2], paste0(s, ".purple.cnv.gene.tsv")), select = c("gene", "minCopyNumber", "maxCopyNumber"))
  x <- x[, .(cn = mean((minCopyNumber + maxCopyNumber) / 2)), by = gene]
  cn[[id]] <- data.table(gecco_id = id, symbol = x$gene, cn = pmax(x$cn, 0))
}
pc <- man[cn_type == "pcawg"]
if (nrow(pc)) {
  pp <- fread(cmd = paste("gzip -dc", shQuote(a[5])))
  pp <- pp[samplename %in% pc$cn_key]
  for (i in seq_len(nrow(pc))) {
    r <- pp[samplename == pc$cn_key[i]]
    pur[[pc$gecco_id[i]]] <- data.table(gecco_id = pc$gecco_id[i], purity = r$purity, ploidy = r$ploidy)
  }
  hdr <- names(fread(cmd = paste("gzip -dc", shQuote(a[4]), "| head -1")))
  x <- fread(cmd = paste("gzip -dc", shQuote(a[4])), select = c("Gene Symbol", intersect(pc$cn_key, hdr)))
  setnames(x, "Gene Symbol", "symbol")
  x[, symbol := sub("\\|.*", "", symbol)]
  x <- melt(x, id.vars = "symbol", variable.name = "cn_key", value.name = "cn")
  x <- x[is.finite(cn)]
  x <- merge(x, pc[, .(cn_key, gecco_id)], by = "cn_key")
  cn[["pcawg"]] <- x[, .(cn = mean(cn)), by = .(gecco_id, symbol)]
}
pur <- rbindlist(pur)
man <- merge(man, pur, by = "gecco_id", all.x = TRUE)
cn <- rbindlist(cn, use.names = TRUE)
cn <- merge(cn, g, by = "symbol")
cn <- cn[, .(cn = mean(cn)), by = .(gecco_id, ensg)]
cn <- merge(cn, man[, .(gecco_id, ploidy)], by = "gecco_id")
cn[, lcn := round(log2((cn + 0.1) / (ploidy + 0.1)), 4)]
w <- dcast(cn, ensg ~ gecco_id, value.var = "lcn", fill = 0)
fwrite(w, "gene_cn.tsv.gz", sep = "\t")
man[, has_cov := is.finite(purity) & is.finite(ploidy) & gecco_id %in% names(w)]
fwrite(man, "cov_donors.tsv", sep = "\t")
s <- man[, .N, by = .(batch, cn_type, has_cov)][order(batch, cn_type)]
fwrite(s, "cov_summary.tsv", sep = "\t")
print(s); cat("genes with CN:", nrow(w), "\n")
