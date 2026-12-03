#!/usr/bin/env Rscript
# 07. Differential expression in GSE15852 with limma, paired by patient.
#
# Input:  data/processed/gse15852_rma_genes.rds, gse15852_samples.tsv, gse15852_probe_annotation.tsv
# Output: results/tables/gse15852_de_results.tsv
#         results/numbers/07_de_gse15852.json
#
# Design: ~ patient + condition, reference level normal, so the condition
# coefficient is tumor minus normal within patient on the log2 scale.

suppressPackageStartupMessages({ library(limma); library(data.table); library(jsonlite) })
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
proc <- file.path(root, "data", "processed"); tabs <- file.path(root, "results", "tables")
ALPHA <- 0.05

x <- readRDS(file.path(proc, "gse15852_rma_genes.rds"))
s <- fread(file.path(proc, "gse15852_samples.tsv"))
ann <- fread(file.path(proc, "gse15852_probe_annotation.tsv"))[status == "kept"]
ann[, entrez := as.character(entrez)]
stopifnot(identical(colnames(x), s$gsm), identical(rownames(x), ann$entrez))

patient <- factor(s$patient)
condition <- factor(s$condition, levels = c("normal", "tumor"))
design <- model.matrix(~ patient + condition)
stopifnot("conditiontumor" %in% colnames(design), all(table(patient, condition) == 1))

fit <- eBayes(lmFit(x, design))
tt <- as.data.table(topTable(fit, coef = "conditiontumor", number = Inf, sort.by = "none", adjust.method = "BH"),
                    keep.rownames = "entrez")
stopifnot(identical(tt$entrez, ann$entrez))
res <- data.table(entrez = tt$entrez, symbol = ann$symbol, probe = ann$probe,
                  lfc = tt$logFC, mean_expr = tt$AveExpr, t = tt$t, p = tt$P.Value, padj = tt$adj.P.Val)
res[, significant := padj < ALPHA]
res[, direction := fifelse(lfc > 0, "up", "down")]

# sanity check on the direction: the coefficient must equal the mean of (tumor - normal) within pairs
o <- order(s$patient, s$condition)   # normal, tumor for each patient
d <- x[, o][, seq(2, ncol(x), 2)] - x[, o][, seq(1, ncol(x), 2)]
stopifnot(max(abs(rowMeans(d) - res$lfc)) < 1e-8)

res <- res[order(padj, -abs(lfc))]
fwrite(res, file.path(tabs, "gse15852_de_results.tsv"), sep = "\t")

numbers <- list(
  "de.gse_genes_tested" = nrow(res), "de.gse_pairs" = nlevels(patient),
  "de.gse_significant" = res[significant == TRUE, .N],
  "de.gse_significant_up" = res[significant == TRUE & direction == "up", .N],
  "de.gse_significant_down" = res[significant == TRUE & direction == "down", .N],
  "de.gse_significant_over_2fold" = res[significant == TRUE & abs(lfc) > 1, .N],
  "de.gse_significant_over_2fold_up" = res[significant == TRUE & lfc > 1, .N],
  "de.gse_significant_over_2fold_down" = res[significant == TRUE & lfc < -1, .N]
)
write_json(numbers, file.path(root, "results", "numbers", "07_de_gse15852.json"), auto_unbox = TRUE, pretty = TRUE)
str(numbers); print(head(res, 8))
