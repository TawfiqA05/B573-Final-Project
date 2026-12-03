#!/usr/bin/env Rscript
# 05. Quality control: PCA, batch checks, sample clustering.
#
# Input:  data/processed/tcga_vst.rds, tcga_samples.tsv,
#         data/processed/gse15852_rma_genes.rds, gse15852_samples.tsv
# Output: results/tables/qc_tcga_pca_scores.tsv, qc_gse15852_pca_scores.tsv
#         results/tables/qc_tcga_batch_r2.tsv           how much of each PC is explained by condition, site, plate
#         results/tables/qc_tcga_batch_by_condition.tsv site and plate against tumor/normal (confounding check)
#         results/tables/qc_flagged_samples.tsv         samples that sit with the other group or far from the rest
#         results/figures/qc_tcga_sample_clustering.png/.pdf
#         results/numbers/05_qc.json
#
# The PCA scatter plots themselves are drawn by 13_figures.py from the score tables.

suppressPackageStartupMessages({ library(data.table); library(matrixStats); library(pheatmap); library(jsonlite) })
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
proc <- file.path(root, "data", "processed"); tabs <- file.path(root, "results", "tables")
figs <- file.path(root, "results", "figures")
dir.create(tabs, recursive = TRUE, showWarnings = FALSE); dir.create(figs, recursive = TRUE, showWarnings = FALSE)

N_TOP <- 500            # most variable genes, as in the proposal
BATCH_R2_LARGE <- 0.30  # threshold fixed in analysis_plan.md before looking at the data

run_pca <- function(x) {
  top <- order(rowVars(x), decreasing = TRUE)[seq_len(N_TOP)]
  p <- prcomp(t(x[top, ]), center = TRUE, scale. = FALSE)
  list(scores = p$x[, 1:10], var = p$sdev^2 / sum(p$sdev^2), top = rownames(x)[top])
}
# Area under the ROC curve for "tumor scores higher than normal" on one axis.
# 0.5 means no separation, 0 or 1 means complete separation.
auc <- function(score, is_tumor) {
  r <- rank(score); n1 <- sum(is_tumor); n0 <- sum(!is_tumor)
  (sum(r[is_tumor]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
adj_r2 <- function(y, f) summary(lm(y ~ f))$adj.r.squared

# For each sample: is it closer to the other group's centre than to its own (PC1-PC2),
# and is it far from its own group (robust z-score above 5 on PC1, PC2 or PC3)?
flag_samples <- function(scores, condition) {
  cen <- sapply(c("normal", "tumor"), function(g) colMeans(scores[condition == g, 1:2, drop = FALSE]))
  d_own   <- sqrt(rowSums((scores[, 1:2] - t(cen[, condition]))^2))
  other   <- ifelse(condition == "tumor", "normal", "tumor")
  d_other <- sqrt(rowSums((scores[, 1:2] - t(cen[, other]))^2))
  z <- sapply(1:3, function(k) {
    out <- numeric(nrow(scores))
    for (g in c("normal", "tumor")) {
      i <- condition == g
      out[i] <- abs(scores[i, k] - median(scores[i, k])) / mad(scores[i, k])
    }
    out
  })
  data.table(sample = rownames(scores), condition = condition,
             closer_to_other_group = d_other < d_own, max_robust_z = round(rowMaxs(z), 2),
             far_from_own_group = rowMaxs(z) > 5)
}

# ---------------- TCGA ----------------
vst <- readRDS(file.path(proc, "tcga_vst.rds"))
s <- fread(file.path(proc, "tcga_samples.tsv"))
stopifnot(identical(colnames(vst), s$sample))
pca <- run_pca(vst)
sc <- data.table(sample = s$sample, patient = s$patient, condition = s$condition, tss = s$tss, plate = s$plate,
                 paired = s$paired, assigned_reads = s$assigned_reads, pca$scores)
fwrite(sc, file.path(tabs, "qc_tcga_pca_scores.tsv"), sep = "\t")

is_tumor <- s$condition == "tumor"
r2 <- rbindlist(lapply(1:5, function(k) {
  y <- pca$scores[, k]; res <- residuals(lm(y ~ s$condition))
  data.table(pc = paste0("PC", k), variance_explained = pca$var[k],
             adj_r2_condition = adj_r2(y, s$condition),
             adj_r2_tss = adj_r2(y, s$tss), adj_r2_plate = adj_r2(y, s$plate),
             adj_r2_tss_after_condition = adj_r2(res, s$tss),
             adj_r2_plate_after_condition = adj_r2(res, s$plate))
}))
fwrite(r2[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 4) else v)], file.path(tabs, "qc_tcga_batch_r2.tsv"), sep = "\t")

by_batch <- rbind(
  s[, .(factor = "tss", tumor = sum(condition == "tumor"), normal = sum(condition == "normal")), by = .(level = tss)],
  s[, .(factor = "plate", tumor = sum(condition == "tumor"), normal = sum(condition == "normal")), by = .(level = plate)])
setcolorder(by_batch, c("factor", "level")); setorder(by_batch, factor, -normal, -tumor)
fwrite(by_batch, file.path(tabs, "qc_tcga_batch_by_condition.tsv"), sep = "\t")

large <- function(col) max(r2[pc %in% c("PC1", "PC2")][[col]]) >= BATCH_R2_LARGE
tss_large <- large("adj_r2_tss_after_condition"); plate_large <- large("adj_r2_plate_after_condition")

fl_t <- flag_samples(pca$scores, s$condition)
fl_t[, dataset := "TCGA-BRCA"]
fl_t <- merge(fl_t, s[, .(sample, assigned_reads)], by = "sample", sort = FALSE)

# Sample clustering on the same 500 genes (1 - Pearson correlation, average linkage)
cc <- cor(vst[pca$top, ])
hc <- hclust(as.dist(1 - cc), method = "average")
two <- cutree(hc, k = 2)
cut_tab <- table(cluster = two, condition = s$condition)
# name the cluster holding most normals "normal-like"
normal_cluster <- as.integer(names(which.max(cut_tab[, "normal"])))
ann <- data.frame(Tissue = ifelse(is_tumor, "Tumor", "Normal"), row.names = s$sample)
ann_col <- list(Tissue = c(Tumor = "#D55E00", Normal = "#0072B2"))   # Okabe-Ito
for (dev in c("png", "pdf")) {
  f <- file.path(figs, paste0("qc_tcga_sample_clustering.", dev))
  if (dev == "png") png(f, width = 2400, height = 2200, res = 300) else pdf(f, width = 8, height = 7.3)
  pheatmap(cc, cluster_rows = hc, cluster_cols = hc, show_rownames = FALSE, show_colnames = FALSE,
           annotation_col = ann, annotation_colors = ann_col, treeheight_row = 0,
           color = viridisLite::viridis(100), border_color = NA,
           main = "TCGA-BRCA sample correlation, 500 most variable genes")
  dev.off()
}

# ---------------- GSE15852 ----------------
g <- readRDS(file.path(proc, "gse15852_rma_genes.rds"))
gs <- fread(file.path(proc, "gse15852_samples.tsv"))
stopifnot(identical(colnames(g), gs$gsm))
gp <- run_pca(g)
gsc <- data.table(sample = gs$gsm, patient = gs$patient, condition = gs$condition, gp$scores)
fwrite(gsc, file.path(tabs, "qc_gse15852_pca_scores.tsv"), sep = "\t")
fl_g <- flag_samples(gp$scores, gs$condition); fl_g[, dataset := "GSE15852"]; fl_g[, assigned_reads := NA]

flags <- rbind(fl_t, fl_g)[closer_to_other_group | far_from_own_group]
# A technical reason to drop a TCGA sample would be a very small library. None is dropped otherwise.
flags[, technical_problem := !is.na(assigned_reads) & assigned_reads < 1e7]
flags[, decision := ifelse(technical_problem, "drop", "keep")]
fwrite(flags, file.path(tabs, "qc_flagged_samples.tsv"), sep = "\t")

numbers <- list(
  "qc.tcga_pc1_variance_pct" = round(100 * pca$var[1], 1), "qc.tcga_pc2_variance_pct" = round(100 * pca$var[2], 1),
  "qc.tcga_pc1_auc_tumor_vs_normal" = round(max(auc(pca$scores[, 1], is_tumor), 1 - auc(pca$scores[, 1], is_tumor)), 3),
  "qc.tcga_pc1_adj_r2_condition" = round(r2$adj_r2_condition[1], 3),
  "qc.tcga_pc2_adj_r2_condition" = round(r2$adj_r2_condition[2], 3),
  "qc.tcga_max_adj_r2_tss_after_condition_pc1_pc2" = round(max(r2$adj_r2_tss_after_condition[1:2]), 3),
  "qc.tcga_max_adj_r2_plate_after_condition_pc1_pc2" = round(max(r2$adj_r2_plate_after_condition[1:2]), 3),
  "qc.batch_r2_threshold" = BATCH_R2_LARGE,
  "qc.tcga_tss_effect_large" = tss_large, "qc.tcga_plate_effect_large" = plate_large,
  "qc.tcga_tss_with_normals" = by_batch[factor == "tss" & normal > 0, .N],
  "qc.tcga_plates_with_normals" = by_batch[factor == "plate" & normal > 0, .N],
  "qc.tcga_normals_in_plates_without_tumors" = by_batch[factor == "plate" & tumor == 0, sum(normal)],
  "qc.tcga_normals_in_tss_without_tumors" = by_batch[factor == "tss" & tumor == 0, sum(normal)],
  "qc.tcga_cluster_normal_like_normals" = unname(cut_tab[as.character(normal_cluster), "normal"]),
  "qc.tcga_cluster_normal_like_tumors" = unname(cut_tab[as.character(normal_cluster), "tumor"]),
  "qc.tcga_tumors_closer_to_normal_centroid" = fl_t[condition == "tumor" & closer_to_other_group, .N],
  "qc.tcga_normals_closer_to_tumor_centroid" = fl_t[condition == "normal" & closer_to_other_group, .N],
  "qc.tcga_samples_far_from_own_group" = fl_t[far_from_own_group == TRUE, .N],
  "qc.tcga_samples_dropped" = flags[dataset == "TCGA-BRCA" & decision == "drop", .N],
  "qc.gse_pc1_variance_pct" = round(100 * gp$var[1], 1), "qc.gse_pc2_variance_pct" = round(100 * gp$var[2], 1),
  "qc.gse_pc1_auc_tumor_vs_normal" = round(max(auc(gp$scores[, 1], gs$condition == "tumor"),
                                               1 - auc(gp$scores[, 1], gs$condition == "tumor")), 3),
  "qc.gse_tumors_closer_to_normal_centroid" = fl_g[condition == "tumor" & closer_to_other_group, .N],
  "qc.gse_normals_closer_to_tumor_centroid" = fl_g[condition == "normal" & closer_to_other_group, .N],
  "qc.gse_samples_far_from_own_group" = fl_g[far_from_own_group == TRUE, .N],
  "qc.gse_samples_dropped" = 0L
)
write_json(numbers, file.path(root, "results", "numbers", "05_qc.json"), auto_unbox = TRUE, pretty = TRUE)
print(r2); print(cut_tab); str(numbers)
