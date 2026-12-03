#!/usr/bin/env Rscript
# 10. Classifier, part 1 (R): cross-validation folds and gene selection.
#
# The classifier uses the 50 TCGA DEGs with the largest absolute Wald statistic that
# are also on the U133A array. To keep the cross-validated score honest, the genes
# are reselected inside each fold: both DESeq2 models and the Wilcoxon test are rerun
# on that fold's training samples only (the same code as script 06). GSE15852
# expression values are never used to choose genes. Only the list of genes that the
# array measures is used, which is a property of the platform, not of the samples.
#
# Input:  data/processed/tcga_counts_filtered.rds, tcga_samples.tsv, tcga_gene_annotation.tsv,
#         gse15852_probe_annotation.tsv, gse15852_rma_genes.rds, results/tables/tcga_de_results.tsv.gz
# Output: data/processed/cv_folds.tsv                 fold of every TCGA sample
#         data/processed/cv/fold<k>_de.rds            DE results from fold k's training samples
#         results/tables/classifier_features.tsv      the 50 genes per fold and for the final model
#         data/processed/classifier_tcga_counts.tsv   raw counts of every selected gene (genes x samples)
#         data/processed/classifier_gse_values.tsv    RMA values of the final model's genes
#         results/numbers/10_classifier_features.json
#
# Usage: Rscript scripts/10_classifier_fold_de.R [fold]
#        With a fold number (1-5) only that fold's DE is run (so folds can run as
#        separate jobs). Without one, missing folds are run and the tables are written.

args <- commandArgs(trailingOnly = TRUE)
only_fold <- if (length(args) >= 1) as.integer(args[1]) else NA
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
root <- normalizePath(file.path(script_dir, ".."))
source(file.path(script_dir, "de_functions.R"))
suppressPackageStartupMessages(library(jsonlite))
proc <- file.path(root, "data", "processed"); tabs <- file.path(root, "results", "tables")
dir.create(file.path(proc, "cv"), showWarnings = FALSE)
N_FOLDS <- 5; N_FEATURES <- 50; SEED <- 20261202

counts  <- readRDS(file.path(proc, "tcga_counts_filtered.rds"))
samples <- fread(file.path(proc, "tcga_samples.tsv"))[, .(sample, patient, condition, paired)]
annot   <- fread(file.path(proc, "tcga_gene_annotation.tsv"))[status == "kept", .(ensembl, gene_name, entrez)]
annot[, entrez := as.character(entrez)]
array_genes <- as.character(fread(file.path(proc, "gse15852_probe_annotation.tsv"))[status == "kept", entrez])

# ---- folds: stratified by tumor/normal, and a patient's two samples stay together ----
# Patients are split within two strata (has a normal sample or not), so every fold
# gets the same share of normals, and no patient is in both training and test.
fold_file <- file.path(proc, "cv_folds.tsv")
if (!file.exists(fold_file)) {
  set.seed(SEED)
  pats <- unique(samples[, .(patient, paired)])
  pats[, fold := sample(rep_len(seq_len(N_FOLDS), .N)), by = paired]
  folds <- merge(samples, pats[, .(patient, fold)], by = "patient", sort = FALSE)[, .(sample, patient, condition, fold)]
  fwrite(folds, fold_file, sep = "\t")
}
folds <- fread(fold_file)
stopifnot(identical(sort(folds$sample), sort(samples$sample)), folds[, uniqueN(fold), by = patient][, all(V1 == 1)])

# Stops if any test sample is in the data used to pick genes.
assert_no_leak <- function(train_samples, test_samples) {
  if (length(intersect(train_samples, test_samples)) > 0) stop("LEAK: test samples in the gene-selection data")
  invisible(TRUE)
}

run_fold <- function(k) {
  out <- file.path(proc, "cv", sprintf("fold%d_de.rds", k))
  if (file.exists(out)) return(invisible(out))
  train <- folds[fold != k, sample]; test <- folds[fold == k, sample]
  assert_no_leak(train, test)
  s <- samples[sample %in% train, .(sample, patient, condition)]
  message(sprintf("fold %d: %d training samples, %d held out", k, nrow(s), length(test)))
  res <- run_tcga_de(counts[, s$sample], s, workers = 2, cache = file.path(proc, "cv", sprintf("fold%d_cache", k)))
  attr(res, "train_samples") <- s$sample
  saveRDS(res, out)
  invisible(out)
}

if (!is.na(only_fold)) { run_fold(only_fold); quit(save = "no") }
for (k in seq_len(N_FOLDS)) run_fold(k)

# ---- the 50 genes: DEG, on the array, largest |Wald statistic| ----
pick <- function(res) {
  d <- merge(res, annot, by = "ensembl", sort = FALSE)
  d <- d[is_deg == TRUE & !is.na(entrez) & entrez %in% array_genes]
  d <- d[order(-abs(wald_stat))][seq_len(min(N_FEATURES, .N))]
  d[, .(rank = seq_len(.N), ensembl, entrez, gene_name, wald_stat, direction)]
}
feat <- rbindlist(lapply(seq_len(N_FOLDS), function(k) {
  res <- readRDS(file.path(proc, "cv", sprintf("fold%d_de.rds", k)))
  assert_no_leak(attr(res, "train_samples"), folds[fold == k, sample])
  cbind(set = paste0("fold", k), pick(res), n_degs = res[is_deg == TRUE, .N])
}))
full <- fread(cmd = paste("zcat", shQuote(file.path(tabs, "tcga_de_results.tsv.gz"))))
final <- cbind(set = "final", pick(full[, .(ensembl, wald_stat, is_deg, direction)]), n_degs = full[is_deg == TRUE, .N])
feat <- rbind(feat, final)
stopifnot(all(feat[, .N, by = set]$N == N_FEATURES))
fwrite(feat, file.path(tabs, "classifier_features.tsv"), sep = "\t")

# ---- export the values the Python script needs ----
genes <- unique(feat$ensembl)
fwrite(data.table(ensembl = genes, counts[genes, ]), file.path(proc, "classifier_tcga_counts.tsv"), sep = "\t")
gse <- readRDS(file.path(proc, "gse15852_rma_genes.rds"))
fin <- feat[set == "final"]
fwrite(data.table(ensembl = fin$ensembl, entrez = fin$entrez, gse[fin$entrez, ]),
       file.path(proc, "classifier_gse_values.tsv"), sep = "\t")

final_set <- feat[set == "final", ensembl]
overlap <- feat[set != "final", .(shared_with_final = sum(ensembl %in% final_set)), by = set]
in_all <- feat[set != "final", .N, by = ensembl][N == N_FOLDS, .N]
numbers <- list(
  "clf.n_folds" = N_FOLDS, "clf.n_features" = N_FEATURES, "clf.seed" = SEED,
  "clf.fold_test_sizes" = paste(folds[, .N, by = fold][order(fold), N], collapse = ", "),
  "clf.fold_test_normals" = paste(folds[condition == "normal", .N, by = fold][order(fold), N], collapse = ", "),
  "clf.array_genes" = length(array_genes),
  "clf.fold_degs_min" = min(feat[set != "final", n_degs]), "clf.fold_degs_max" = max(feat[set != "final", n_degs]),
  "clf.fold_features_shared_with_final_min" = min(overlap$shared_with_final),
  "clf.fold_features_shared_with_final_max" = max(overlap$shared_with_final),
  "clf.features_in_all_folds" = in_all,
  "clf.final_features_up" = feat[set == "final" & direction == "up", .N],
  "clf.final_features_down" = feat[set == "final" & direction == "down", .N]
)
write_json(numbers, file.path(root, "results", "numbers", "10_classifier_features.json"), auto_unbox = TRUE, pretty = TRUE)
str(numbers)
