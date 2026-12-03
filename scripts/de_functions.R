# Shared functions for the TCGA differential expression analysis.
# Used by 06_de_tcga.R (all samples) and 10_classifier_fold_de.R (training samples
# of each cross-validation fold), so both run exactly the same tests.

suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(BiocParallel) })

ALPHA <- 0.05          # FDR level for every test
LFC_THRESHOLD <- 1     # tested directly: |log2 fold change| > 1, i.e. more than 2-fold

# One Wilcoxon rank-sum test per gene (normal approximation with continuity
# correction, as in wilcox.test(exact = FALSE)), computed for all genes at once.
# Checked against stats::wilcox.test in 06_de_tcga.R.
row_wilcoxon <- function(x, is_tumor) {
  r <- matrixStats::rowRanks(x, ties.method = "average")
  n1 <- sum(is_tumor); n0 <- sum(!is_tumor); n <- n1 + n0
  w <- rowSums(r[, is_tumor, drop = FALSE]) - n1 * (n1 + 1) / 2   # the W statistic of wilcox.test
  # tie correction: sum over tied groups of (t^3 - t), per gene
  ties <- apply(r, 1, function(v) { t <- tabulate(match(v, unique(v))); sum(t^3 - t) })
  sigma <- sqrt((n1 * n0 / 12) * ((n + 1) - ties / (n * (n - 1))))
  z <- w - n1 * n0 / 2
  z <- (z - sign(z) * 0.5) / sigma
  p <- 2 * pnorm(-abs(z))
  p[sigma == 0] <- 1
  data.table(wilcox_w = w, wilcox_p = p)
}

# Runs the three tests of the proposal on a set of samples.
#   counts   integer matrix, genes x samples (raw counts, already gene-filtered)
#   samples  data.table with columns sample, patient, condition ("normal"/"tumor")
# Returns one row per gene. Reference level is normal, so a positive log2 fold
# change means higher in tumor.
run_tcga_de <- function(counts, samples, workers = 1, shrink = FALSE, verbose = TRUE) {
  stopifnot(identical(colnames(counts), samples$sample))
  say <- function(...) if (verbose) message(format(Sys.time(), "%H:%M:%S "), ...)
  bp <- if (workers > 1) MulticoreParam(workers) else SerialParam()
  cond <- factor(samples$condition, levels = c("normal", "tumor"))

  # ---- Unpaired model: every tumor against every normal ----
  say("unpaired model: ", ncol(counts), " samples (", sum(cond == "tumor"), " tumor, ", sum(cond == "normal"), " normal)")
  dds <- DESeqDataSetFromMatrix(counts, data.frame(condition = cond, row.names = samples$sample), ~ condition)
  dds <- DESeq(dds, quiet = TRUE, parallel = workers > 1, BPPARAM = bp)
  coef_name <- "condition_tumor_vs_normal"
  stopifnot(coef_name %in% resultsNames(dds))
  # the 2-fold claim is the hypothesis being tested, not a cutoff applied afterwards
  thr <- results(dds, name = coef_name, lfcThreshold = LFC_THRESHOLD, altHypothesis = "greaterAbs", alpha = ALPHA)
  std <- results(dds, name = coef_name, alpha = ALPHA)   # standard test: used for ranking only
  out <- data.table(ensembl = rownames(counts), base_mean = std$baseMean,
                    lfc_unpaired = std$log2FoldChange, lfc_se_unpaired = std$lfcSE,
                    wald_stat = std$stat, padj_standard = std$padj,
                    p_threshold_unpaired = thr$pvalue, padj_threshold_unpaired = thr$padj)
  if (shrink) {
    say("shrinking fold changes (plots and sorting only)")
    out[, lfc_shrunk := lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)$log2FoldChange]
  }

  # ---- Wilcoxon rank-sum test on DESeq2-normalized counts ----
  say("Wilcoxon rank-sum test")
  norm <- counts(dds, normalized = TRUE)
  w <- row_wilcoxon(norm, cond == "tumor")
  out[, `:=`(wilcox_p = w$wilcox_p, wilcox_padj = p.adjust(w$wilcox_p, method = "BH"))]
  rm(dds, norm); gc(verbose = FALSE)

  # ---- Paired model: matched patients only, each tumor against that patient's normal ----
  both <- samples[, .(n = uniqueN(condition)), by = patient][n == 2, patient]
  ps <- samples[patient %in% both]
  stopifnot(all(ps[, .N, by = .(patient, condition)]$N == 1))
  say("paired model: ", length(both), " matched patients")
  pcounts <- counts[, ps$sample]
  pcol <- data.frame(patient = factor(make.names(ps$patient)),   # "-" is not safe in design column names
                     condition = factor(ps$condition, levels = c("normal", "tumor")), row.names = ps$sample)
  pdds <- DESeqDataSetFromMatrix(pcounts, pcol, ~ patient + condition)
  pdds <- DESeq(pdds, quiet = TRUE, parallel = workers > 1, BPPARAM = bp)
  stopifnot(coef_name %in% resultsNames(pdds))
  pthr <- results(pdds, name = coef_name, lfcThreshold = LFC_THRESHOLD, altHypothesis = "greaterAbs", alpha = ALPHA)
  out[, `:=`(lfc_paired = pthr$log2FoldChange, lfc_se_paired = pthr$lfcSE,
             p_threshold_paired = pthr$pvalue, padj_threshold_paired = pthr$padj)]

  # ---- TCGA DEG: passes all three, same direction in both models ----
  sig <- function(p) !is.na(p) & p < ALPHA
  out[, pass_unpaired := sig(padj_threshold_unpaired)]
  out[, pass_paired := sig(padj_threshold_paired)]
  out[, pass_wilcoxon := sig(wilcox_padj)]
  out[, same_direction := sign(lfc_unpaired) == sign(lfc_paired)]
  out[, is_deg := pass_unpaired & pass_paired & pass_wilcoxon & same_direction]
  out[, direction := fifelse(lfc_unpaired > 0, "up", "down")]
  attr(out, "n_paired_patients") <- length(both)
  say("done: ", out[is_deg == TRUE, .N], " DEGs")
  out[]
}
