#!/usr/bin/env Rscript
# 06. Differential expression in TCGA-BRCA: DESeq2 unpaired and paired, plus the
#     Wilcoxon check. The tests themselves are in de_functions.R.
#
# Input:  data/processed/tcga_counts_filtered.rds, tcga_samples.tsv, tcga_gene_annotation.tsv
# Output: results/tables/tcga_de_results.tsv.gz    every tested gene
#         results/tables/tcga_degs.tsv             the TCGA DEG list
#         results/numbers/06_de_tcga.json
#
# Usage: Rscript scripts/06_de_tcga.R [cores, default 2]
# The run can be interrupted and restarted: finished pieces are kept in
# data/processed/de_cache/ and reused.

args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 2L
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
root <- normalizePath(file.path(script_dir, ".."))
source(file.path(script_dir, "de_functions.R"))
suppressPackageStartupMessages(library(jsonlite))
proc <- file.path(root, "data", "processed"); tabs <- file.path(root, "results", "tables")
set.seed(20261202)   # apeglm shrinkage is deterministic, the seed is here for safety

counts  <- readRDS(file.path(proc, "tcga_counts_filtered.rds"))
samples <- fread(file.path(proc, "tcga_samples.tsv"))[, .(sample, patient, condition)]
annot   <- fread(file.path(proc, "tcga_gene_annotation.tsv"))[status == "kept"]
stopifnot(identical(colnames(counts), samples$sample), identical(rownames(counts), annot$ensembl))

# The fast Wilcoxon code must agree with stats::wilcox.test. Checked on 200 genes.
check <- {
  i <- seq(1, nrow(counts), length.out = 200)
  x <- log2(counts[i, ] + 1); tum <- samples$condition == "tumor"
  fast <- row_wilcoxon(x, tum)$wilcox_p
  slow <- apply(x, 1, function(v) suppressWarnings(wilcox.test(v[tum], v[!tum], exact = FALSE)$p.value))
  max(abs(log10(fast) - log10(slow)))
}
stopifnot(check < 1e-6)

t0 <- Sys.time()
res <- run_tcga_de(counts, samples, shrink = TRUE, workers = workers,
                   cache = file.path(proc, "de_cache", "full"))
minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

n_paired <- attr(res, "n_paired_patients")
saveRDS(res, file.path(proc, "tcga_de_raw.rds"))   # keep the model output before any reshaping

res <- merge(annot[, .(ensembl, gene_name, gene_type, entrez)], res, by = "ensembl", sort = FALSE)
# sorted by shrunken fold change so noisy low-count genes do not lead the table
res <- res[order(-is_deg, -abs(lfc_shrunk))]
fwrite(res, file.path(tabs, "tcga_de_results.tsv.gz"), sep = "\t")
fwrite(res[is_deg == TRUE], file.path(tabs, "tcga_degs.tsv"), sep = "\t")

sig_std <- !is.na(res$padj_standard) & res$padj_standard < ALPHA
numbers <- list(
  "de.alpha" = ALPHA, "de.lfc_threshold" = LFC_THRESHOLD,
  "de.tcga_genes_tested" = nrow(res),
  "de.tcga_unpaired_samples" = nrow(samples),
  "de.tcga_paired_patients" = n_paired,
  "de.tcga_pass_unpaired" = res[pass_unpaired == TRUE, .N],
  "de.tcga_pass_unpaired_up" = res[pass_unpaired == TRUE & direction == "up", .N],
  "de.tcga_pass_unpaired_down" = res[pass_unpaired == TRUE & direction == "down", .N],
  "de.tcga_pass_paired" = res[pass_paired == TRUE, .N],
  "de.tcga_pass_unpaired_and_paired" = res[pass_unpaired & pass_paired & same_direction, .N],
  "de.tcga_pass_wilcoxon" = res[pass_wilcoxon == TRUE, .N],
  "de.tcga_unpaired_and_paired_failing_wilcoxon" = res[pass_unpaired & pass_paired & same_direction & !pass_wilcoxon, .N],
  "de.tcga_degs" = res[is_deg == TRUE, .N],
  "de.tcga_degs_up" = res[is_deg == TRUE & direction == "up", .N],
  "de.tcga_degs_down" = res[is_deg == TRUE & direction == "down", .N],
  "de.tcga_degs_with_entrez" = res[is_deg == TRUE & !is.na(entrez), .N],
  "de.tcga_degs_protein_coding" = res[is_deg == TRUE & gene_type == "protein_coding", .N],
  # like-for-like comparison of the two methods: any difference at FDR 5%, no fold threshold
  "de.tcga_standard_deseq2_sig" = sum(sig_std),
  "de.tcga_standard_deseq2_and_wilcoxon" = sum(sig_std & res$pass_wilcoxon),
  "de.tcga_standard_deseq2_only" = sum(sig_std & !res$pass_wilcoxon),
  "de.tcga_wilcoxon_only" = sum(!sig_std & res$pass_wilcoxon),
  "de.tcga_wilcoxon_check_max_log10_p_difference" = signif(check, 2),
  # apeglm shrinkage works on the original counts, DESeq2's test on counts with outliers
  # replaced, so for a few genes with extreme outlier samples the two disagree on the sign
  "de.tcga_shrunk_sign_differs" = res[sign(lfc_shrunk) != sign(lfc_unpaired), .N],
  "de.tcga_shrunk_sign_differs_degs" = res[is_deg == TRUE & sign(lfc_shrunk) != sign(lfc_unpaired), .N]
)
write_json(numbers, file.path(root, "results", "numbers", "06_de_tcga.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
str(numbers); cat("minutes:", minutes, "\n")
