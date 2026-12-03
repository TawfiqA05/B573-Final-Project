#!/usr/bin/env Rscript
# Check that deseq_chunked() in scripts/de_functions.R gives the same answer as a
# plain DESeq() call. Run on a subset small enough for DESeq() to fit in memory:
# all normal samples, 288 tumors, 4,005 genes, in chunks of 1,000 genes.
# Both the unpaired design and the paired design are checked.
#
# Usage: Rscript tests/test_chunked_deseq.R     (prints CHUNKED_EQUALS_DESEQ on success)

script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
root <- normalizePath(file.path(script_dir, ".."))
source(file.path(root, "scripts", "de_functions.R"))
counts <- readRDS(file.path(root, "data", "processed", "tcga_counts_filtered.rds"))
s <- fread(file.path(root, "data", "processed", "tcga_samples.tsv"))[, .(sample, patient, condition, paired)]
set.seed(42)
keep <- s[condition == "normal" | sample %in% sample(s[condition == "tumor", sample], 288)]
genes <- sort(sample(nrow(counts), 4005))   # 4,005 so the last chunk is tiny and has no replaced outliers

compare <- function(a, b, label) {
  for (args in list(list(), list(lfcThreshold = 1, altHypothesis = "greaterAbs"))) {
    ra <- do.call(results, c(list(a, name = "condition_tumor_vs_normal", alpha = 0.05), args))
    rb <- do.call(results, c(list(b, name = "condition_tumor_vs_normal", alpha = 0.05), args))
    for (col in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")) {
      ok <- isTRUE(all.equal(ra[[col]], rb[[col]], tolerance = 1e-8))
      if (!ok) stop(label, ": column ", col, " differs: ", paste(all.equal(ra[[col]], rb[[col]]), collapse = "; "))
    }
  }
  stopifnot(isTRUE(all.equal(dispersions(a), dispersions(b), tolerance = 1e-8)))
  # shrunken fold changes (used for plots) must agree too
  sa <- lfcShrink(a, coef = "condition_tumor_vs_normal", type = "apeglm", quiet = TRUE)$log2FoldChange
  sb <- lfcShrink(b, coef = "condition_tumor_vs_normal", type = "apeglm", quiet = TRUE)$log2FoldChange
  if (!isTRUE(all.equal(sa, sb, tolerance = 1e-6))) stop(label, ": shrunken fold changes differ")
  cat(label, ": identical results for", nrow(a), "genes x", ncol(a), "samples;",
      sum(mcols(a)$replace, na.rm = TRUE), "genes had outlier counts replaced\n")
}

# unpaired
cond <- factor(keep$condition, levels = c("normal", "tumor"))
dds <- DESeqDataSetFromMatrix(counts[genes, keep$sample], data.frame(condition = cond, row.names = keep$sample), ~ condition)
compare(DESeq(dds, quiet = TRUE), deseq_chunked(dds, chunk_genes = 1000), "unpaired")
# the same with two workers and a cache folder, run twice: fresh, then resumed from the cache
tmp <- tempfile("deseq_cache_")
compare(DESeq(dds, quiet = TRUE), deseq_chunked(dds, chunk_genes = 1000, cache = tmp, workers = 2), "unpaired, 2 workers, cache")
compare(DESeq(dds, quiet = TRUE), deseq_chunked(dds, chunk_genes = 1000, cache = tmp, workers = 2), "unpaired, resumed from cache")

# paired
ps <- keep[patient %in% keep[, .N, by = patient][N == 2, patient]]
pcol <- data.frame(patient = factor(make.names(ps$patient)), condition = factor(ps$condition, levels = c("normal", "tumor")),
                   row.names = ps$sample)
pdds <- DESeqDataSetFromMatrix(counts[genes, ps$sample], pcol, ~ patient + condition)
compare(DESeq(pdds, quiet = TRUE), deseq_chunked(pdds, chunk_genes = 1000), "paired")
cat("CHUNKED_EQUALS_DESEQ\n")
