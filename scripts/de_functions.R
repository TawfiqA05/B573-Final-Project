# Shared functions for the TCGA differential expression analysis.
# Used by 06_de_tcga.R (all samples) and 10_classifier_fold_de.R (training samples
# of each cross-validation fold), so both run exactly the same tests.

suppressPackageStartupMessages({ library(DESeq2); library(data.table) })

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

# A formula remembers the environment it was written in. Inside a function that
# environment holds the whole count matrix, which would be saved along with every
# cached chunk. Pointing the formula at the global environment avoids that.
clean_formula <- function(f) { environment(f) <- globalenv(); f }

# DESeq2 on a large cohort, run over chunks of genes so it fits in memory.
#
# DESeq() on about 1,200 samples and 27,000 genes needs more than the 7 GB we had.
# DESeq2's steps are gene-by-gene except for three things estimated from all genes
# together: the size factors, the dispersion trend and the dispersion prior. So we
# do what DESeq2's own parallel mode does (DESeq2:::DESeqParallel, used by
# DESeq(parallel = TRUE)): size factors on everything, gene-wise dispersions per
# chunk, the trend and the prior on everything, then final dispersions, the Wald
# test and DESeq2's outlier refit per chunk. The difference from the parallel mode
# is the chunking: we use many small chunks and run only a few at a time, so memory
# stays low.
# tests/test_chunked_deseq.R checks that this gives the same results as DESeq().
#
# Two practical additions: the chunks can run on several cores (workers), and each
# finished chunk can be saved to a cache folder, so a run that is interrupted picks
# up where it stopped instead of starting over.
deseq_chunked <- function(dds, chunk_genes = 3000, cache = NULL, workers = 1, min_replicates_for_replace = 7) {
  dds <- estimateSizeFactors(dds)
  idx <- ceiling(seq_len(nrow(dds)) / chunk_genes)
  chunks <- unique(idx)

  # With several workers each chunk is written to a file and read back by the main
  # process, so a cache folder is always needed then (a temporary one if none is given).
  if (is.null(cache) && workers > 1) cache <- tempfile("deseq_chunks_")
  # The cache is only valid for exactly this data, design and chunking.
  if (!is.null(cache)) {
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    key <- list(samples = colnames(dds), genes = rownames(dds), design = deparse(design(dds)),
                chunk_genes = chunk_genes, column_sums = unname(colSums(counts(dds))))
    key_file <- file.path(cache, "key.rds")
    if (file.exists(key_file)) {
      if (!identical(readRDS(key_file), key)) stop("cache folder holds results for different data: ", cache)
    } else saveRDS(key, key_file)
  }
  # Run `fun` on every chunk, reusing saved chunks when a cache folder is given.
  per_chunk <- function(stage, fun) {
    chunk_file <- function(l) file.path(cache, sprintf("%s_chunk%03d.rds", stage, l))
    if (is.null(cache)) return(lapply(chunks, fun))
    todo <- chunks[!file.exists(chunk_file(chunks))]
    compute <- function(l) {
      f <- chunk_file(l)
      saveRDS(fun(l), paste0(f, ".tmp"), compress = FALSE); file.rename(paste0(f, ".tmp"), f)
      TRUE
    }
    done <- if (workers > 1) parallel::mclapply(todo, compute, mc.cores = workers, mc.preschedule = FALSE)
            else lapply(todo, compute)
    ok <- vapply(done, isTRUE, logical(1))
    if (!all(ok)) stop("chunk(s) failed in stage ", stage, ": ", paste(todo[!ok], collapse = ", "))
    lapply(chunks, function(l) readRDS(chunk_file(l)))
  }

  parts <- per_chunk("gene_dispersions", function(l) estimateDispersionsGeneEst(dds[idx == l, ], quiet = TRUE))
  dds <- do.call(rbind, parts); rm(parts); gc(verbose = FALSE)
  metadata(dds) <- metadata(dds)[unique(names(metadata(dds)))]
  dds <- estimateDispersionsFit(dds, fitType = "parametric", quiet = TRUE)
  prior_var <- estimateDispersionsPriorVar(dds)
  parts <- per_chunk("fit_and_test", function(l) {
    sub <- estimateDispersionsMAP(dds[idx == l, ], dispPriorVar = prior_var, quiet = TRUE)
    sub <- nbinomWaldTest(sub, betaPrior = FALSE, quiet = TRUE)
    # Same condition and same function DESeq() uses for its Cook's distance outlier
    # step (replace outlier counts where a group has enough replicates, then refit).
    if (any(DESeq2:::nOrMoreInCell(attr(sub, "modelMatrix"), min_replicates_for_replace))) {
      sub <- DESeq2:::refitWithoutOutliers(sub, test = "Wald", betaPrior = FALSE, quiet = TRUE,
                                           minReplicatesForReplace = min_replicates_for_replace,
                                           modelMatrix = NULL)
    }
    sub
  })
  # DESeq2's outlier step leaves different assays behind depending on whether any
  # count was replaced: "replaceCounts" and "replaceCooks" if so, a leftover
  # "originalCounts" if not. When some chunks had replacements and others had none,
  # give the latter what a whole-matrix run would hold for those genes (unchanged
  # counts and Cook's distances) so all chunks have the same assays and can be stacked.
  if (any(sapply(parts, function(x) "replaceCounts" %in% assayNames(x)))) {
    parts <- lapply(parts, function(x) {
      if (!"replaceCounts" %in% assayNames(x)) {
        assays(x, withDimnames = FALSE)[["replaceCounts"]] <- counts(x)
        assays(x, withDimnames = FALSE)[["replaceCooks"]] <- assays(x)[["cooks"]]
        assays(x)[["originalCounts"]] <- NULL
      }
      x
    })
  }
  stopifnot(length(unique(lapply(parts, assayNames))) == 1)
  dds <- do.call(rbind, parts); rm(parts); gc(verbose = FALSE)
  metadata(dds) <- metadata(dds)[unique(names(metadata(dds)))]
  metadata(dds)[["version"]] <- packageVersion("DESeq2")
  dds
}

# Runs the three tests of the proposal on a set of samples.
#   counts   integer matrix, genes x samples (raw counts, already gene-filtered)
#   samples  data.table with columns sample, patient, condition ("normal"/"tumor")
# Returns one row per gene. Reference level is normal, so a positive log2 fold
# change means higher in tumor.
#   workers  cores for the paired model. The unpaired model has five times as many
#            samples and needs much more memory per chunk, so it gets its own
#            setting (workers_unpaired), which we keep at 1 on a 7 GB machine.
run_tcga_de <- function(counts, samples, chunk_genes = 3000, shrink = FALSE, cache = NULL, workers = 1,
                        workers_unpaired = 1, verbose = TRUE) {
  stopifnot(identical(colnames(counts), samples$sample))
  say <- function(...) if (verbose) message(format(Sys.time(), "%H:%M:%S "), ...)
  sub_cache <- function(name) if (is.null(cache)) NULL else file.path(cache, name)
  cond <- factor(samples$condition, levels = c("normal", "tumor"))
  coef_name <- "condition_tumor_vs_normal"

  # ---- Unpaired model: every tumor against every normal ----
  unpaired_file <- sub_cache("unpaired_table.rds")
  if (!is.null(unpaired_file) && file.exists(unpaired_file)) {
    say("unpaired model: using saved results")
    out <- copy(readRDS(unpaired_file))   # copy(): a table read from disk has no room for new columns
    stopifnot(identical(out$ensembl, rownames(counts)), identical(attr(out, "samples"), samples$sample))
  } else {
    say("unpaired model: ", ncol(counts), " samples (", sum(cond == "tumor"), " tumor, ", sum(cond == "normal"), " normal)")
    dds <- DESeqDataSetFromMatrix(counts, data.frame(condition = cond, row.names = samples$sample),
                                  clean_formula(~ condition))
    dds <- deseq_chunked(dds, chunk_genes, cache = sub_cache("unpaired"), workers = workers_unpaired)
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
    w <- row_wilcoxon(counts(dds, normalized = TRUE), cond == "tumor")
    out[, `:=`(wilcox_p = w$wilcox_p, wilcox_padj = p.adjust(w$wilcox_p, method = "BH"))]
    attr(out, "samples") <- samples$sample
    if (!is.null(unpaired_file)) saveRDS(out, unpaired_file)
    rm(dds); gc(verbose = FALSE)
  }

  # ---- Paired model: matched patients only, each tumor against that patient's normal ----
  both <- samples[, .(n = uniqueN(condition)), by = patient][n == 2, patient]
  ps <- samples[patient %in% both]
  stopifnot(all(ps[, .N, by = .(patient, condition)]$N == 1))
  say("paired model: ", length(both), " matched patients")
  pcounts <- counts[, ps$sample]
  pcol <- data.frame(patient = factor(make.names(ps$patient)),   # "-" is not safe in design column names
                     condition = factor(ps$condition, levels = c("normal", "tumor")), row.names = ps$sample)
  pdds <- DESeqDataSetFromMatrix(pcounts, pcol, clean_formula(~ patient + condition))
  pdds <- deseq_chunked(pdds, chunk_genes = min(chunk_genes, 1000), cache = sub_cache("paired"), workers = workers)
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

# Stop if any held-out sample is in the data used to pick genes (used by script 10, tested in tests/test_leakage.R).
assert_no_leak <- function(train_samples, test_samples) {
  if (length(intersect(train_samples, test_samples)) > 0) stop("LEAK: test samples in the gene-selection data")
  invisible(TRUE)
}
