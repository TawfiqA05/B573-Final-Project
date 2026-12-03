#!/usr/bin/env Rscript
# Checks on the classifier's train/test separation.
#  1. assert_no_leak() must stop when a held-out sample is in the training list (control test).
#  2. In the saved folds, no patient has samples on both sides of any split.
#  3. Each fold's saved DE result was fit on exactly the samples outside that fold.
# Prints LEAKAGE_CHECKS_OK when all pass. Needs scripts 10's outputs in data/processed.

script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
root <- normalizePath(file.path(script_dir, ".."))
source(file.path(root, "scripts", "de_functions.R"))
proc <- file.path(root, "data", "processed")

# 1. control: overlapping input must fail, clean input must pass
failed <- tryCatch({ assert_no_leak(c("s1", "s2", "s3"), c("s3", "s4")); FALSE }, error = function(e) grepl("LEAK", conditionMessage(e)))
stopifnot("assert_no_leak did not stop on overlapping input" = failed)
stopifnot(isTRUE(assert_no_leak(c("s1", "s2"), c("s3", "s4"))))
cat("control test: overlapping input stopped with LEAK, clean input passed\n")

folds <- fread(file.path(proc, "cv_folds.tsv"))
for (k in sort(unique(folds$fold))) {
  train <- folds[fold != k]; test <- folds[fold == k]
  # 2. patients
  shared <- intersect(train$patient, test$patient)
  stopifnot("a patient is on both sides of a split" = length(shared) == 0)
  # 3. what the fold model was actually fit on
  res <- readRDS(file.path(proc, "cv", sprintf("fold%d_de.rds", k)))
  fit_on <- attr(res, "train_samples")
  stopifnot(setequal(fit_on, train$sample), length(intersect(fit_on, test$sample)) == 0)
  cat(sprintf("fold %d: %d training samples, %d held out, 0 shared patients, model fit on the training samples only\n",
              k, nrow(train), nrow(test)))
}
cat("LEAKAGE_CHECKS_OK\n")
