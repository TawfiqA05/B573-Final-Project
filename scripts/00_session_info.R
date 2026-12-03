#!/usr/bin/env Rscript
# 00. Record the R session: versions of R and of every package the scripts load.
# Output: env/R_sessionInfo.txt
suppressPackageStartupMessages({
  library(data.table); library(jsonlite); library(matrixStats); library(edgeR); library(DESeq2); library(apeglm)
  library(limma); library(affy); library(affyio); library(GEOquery); library(TCGAbiolinks)
  library(org.Hs.eg.db); library(hgu133a.db); library(hgu133acdf); library(AnnotationDbi)
  library(clusterProfiler); library(msigdbr); library(ggplot2); library(patchwork); library(pheatmap)
})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
out <- file.path(root, "env", "R_sessionInfo.txt")
writeLines(capture.output(print(sessionInfo())), out)
cat("wrote", out, "\n")
