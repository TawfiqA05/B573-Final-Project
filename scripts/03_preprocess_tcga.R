#!/usr/bin/env Rscript
# 03. Preprocess TCGA-BRCA counts.
#
# Input:  data/processed/tcga_counts.tsv.gz, tcga_genes.tsv, tcga_samples.tsv (from script 02)
# Output: data/processed/tcga_counts_filtered.rds   raw counts after gene filtering (genes x samples)
#         data/processed/tcga_gene_annotation.tsv   Ensembl ID, symbol, gene type, Entrez ID, kept or why dropped
#         data/processed/tcga_vst.rds               VST values, used only for PCA and heatmaps
#         results/numbers/03_preprocess_tcga.json
#
# Raw counts go to DESeq2 untouched. The only things done here are ID clean-up,
# the Entrez mapping needed later for cross-platform matching, and removing
# genes with almost no reads.

suppressPackageStartupMessages({
  library(data.table); library(edgeR); library(DESeq2)
  library(org.Hs.eg.db); library(AnnotationDbi); library(jsonlite)
})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
proc <- file.path(root, "data", "processed")

samples <- fread(file.path(proc, "tcga_samples.tsv"))
genes   <- fread(file.path(proc, "tcga_genes.tsv"))
counts  <- fread(cmd = paste("zcat", shQuote(file.path(proc, "tcga_counts.tsv.gz"))))
stopifnot(identical(counts$gene_id, genes$gene_id), identical(names(counts)[-1], samples$sample))
mat <- as.matrix(counts[, -1]); storage.mode(mat) <- "integer"
rownames(mat) <- counts$gene_id; rm(counts)

message("[03] counts read: ", nrow(mat), " genes x ", ncol(mat), " samples")
# --- 1. Ensembl IDs without version numbers -------------------------------------
# The _PAR_Y entries are Y-chromosome copies of pseudoautosomal genes. Without
# the version suffix they would collide with their X-linked IDs, so they go.
is_par_y <- grepl("_PAR_Y$", genes$gene_id)
genes[, ensembl := sub("\\.[0-9]+(_PAR_Y)?$", "", gene_id)]
genes[, status := ifelse(is_par_y, "dropped: PAR_Y copy", "kept")]
stopifnot(!anyDuplicated(genes$ensembl[!is_par_y]))

message("[03] mapping Ensembl to Entrez")
# --- 2. Entrez IDs from org.Hs.eg.db --------------------------------------------
map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = genes$ensembl[!is_par_y],
                                               keytype = "ENSEMBL", columns = "ENTREZID"))
map <- unique(as.data.table(map)[!is.na(ENTREZID)])
n_entrez <- map[, .(n = .N), by = ENSEMBL]   # rows are unique pairs, so .N counts Entrez IDs
one_to_one <- map[ENSEMBL %in% n_entrez[n == 1, ENSEMBL]]
genes[, entrez := one_to_one$ENTREZID[match(ensembl, one_to_one$ENSEMBL)]]
genes[is_par_y, entrez := NA]
n_multi_entrez <- n_entrez[n > 1, .N]   # ambiguous: treated as unmapped for Entrez steps

# Several Ensembl IDs can share one Entrez ID. Keep the one with the highest
# mean count (the same rule we use for array probes).
genes[, mean_count := rowMeans(mat)]
# Sort by Entrez ID, then by mean count (highest first); the first row per Entrez
# ID wins. The sort is stable, so on a tie (for example all zero) the ID that comes
# first in the GDC files is kept and exactly one survives.
cand <- genes[!is.na(entrez) & status == "kept", .(gene_id, entrez, mean_count)]
cand <- cand[order(entrez, -mean_count)]
best_ids <- cand[!duplicated(entrez), gene_id]
lower <- genes$status == "kept" & !is.na(genes$entrez) & !(genes$gene_id %in% best_ids)
n_dup_entrez_dropped <- sum(lower)
genes[lower, status := "dropped: another Ensembl ID with the same Entrez ID has a higher mean count"]

keep_ids <- genes[status == "kept", gene_id]
mat <- mat[keep_ids, ]
rownames(mat) <- genes[status == "kept", ensembl]
n_before_filter <- nrow(mat)

message("[03] filtering low-count genes")
# --- 3. Remove genes with almost no reads ---------------------------------------
condition <- factor(samples$condition, levels = c("normal", "tumor"))
keep_expr <- filterByExpr(DGEList(counts = mat, group = condition), group = condition)
genes[status == "kept" & !keep_expr[match(ensembl, rownames(mat))], status := "dropped: low counts (filterByExpr)"]
mat <- mat[keep_expr, ]
stopifnot(!anyDuplicated(rownames(mat)), identical(rownames(mat), genes[status == "kept", ensembl]))
ent <- genes[status == "kept" & !is.na(entrez), entrez]
stopifnot(!anyDuplicated(ent))

saveRDS(mat, file.path(proc, "tcga_counts_filtered.rds"))
fwrite(genes[, .(gene_id, ensembl, gene_name, gene_type, entrez, mean_count = round(mean_count, 2), status)],
       file.path(proc, "tcga_gene_annotation.tsv"), sep = "\t")

message("[03] variance stabilizing transformation")
# --- 4. VST for plots only -------------------------------------------------------
dds <- DESeqDataSetFromMatrix(mat, colData = data.frame(condition = condition, row.names = colnames(mat)),
                              design = ~ condition)
vsd <- vst(dds, blind = TRUE)
saveRDS(assay(vsd), file.path(proc, "tcga_vst.rds"))

kept <- genes[status == "kept"]
numbers <- list(
  "tcga.genes_in_files"              = nrow(genes),
  "tcga.genes_par_y_dropped"         = sum(is_par_y),
  "tcga.ensembl_with_one_entrez"     = n_entrez[n == 1, .N],
  "tcga.ensembl_with_several_entrez" = n_multi_entrez,
  "tcga.ensembl_without_entrez"      = sum(!is_par_y) - nrow(n_entrez),
  "tcga.ensembl_dropped_shared_entrez" = n_dup_entrez_dropped,
  "tcga.genes_before_expression_filter" = n_before_filter,
  "tcga.genes_dropped_low_counts"    = n_before_filter - nrow(mat),
  "tcga.genes_tested"                = nrow(mat),
  "tcga.genes_tested_with_entrez"    = length(ent),
  "tcga.genes_tested_protein_coding" = kept[gene_type == "protein_coding", .N],
  "tcga.genes_tested_lncRNA"         = kept[gene_type == "lncRNA", .N]
)
dir.create(file.path(root, "results", "numbers"), recursive = TRUE, showWarnings = FALSE)
write_json(numbers, file.path(root, "results", "numbers", "03_preprocess_tcga.json"), auto_unbox = TRUE, pretty = TRUE)
str(numbers)
cat("dim filtered:", dim(mat), "\n")
