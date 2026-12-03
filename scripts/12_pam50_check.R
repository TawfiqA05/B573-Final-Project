#!/usr/bin/env Rscript
# 12. Optional check: do the consensus genes change the same way in each PAM50 subtype?
#
# PAM50 calls come from TCGAbiolinks::TCGAquery_subtype("brca") (the table TCGAbiolinks
# ships, from the TCGA pan-gynecologic and breast study, doi:10.1016/j.ccell.2018.03.014).
# One DESeq2 model with a six-level group (normal tissue plus the five subtypes),
# then each subtype against normal. Reference level is normal.
#
# Input:  data/processed/tcga_counts_filtered.rds, tcga_samples.tsv, results/tables/consensus_degs.tsv
# Output: results/tables/pam50_sample_counts.tsv, pam50_consensus_by_subtype.tsv, pam50_consensus_genes.tsv
#         results/numbers/12_pam50.json

script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
root <- normalizePath(file.path(script_dir, ".."))
source(file.path(script_dir, "de_functions.R"))
suppressPackageStartupMessages({ library(TCGAbiolinks); library(jsonlite) })
proc <- file.path(root, "data", "processed"); tabs <- file.path(root, "results", "tables")

counts  <- readRDS(file.path(proc, "tcga_counts_filtered.rds"))
samples <- fread(file.path(proc, "tcga_samples.tsv"))[, .(sample, patient, condition)]
cons    <- fread(file.path(tabs, "consensus_degs.tsv"))

sub <- as.data.table(suppressMessages(TCGAquery_subtype("brca")))[, .(patient, pam50 = BRCA_Subtype_PAM50)]
samples <- merge(samples, sub, by = "patient", all.x = TRUE, sort = FALSE)
samples[, group := fifelse(condition == "normal", "normal", pam50)]
n_no_call <- samples[condition == "tumor" & (is.na(group) | group == "NA"), .N]
use <- samples[!is.na(group) & group != "NA"]
levels_g <- c("normal", "LumA", "LumB", "Her2", "Basal", "Normal")
stopifnot(all(use$group %in% levels_g))
use[, group := factor(group, levels = levels_g, labels = c("normal", "LumA", "LumB", "Her2", "Basal", "NormalLike"))]
fwrite(use[, .N, by = group][order(group)], file.path(tabs, "pam50_sample_counts.tsv"), sep = "\t")

dds <- DESeqDataSetFromMatrix(counts[, use$sample], data.frame(group = use$group, row.names = use$sample),
                              clean_formula(~ group))
dds <- deseq_chunked(dds, cache = file.path(proc, "de_cache", "pam50"))

subtypes <- levels(use$group)[-1]
per_gene <- data.table(ensembl = cons$ensembl, gene_name = cons$gene_name, consensus_direction = cons$tcga_direction)
summary_rows <- list()
for (st in subtypes) {
  r <- results(dds, contrast = c("group", st, "normal"), alpha = ALPHA)
  i <- match(cons$ensembl, rownames(dds))
  lfc <- r$log2FoldChange[i]; padj <- r$padj[i]
  same <- sign(lfc) == ifelse(cons$tcga_direction == "up", 1, -1)
  per_gene[, paste0("lfc_", st) := round(lfc, 3)]
  per_gene[, paste0("same_direction_sig_", st) := same & !is.na(padj) & padj < ALPHA]
  summary_rows[[st]] <- data.table(subtype = st, tumors = use[group == st, .N], consensus_genes = nrow(cons),
                                   same_direction = sum(same), same_direction_pct = round(100 * mean(same), 1),
                                   same_direction_significant = sum(same & !is.na(padj) & padj < ALPHA),
                                   same_direction_significant_pct = round(100 * mean(same & !is.na(padj) & padj < ALPHA), 1))
}
summ <- rbindlist(summary_rows)
sig_cols <- grep("^same_direction_sig_", names(per_gene), value = TRUE)
per_gene[, n_subtypes_same_direction_significant := rowSums(.SD), .SDcols = sig_cols]
fwrite(summ, file.path(tabs, "pam50_consensus_by_subtype.tsv"), sep = "\t")
fwrite(per_gene, file.path(tabs, "pam50_consensus_genes.tsv"), sep = "\t")

numbers <- list(
  "pam50.tumors_with_call" = use[group != "normal", .N], "pam50.tumors_without_call" = n_no_call,
  "pam50.normals" = use[group == "normal", .N],
  "pam50.consensus_genes" = nrow(cons),
  "pam50.consensus_same_direction_significant_in_all_5" = per_gene[n_subtypes_same_direction_significant == 5, .N],
  "pam50.consensus_same_direction_significant_in_all_5_pct" =
    round(100 * per_gene[, mean(n_subtypes_same_direction_significant == 5)], 1),
  "pam50.consensus_same_direction_significant_in_4_tumor_subtypes" =
    per_gene[, sum(same_direction_sig_LumA & same_direction_sig_LumB & same_direction_sig_Her2 & same_direction_sig_Basal)]
)
for (k in seq_len(nrow(summ))) {
  numbers[[paste0("pam50.", summ$subtype[k], ".tumors")]] <- summ$tumors[k]
  numbers[[paste0("pam50.", summ$subtype[k], ".same_direction_significant_pct")]] <- summ$same_direction_significant_pct[k]
}
write_json(numbers, file.path(root, "results", "numbers", "12_pam50.json"), auto_unbox = TRUE, pretty = TRUE)
print(summ); str(numbers)
