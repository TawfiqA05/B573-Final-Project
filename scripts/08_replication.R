#!/usr/bin/env Rscript
# 08. Cross-platform replication: do the TCGA DEGs hold up in GSE15852?
#
# Input:  results/tables/tcga_de_results.tsv.gz, gse15852_de_results.tsv
#         config/pau_ni_2010_genes.tsv        the 33 genes reported by the GSE15852 paper
#         config/positive_control_genes.tsv
# Output: results/tables/replication_shared_genes.tsv   every gene tested on both platforms
#         results/tables/consensus_degs.tsv
#         results/tables/pau_ni_2010_overlap.tsv
#         results/tables/positive_controls_genes.tsv
#         results/numbers/08_replication.json
#
# Rules (from the proposal):
#   shared gene    = Entrez ID tested in both datasets
#   consensus DEG  = TCGA DEG, adjusted p < 0.05 in GSE15852, same direction there
#   replicated     = at least half of the shared TCGA DEGs are consensus DEGs, and
#                    Spearman rho >= 0.5, and both tests have p < 0.05

suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(org.Hs.eg.db); library(AnnotationDbi) })
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tabs <- file.path(root, "results", "tables"); cfg <- file.path(root, "config")
ALPHA <- 0.05

tcga <- fread(cmd = paste("zcat", shQuote(file.path(tabs, "tcga_de_results.tsv.gz"))))
gse  <- fread(file.path(tabs, "gse15852_de_results.tsv"))
tcga[, entrez := as.character(entrez)]; gse[, entrez := as.character(entrez)]

# ---- genes measured on both platforms ----
tcga_e <- tcga[!is.na(entrez) & entrez != ""]
stopifnot(!anyDuplicated(tcga_e$entrez), !anyDuplicated(gse$entrez))
m <- merge(tcga_e[, .(entrez, ensembl, gene_name, tcga_deg = is_deg, tcga_direction = direction,
                      tcga_lfc = lfc_unpaired, tcga_lfc_paired = lfc_paired, tcga_lfc_shrunk = lfc_shrunk,
                      tcga_wald = wald_stat, tcga_padj_standard = padj_standard)],
           gse[, .(entrez, gse_symbol = symbol, gse_lfc = lfc, gse_padj = padj)], by = "entrez")
m[, gse_same_sign := sign(gse_lfc) == sign(tcga_lfc)]
m[, gse_sig_same_sign := gse_padj < ALPHA & gse_same_sign]
m[, consensus := tcga_deg & gse_sig_same_sign]
setorder(m, -consensus, -tcga_deg, gse_padj)
fwrite(m, file.path(tabs, "replication_shared_genes.tsv"), sep = "\t")
fwrite(m[consensus == TRUE], file.path(tabs, "consensus_degs.tsv"), sep = "\t")

# ---- Spearman correlation of log2 fold changes across all shared genes ----
sp  <- suppressWarnings(cor.test(m$tcga_lfc, m$gse_lfc, method = "spearman", exact = FALSE))
sp2 <- suppressWarnings(cor.test(m$tcga_lfc_paired, m$gse_lfc, method = "spearman", exact = FALSE))

# ---- Fisher's exact test: is the overlap larger than chance? ----
# 2 x 2 table over every shared gene: TCGA DEG or not, by significant in GSE15852
# with the same sign as in TCGA or not. One-sided, as stated in deviations.md (C4).
tab <- table(tcga_deg = factor(m$tcga_deg, c(TRUE, FALSE)), gse = factor(m$gse_sig_same_sign, c(TRUE, FALSE)))
fi <- fisher.test(tab, alternative = "greater")

n_shared_deg <- m[tcga_deg == TRUE, .N]; n_cons <- m[consensus == TRUE, .N]
frac <- n_cons / n_shared_deg
replicated <- frac >= 0.5 && unname(sp$estimate) >= 0.5 && sp$p.value < ALPHA && fi$p.value < ALPHA

# ---- the 33 genes of the GSE15852 paper ----
# Symbols are copied from the paper. They are matched to Entrez IDs with org.Hs.eg.db:
# first as current symbols, then as aliases (the paper is from 2010 and some names changed).
paper <- fread(file.path(cfg, "pau_ni_2010_genes.tsv"))
sym2e <- function(keys, keytype) {
  r <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = keys, keytype = keytype, columns = "ENTREZID"))
  r <- as.data.table(r)[!is.na(ENTREZID)]; setnames(r, c("key", "entrez")); r
}
by_symbol <- sym2e(paper$symbol_in_paper, "SYMBOL")
paper[, entrez := by_symbol$entrez[match(symbol_in_paper, by_symbol$key)]]
paper[, matched_by := ifelse(is.na(entrez), NA_character_, "symbol")]
need <- paper[is.na(entrez), symbol_in_paper]
if (length(need)) {
  by_alias <- sym2e(need, "ALIAS")
  one <- by_alias[, .N, by = key][N == 1, key]      # an alias pointing at several genes is not used
  paper[symbol_in_paper %in% one, `:=`(entrez = by_alias$entrez[match(symbol_in_paper, by_alias$key)], matched_by = "alias")]
}
paper <- merge(paper, m[, .(entrez, current_symbol = gene_name, tcga_deg, tcga_lfc, gse_lfc, gse_padj, consensus)],
               by = "entrez", all.x = TRUE, sort = FALSE)
paper[, in_tcga_tested := entrez %in% tcga_e$entrez]
paper[, same_direction_as_paper_gse := sign(gse_lfc) == ifelse(direction_in_paper == "up", 1, -1)]
paper[, same_direction_as_paper_tcga := sign(tcga_lfc) == ifelse(direction_in_paper == "up", 1, -1)]
fwrite(paper, file.path(tabs, "pau_ni_2010_overlap.tsv"), sep = "\t")

# ---- positive control genes ----
pc <- fread(file.path(cfg, "positive_control_genes.tsv"))
pc <- merge(pc, tcga[, .(symbol = gene_name, entrez, tcga_lfc = lfc_unpaired, tcga_padj_standard = padj_standard, tcga_deg = is_deg)],
            by = "symbol", all.x = TRUE, sort = FALSE)
pc <- merge(pc, gse[, .(entrez, gse_lfc = lfc, gse_padj = padj)], by = "entrez", all.x = TRUE, sort = FALSE)
want <- ifelse(pc$expected_in_tumor == "up", 1, -1)
pc[, tcga_as_expected := sign(tcga_lfc) == want & tcga_padj_standard < ALPHA]
pc[, gse_as_expected := sign(gse_lfc) == want & gse_padj < ALPHA]
pc[, pass := tcga_as_expected & gse_as_expected]
fwrite(pc, file.path(tabs, "positive_controls_genes.tsv"), sep = "\t")

numbers <- list(
  "rep.shared_genes" = nrow(m),
  "rep.tcga_degs_total" = tcga[is_deg == TRUE, .N],
  "rep.tcga_degs_shared" = n_shared_deg,
  "rep.tcga_degs_shared_up" = m[tcga_deg == TRUE & tcga_direction == "up", .N],
  "rep.tcga_degs_shared_down" = m[tcga_deg == TRUE & tcga_direction == "down", .N],
  "rep.tcga_degs_not_on_array" = tcga[is_deg == TRUE, .N] - n_shared_deg,
  "rep.consensus_degs" = n_cons,
  "rep.consensus_up" = m[consensus == TRUE & tcga_direction == "up", .N],
  "rep.consensus_down" = m[consensus == TRUE & tcga_direction == "down", .N],
  "rep.consensus_fraction_pct" = round(100 * frac, 1),
  "rep.consensus_fraction_up_pct" = round(100 * m[tcga_deg == TRUE & tcga_direction == "up", mean(consensus)], 1),
  "rep.consensus_fraction_down_pct" = round(100 * m[tcga_deg == TRUE & tcga_direction == "down", mean(consensus)], 1),
  "rep.shared_degs_same_sign_pct" = round(100 * m[tcga_deg == TRUE, mean(gse_same_sign)], 1),
  "rep.shared_degs_same_sign_up_pct" = round(100 * m[tcga_deg == TRUE & tcga_direction == "up", mean(gse_same_sign)], 1),
  "rep.shared_degs_same_sign_down_pct" = round(100 * m[tcga_deg == TRUE & tcga_direction == "down", mean(gse_same_sign)], 1),
  # how large the fold changes are on each platform (the array compresses them)
  "rep.tcga_abs_lfc_median" = round(median(abs(m$tcga_lfc)), 2),
  "rep.tcga_abs_lfc_p99" = round(unname(quantile(abs(m$tcga_lfc), 0.99)), 2),
  "rep.gse_abs_lfc_median" = round(median(abs(m$gse_lfc)), 2),
  "rep.gse_abs_lfc_p99" = round(unname(quantile(abs(m$gse_lfc), 0.99)), 2),
  "rep.gse_significant_shared" = m[gse_padj < ALPHA, .N],
  "rep.spearman_rho_gse_significant_only" = round(m[gse_padj < ALPHA, cor(tcga_lfc, gse_lfc, method = "spearman")], 3),
  "rep.shared_degs_sig_opposite_sign" = m[tcga_deg == TRUE & gse_padj < ALPHA & !gse_same_sign, .N],
  "rep.spearman_rho" = round(unname(sp$estimate), 3), "rep.spearman_p" = signif(sp$p.value, 3),
  "rep.spearman_rho_paired_model" = round(unname(sp2$estimate), 3),
  "rep.spearman_rho_degs_only" = round(m[tcga_deg == TRUE, cor(tcga_lfc, gse_lfc, method = "spearman")], 3),
  "rep.fisher_a_deg_and_replicated" = tab[1, 1], "rep.fisher_b_deg_not_replicated" = tab[1, 2],
  "rep.fisher_c_notdeg_and_gse_sig_same_sign" = tab[2, 1], "rep.fisher_d_neither" = tab[2, 2],
  "rep.fisher_odds_ratio" = round(unname(fi$estimate), 2), "rep.fisher_p" = signif(fi$p.value, 3),
  "rep.rule_min_fraction_pct" = 50, "rep.rule_min_rho" = 0.5,
  "rep.replicated" = replicated,
  "rep.paper_genes" = nrow(paper),
  "rep.paper_genes_mapped" = paper[!is.na(entrez), .N],
  "rep.paper_genes_mapped_by_alias" = paper[matched_by == "alias", .N],
  "rep.paper_genes_on_both_platforms" = paper[!is.na(gse_lfc), .N],
  "rep.paper_genes_same_direction_in_our_gse" = paper[same_direction_as_paper_gse == TRUE, .N],
  "rep.paper_genes_sig_in_our_gse" = paper[!is.na(gse_padj) & gse_padj < ALPHA & same_direction_as_paper_gse, .N],
  "rep.paper_genes_same_direction_in_tcga" = paper[same_direction_as_paper_tcga == TRUE, .N],
  "rep.paper_genes_tcga_deg" = paper[tcga_deg == TRUE, .N],
  "rep.paper_genes_in_consensus" = paper[consensus == TRUE, .N],
  "controls.genes_total" = nrow(pc), "controls.genes_pass" = pc[pass == TRUE, .N]
)
write_json(numbers, file.path(root, "results", "numbers", "08_replication.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
str(numbers); print(tab); print(pc[, .(symbol, tcga_lfc = round(tcga_lfc, 2), tcga_deg, gse_lfc = round(gse_lfc, 2), pass)])
print(paper[, .(symbol_in_paper, direction_in_paper, matched_by, tcga_deg, consensus)])
