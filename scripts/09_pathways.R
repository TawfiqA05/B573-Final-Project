#!/usr/bin/env Rscript
# 09. Pathway analysis.
#   a) Over-representation analysis (ORA) with clusterProfiler on the up and down
#      consensus genes: GO biological process and KEGG. Background = genes tested on
#      both platforms, not the whole genome.
#   b) Gene set enrichment analysis (GSEA) on every tested TCGA gene, ranked by the
#      standard-test Wald statistic of the unpaired DESeq2 model, against the 50
#      MSigDB Hallmark gene sets.
#
# Input:  results/tables/replication_shared_genes.tsv, tcga_de_results.tsv.gz
#         data/raw/reference/msigdb.2026.1.zip      (msigdbr's own data file)
#         data/raw/reference/kegg_hsa_pathways.json (KEGG pathway lists, see deviations.md D3)
#         config/positive_control_gene_sets.tsv
# Output: results/tables/ora_go_bp.tsv, ora_kegg.tsv, gsea_hallmark.tsv,
#         positive_controls_gene_sets.tsv, results/numbers/09_pathways.json

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(msigdbr); library(data.table)
  library(jsonlite); library(BiocParallel)
})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tabs <- file.path(root, "results", "tables"); ref <- file.path(root, "data", "raw", "reference")
ALPHA <- 0.05
SEED <- 20261202
set.seed(SEED)

# msigdbr downloads its gene-set file on first use. On a machine without internet
# access we put the same file (checked against msigdbr's own md5) into its cache.
cache <- tools::R_user_dir("msigdbr", "cache"); zip <- file.path(ref, "msigdb.2026.1.zip")
if (!file.exists(file.path(cache, basename(zip))) && file.exists(zip)) {
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  file.copy(zip, cache); unzip(zip, exdir = cache)
}

shared <- fread(file.path(tabs, "replication_shared_genes.tsv"))
shared[, entrez := as.character(entrez)]
universe <- shared$entrez
up   <- shared[consensus == TRUE & tcga_direction == "up", entrez]
down <- shared[consensus == TRUE & tcga_direction == "down", entrez]

# ---------------- ORA ----------------
kegg <- fromJSON(file.path(ref, "kegg_hsa_pathways.json"))
link <- fread(text = kegg$link_pathway_hsa, header = FALSE, col.names = c("gene", "pathway"))
link[, `:=`(gene = sub("^hsa:", "", gene), pathway = sub("^path:", "", pathway))]   # KEGG human gene IDs are Entrez IDs
pname <- fread(text = kegg$list_pathway_hsa, header = FALSE, sep = "\t", col.names = c("pathway", "name"))
pname[, name := sub(" - Homo sapiens \\(human\\)$", "", name)]

ora <- function(genes, label) {
  go <- enrichGO(genes, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP", universe = universe,
                 pAdjustMethod = "BH", pvalueCutoff = ALPHA, qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500,
                 readable = TRUE)
  kg <- enricher(genes, universe = universe, TERM2GENE = link[, .(pathway, gene)], TERM2NAME = pname,
                 pAdjustMethod = "BH", pvalueCutoff = ALPHA, qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500)
  f <- function(x) { d <- as.data.table(as.data.frame(x)); if (nrow(d)) d[, direction := label]; d }
  list(go = f(go), kegg = f(kg))
}
o_up <- ora(up, "up"); o_down <- ora(down, "down")
go <- rbind(o_up$go, o_down$go, fill = TRUE); kg <- rbind(o_up$kegg, o_down$kegg, fill = TRUE)
fwrite(go, file.path(tabs, "ora_go_bp.tsv"), sep = "\t")
fwrite(kg, file.path(tabs, "ora_kegg.tsv"), sep = "\t")

# ---------------- GSEA ----------------
tcga <- fread(cmd = paste("zcat", shQuote(file.path(tabs, "tcga_de_results.tsv.gz"))))
n_na <- tcga[is.na(wald_stat), .N]
rank_dt <- tcga[!is.na(wald_stat)]
ranks <- sort(setNames(rank_dt$wald_stat, rank_dt$ensembl), decreasing = TRUE)   # high = up in tumor
h <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))
stopifnot(uniqueN(h$gs_name) == 50)
t2g <- unique(h[ensembl_gene %in% names(ranks), .(gs_name, ensembl_gene)])
gs <- GSEA(ranks, TERM2GENE = t2g, pvalueCutoff = 1, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500,
           eps = 0, seed = TRUE, by = "fgsea", verbose = FALSE, BPPARAM = SerialParam())
gsea <- as.data.table(as.data.frame(gs))[, .(gene_set = ID, set_size = setSize, es = enrichmentScore, nes = NES,
                                             p = pvalue, padj = p.adjust, leading_edge, core_enrichment)]
gsea[, direction := fifelse(nes > 0, "up", "down")]
gsea[, significant := padj < ALPHA]
setorder(gsea, -nes)
fwrite(gsea, file.path(tabs, "gsea_hallmark.tsv"), sep = "\t")

# ---------------- positive control gene sets ----------------
pc <- fread(file.path(root, "config", "positive_control_gene_sets.tsv"))
pc <- merge(pc, gsea[, .(gene_set, nes, padj)], by = "gene_set", all.x = TRUE, sort = FALSE)
pc[, pass := !is.na(nes) & sign(nes) == ifelse(expected_in_tumor == "up", 1, -1) & padj < ALPHA]
fwrite(pc, file.path(tabs, "positive_controls_gene_sets.tsv"), sep = "\t")

top_term <- function(d, dir) if (nrow(d) && d[direction == dir, .N]) d[direction == dir][order(p.adjust)][1, Description] else NA
nes_of <- function(s) round(gsea[gene_set == s, nes], 2)
numbers <- list(
  "path.universe_genes" = length(universe), "path.consensus_up_genes" = length(up), "path.consensus_down_genes" = length(down),
  "path.go_bp_terms_up" = if (nrow(go)) go[direction == "up", .N] else 0L,
  "path.go_bp_terms_down" = if (nrow(go)) go[direction == "down", .N] else 0L,
  "path.go_bp_top_up" = top_term(go, "up"), "path.go_bp_top_down" = top_term(go, "down"),
  "path.kegg_pathways_tested_source_date" = substr(kegg$fetched_at, 1, 10),
  "path.kegg_terms_up" = if (nrow(kg)) kg[direction == "up", .N] else 0L,
  "path.kegg_terms_down" = if (nrow(kg)) kg[direction == "down", .N] else 0L,
  "path.kegg_top_up" = top_term(kg, "up"), "path.kegg_top_down" = top_term(kg, "down"),
  "path.msigdb_version" = unique(h$db_version),
  "path.gsea_genes_ranked" = length(ranks), "path.gsea_genes_without_statistic" = n_na,
  "path.gsea_sets_tested" = nrow(gsea),
  "path.gsea_sets_significant" = gsea[significant == TRUE, .N],
  "path.gsea_sets_up" = gsea[significant == TRUE & direction == "up", .N],
  "path.gsea_sets_down" = gsea[significant == TRUE & direction == "down", .N],
  "path.gsea_top_up" = gsea[1, gene_set], "path.gsea_top_up_nes" = round(gsea[1, nes], 2),
  "path.gsea_top_down" = gsea[.N, gene_set], "path.gsea_top_down_nes" = round(gsea[.N, nes], 2),
  "path.gsea_e2f_targets_nes" = nes_of("HALLMARK_E2F_TARGETS"),
  "path.gsea_e2f_targets_padj" = signif(gsea[gene_set == "HALLMARK_E2F_TARGETS", padj], 3),
  "path.gsea_g2m_checkpoint_nes" = nes_of("HALLMARK_G2M_CHECKPOINT"),
  "path.gsea_g2m_checkpoint_padj" = signif(gsea[gene_set == "HALLMARK_G2M_CHECKPOINT", padj], 3),
  "path.gsea_adipogenesis_nes" = nes_of("HALLMARK_ADIPOGENESIS"),
  "path.gsea_adipogenesis_padj" = signif(gsea[gene_set == "HALLMARK_ADIPOGENESIS", padj], 3),
  "controls.gene_sets_total" = nrow(pc), "controls.gene_sets_pass" = pc[pass == TRUE, .N],
  "path.seed" = SEED
)
write_json(numbers, file.path(root, "results", "numbers", "09_pathways.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
str(numbers); print(pc); print(gsea[, .(gene_set, nes = round(nes, 2), padj = signif(padj, 2))][c(1:6, (.N - 5):.N)])
