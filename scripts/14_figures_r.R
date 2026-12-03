#!/usr/bin/env Rscript
# 14. Figures drawn in R (ggplot2): the consensus-gene heatmap and the enrichment dot plots.
#
# Input:  results/tables/consensus_degs.tsv, gsea_hallmark.tsv, ora_go_bp.tsv, ora_kegg.tsv
#         data/processed/tcga_vst.rds, tcga_samples.tsv, gse15852_rma_genes.rds, gse15852_samples.tsv
# Output: results/figures/fig4_consensus_heatmap, fig5_enrichment_dotplot, figS3_ora_go_kegg
#         (each as a 300 dpi PNG and a PDF)
#
# Colors: blue to white to vermillion (Okabe-Ito blue and vermillion), which stays
# readable with the common forms of color blindness and in grayscale has white in the middle.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite) })
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
proc <- file.path(root, "data", "processed"); tabs <- file.path(root, "results", "tables")
figs <- file.path(root, "results", "figures"); dir.create(figs, recursive = TRUE, showWarnings = FALSE)
BLUE <- "#0072B2"; RED <- "#D55E00"
N_EACH <- 20   # genes shown per direction in the heatmap

save_fig <- function(p, name, width, height) {
  ggsave(file.path(figs, paste0(name, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(figs, paste0(name, ".pdf")), p, width = width, height = height, bg = "white")
  message("wrote ", name)
}
base <- theme_minimal(base_size = 15) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 16, face = "bold"),
                                               axis.text = element_text(color = "black"))

# ---------------- Figure 4: heatmap of consensus genes ----------------
cons <- fread(file.path(tabs, "consensus_degs.tsv"))
cons[, entrez := as.character(entrez)]
top <- rbind(cons[tcga_direction == "up"][order(-abs(tcga_wald))][seq_len(min(N_EACH, .N))],
             cons[tcga_direction == "down"][order(-abs(tcga_wald))][seq_len(min(N_EACH, .N))])
top[, label := factor(gene_name, levels = rev(gene_name))]

zscores <- function(x) { z <- (x - rowMeans(x)) / apply(x, 1, sd); pmax(pmin(z, 2.5), -2.5) }   # clipped at +/- 2.5
long <- function(z, samples, id_col) {
  d <- as.data.table(as.table(z)); setnames(d, c("gene", "sample", "z"))
  d <- merge(d, samples[, .(sample = get(id_col), condition)], by = "sample")
  d
}
vst <- readRDS(file.path(proc, "tcga_vst.rds"))
ts <- fread(file.path(proc, "tcga_samples.tsv"))
zt <- zscores(vst[top$ensembl, ]); rownames(zt) <- top$gene_name; rm(vst)
gse <- readRDS(file.path(proc, "gse15852_rma_genes.rds"))
gs <- fread(file.path(proc, "gse15852_samples.tsv"))
zg <- zscores(gse[top$entrez, ]); rownames(zg) <- top$gene_name

heat <- function(z, samples, id_col, title) {
  d <- long(z, samples, id_col)
  # within tumor and within normal, order samples by their mean z-score of the "up" genes
  score <- colMeans(z[top[tcga_direction == "up", gene_name], , drop = FALSE])
  d[, sample := factor(sample, levels = names(sort(score)))]
  d[, gene := factor(gene, levels = levels(top$label))]
  d[, direction := factor(top$tcga_direction[match(gene, top$gene_name)], levels = c("up", "down"),
                          labels = c("Higher in tumor", "Lower in tumor"))]
  n <- samples[, .N, by = condition]
  d[, group := factor(condition, levels = c("normal", "tumor"),
                      labels = c(sprintf("Normal (n = %d)", n[condition == "normal", N]),
                                 sprintf("Tumor (n = %d)", n[condition == "tumor", N])))]
  ggplot(d, aes(sample, gene, fill = z)) + geom_raster() +
    # panels get equal width, so the 112 TCGA normals are as easy to see as the 1,082 tumors
    facet_grid(direction ~ group, scales = "free", space = "free_y") +
    scale_fill_gradient2(low = BLUE, mid = "white", high = RED, midpoint = 0, limits = c(-2.5, 2.5), name = "Row z-score") +
    labs(title = title, x = NULL, y = NULL) + base +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
          axis.text.y = element_text(size = 11), strip.text = element_text(size = 13, face = "bold"),
          strip.text.y = element_text(angle = 270), panel.spacing = unit(0.35, "lines"))
}
p4 <- heat(zt, ts, "sample", "TCGA-BRCA (RNA-seq)") + heat(zg, gs, "gsm", "GSE15852 (microarray)") +
  plot_layout(guides = "collect", widths = c(1.35, 1)) +
  plot_annotation(title = sprintf("The %d consensus genes with the strongest TCGA signal in each direction", N_EACH),
                  theme = theme(plot.title = element_text(size = 17, face = "bold"))) &
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"))
save_fig(p4, "fig4_consensus_heatmap", 10.5, 8.5)

# ---------------- Figure 5: Hallmark GSEA ----------------
gsea <- fread(file.path(tabs, "gsea_hallmark.tsv"))
pretty <- function(x) {
  x <- tolower(gsub("_", " ", sub("^HALLMARK_", "", x)))
  # abbreviations and gene names stay in capitals
  for (w in c("e2f", "g2m", "myc", "mtorc1", "dna", "tnfa", "nfkb", "uv", "kras", "il2", "stat5", "il6", "jak",
              "stat3", "tgf", "pi3k", "akt", "mtor", "p53", "dn", "up", "v1", "v2"))
    x <- gsub(paste0("\\b", w, "\\b"), toupper(w), x)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}
sig <- gsea[significant == TRUE]
show <- rbind(sig[nes > 0][order(-nes)][seq_len(min(10, .N))], sig[nes < 0][order(nes)][seq_len(min(10, .N))])
show[, name := factor(pretty(gene_set), levels = pretty(gene_set)[order(nes)])]
p5 <- ggplot(show, aes(nes, name)) +
  geom_vline(xintercept = 0, color = "grey40") +
  geom_segment(aes(x = 0, xend = nes, yend = name), color = "grey70") +
  geom_point(aes(size = set_size, fill = nes > 0, shape = nes > 0), color = "black") +
  scale_fill_manual(values = c(`TRUE` = RED, `FALSE` = BLUE), labels = c(`TRUE` = "Higher in tumor", `FALSE` = "Lower in tumor"), name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 22), labels = c(`TRUE` = "Higher in tumor", `FALSE` = "Lower in tumor"), name = NULL) +
  scale_size_area(max_size = 9, name = "Genes in set") +
  labs(title = "Hallmark gene sets in TCGA-BRCA (GSEA)",
       subtitle = sprintf("%d of %d sets significant at FDR 5%%; the 10 strongest in each direction", nrow(sig), nrow(gsea)),
       x = "Normalized enrichment score (tumor vs normal)", y = NULL) + base +
  # Fix the order of the two legends. Without it ggplot2 can place them in either order from run to run.
  guides(fill = guide_legend(order = 1, override.aes = list(size = 5)), shape = guide_legend(order = 1),
         size = guide_legend(order = 2))
save_fig(p5, "fig5_enrichment_dotplot", 10.5, 7.5)

# ---------------- Figure S3: ORA of the consensus genes ----------------
ora_panel <- function(file, title, n = 8) {
  d <- fread(file.path(tabs, file))
  if (!nrow(d)) return(NULL)
  d <- d[, .SD[order(p.adjust)][seq_len(min(n, .N))], by = direction]
  d[, ratio := sapply(strsplit(GeneRatio, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))]
  d[, term := ifelse(nchar(Description) > 48, paste0(substr(Description, 1, 46), "..."), Description)]
  d[, term := factor(paste(term, direction), levels = paste(term, direction)[order(direction, ratio)])]
  d[, dir_label := factor(direction, levels = c("up", "down"), labels = c("Consensus genes higher in tumor", "Consensus genes lower in tumor"))]
  ggplot(d, aes(ratio, term)) + geom_point(aes(size = Count, fill = -log10(p.adjust)), shape = 21, color = "black") +
    facet_wrap(~ dir_label, ncol = 1, scales = "free_y") +
    scale_y_discrete(labels = function(x) sub(" (up|down)$", "", x)) +
    scale_fill_viridis_c(option = "viridis", name = "-log10 adj. p") + scale_size_area(max_size = 8, name = "Genes") +
    guides(size = guide_legend(order = 1), fill = guide_colorbar(order = 2)) +   # same legend order in both panels, every run
    labs(title = title, x = "Share of the consensus genes in the term", y = NULL) + base +
    theme(strip.text = element_text(size = 12.5, face = "bold"))
}
pg <- ora_panel("ora_go_bp.tsv", "GO biological process"); pk <- ora_panel("ora_kegg.tsv", "KEGG pathways")
pS3 <- (pg | pk) + plot_annotation(title = "Over-representation analysis of the consensus genes",
                                    subtitle = "Background: all genes tested on both platforms",
                                    theme = theme(plot.title = element_text(size = 17, face = "bold")))
save_fig(pS3, "figS3_ora_go_kegg", 17, 9)
