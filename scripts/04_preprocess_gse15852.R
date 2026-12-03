#!/usr/bin/env Rscript
# 04. Preprocess GSE15852 (Affymetrix U133A, 43 tumors with matched normal tissue).
#
# Input:  data/raw/geo/GSE15852_RAW.tar (or GSE15852_CEL_files.tar, the same 86
#         CEL files repacked without the CHP files), GSE15852_series_matrix.txt.gz
# Output: data/processed/gse15852_samples.tsv        GSM, condition, patient
#         data/processed/gse15852_rma_probes.rds     RMA log2 values, probe sets x samples
#         data/processed/gse15852_rma_genes.rds      one row per Entrez gene
#         data/processed/gse15852_probe_annotation.tsv
#         results/numbers/04_preprocess_gse15852.json

suppressPackageStartupMessages({
  library(affy); library(GEOquery); library(hgu133a.db); library(AnnotationDbi)
  library(data.table); library(jsonlite); library(tools)
})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
geo  <- file.path(root, "data", "raw", "geo")
proc <- file.path(root, "data", "processed")
dir.create(proc, recursive = TRUE, showWarnings = FALSE)

# --- 1. Sample labels from the series matrix -------------------------------------
# getGPL = FALSE: we map probes with hgu133a.db, not with the GEO platform table.
eset <- getGEO(filename = file.path(geo, "GSE15852_series_matrix.txt.gz"), getGPL = FALSE)
pd <- as.data.table(pData(eset))[, .(gsm = geo_accession, title, source = source_name_ch1, platform = platform_id)]
pd[, condition := fcase(source == "normal breast tissue", "normal",
                        source == "breast tumor tissue", "tumor")]
pd[, patient := sub("^.*(BC[0-9]+)[NT]$", "\\1", title)]
# the title (Normal ...N / Cancer ...T) must agree with the source field
stopifnot(!anyNA(pd$condition), all(grepl("^BC[0-9]+$", pd$patient)),
          all((grepl("^Normal", pd$title) & pd$condition == "normal") |
              (grepl("^Cancer", pd$title) & pd$condition == "tumor")),
          all(pd$platform == "GPL96"))
pairs <- dcast(pd, patient ~ condition, value.var = "gsm", fun.aggregate = length)
stopifnot(nrow(pd) == 86, nrow(pairs) == 43, all(pairs$normal == 1), all(pairs$tumor == 1))

# --- 2. CEL files -----------------------------------------------------------------
tarfile <- file.path(geo, "GSE15852_RAW.tar")
if (!file.exists(tarfile)) tarfile <- file.path(geo, "GSE15852_CEL_files.tar")
celdir <- file.path(proc, "gse15852_cel")
dir.create(celdir, showWarnings = FALSE)
untar(tarfile, exdir = celdir)
cels <- sort(list.files(celdir, pattern = "\\.CEL\\.gz$", full.names = TRUE))
stopifnot(length(cels) == 86, setequal(sub("\\.CEL\\.gz$", "", basename(cels)), pd$gsm))

# md5 of each CEL file against the list recorded when GSE15852_RAW.tar was unpacked
md5_file <- file.path(root, "data", "provenance", "GSE15852_CEL_md5.txt")
cel_md5_checked <- NA
if (file.exists(md5_file)) {
  rec <- fread(md5_file, header = FALSE, col.names = c("md5", "file"))
  got <- md5sum(cels)
  stopifnot(identical(unname(got[order(basename(names(got)))]), rec[order(file), md5]))
  cel_md5_checked <- length(got)
}

# --- 3. RMA -------------------------------------------------------------------------
# Background correction, quantile normalization, median polish, log2 scale.
raw <- ReadAffy(filenames = cels, compress = TRUE, cdfname = "hgu133acdf")
rma_eset <- rma(raw)
x <- exprs(rma_eset)
colnames(x) <- sub("\\.CEL\\.gz$", "", colnames(x))
x <- x[, pd$gsm]
n_probes_all <- nrow(x)

# --- 4. Probe sets to genes -----------------------------------------------------------
is_affx <- grepl("^AFFX", rownames(x))
ann <- as.data.table(suppressMessages(AnnotationDbi::select(
  hgu133a.db, keys = rownames(x)[!is_affx], keytype = "PROBEID", columns = c("ENTREZID", "SYMBOL"))))
pairs_pe <- unique(ann[!is.na(ENTREZID), .(PROBEID, ENTREZID)])
n_per <- pairs_pe[, .(n_entrez = .N), by = PROBEID]   # unique pairs, so .N counts Entrez IDs
first <- ann[!duplicated(PROBEID), .(PROBEID, entrez = ENTREZID, symbol = SYMBOL)]
per_probe <- merge(first, n_per, by = "PROBEID", all.x = TRUE, sort = FALSE)
per_probe[is.na(n_entrez), n_entrez := 0L]
probe <- data.table(probe = rownames(x), mean_expr = rowMeans(x))
probe <- merge(probe, per_probe, by.x = "probe", by.y = "PROBEID", all.x = TRUE, sort = FALSE)
probe[, status := fcase(grepl("^AFFX", probe), "dropped: AFFX control",
                        n_entrez == 0, "dropped: no Entrez ID",
                        n_entrez > 1, "dropped: maps to several Entrez IDs",
                        default = "candidate")]
# several probe sets for one gene: keep the one with the highest mean expression
cand <- probe[status == "candidate", .(probe, entrez, mean_expr)][order(entrez, -mean_expr)]
best_probes <- cand[!duplicated(entrez), probe]
probe[status == "candidate", status := ifelse(probe %in% best_probes, "kept",
                                              "dropped: another probe set for this gene has higher mean expression")]
probe[status != "kept" & n_entrez != 1, c("entrez", "symbol") := NA]

kept <- probe[status == "kept"]
gene_x <- x[kept$probe, ]
rownames(gene_x) <- kept$entrez
stopifnot(!anyDuplicated(rownames(gene_x)))

fwrite(pd[, .(gsm, title, condition, patient)], file.path(proc, "gse15852_samples.tsv"), sep = "\t")
saveRDS(x, file.path(proc, "gse15852_rma_probes.rds"))
saveRDS(gene_x, file.path(proc, "gse15852_rma_genes.rds"))
fwrite(probe[, .(probe, entrez, symbol, mean_expr = round(mean_expr, 3), status)],
       file.path(proc, "gse15852_probe_annotation.tsv"), sep = "\t")

numbers <- list(
  "gse.samples" = nrow(pd), "gse.tumor" = pd[condition == "tumor", .N],
  "gse.normal" = pd[condition == "normal", .N], "gse.pairs" = nrow(pairs),
  "gse.cel_files" = length(cels), "gse.cel_md5_checked" = cel_md5_checked,
  "gse.probe_sets" = n_probes_all, "gse.probe_sets_affx" = sum(is_affx),
  "gse.probe_sets_no_entrez" = probe[status == "dropped: no Entrez ID", .N],
  "gse.probe_sets_several_entrez" = probe[status == "dropped: maps to several Entrez IDs", .N],
  "gse.probe_sets_lower_duplicate" = probe[grepl("another probe set", status), .N],
  "gse.genes" = nrow(gene_x)
)
write_json(numbers, file.path(root, "results", "numbers", "04_preprocess_gse15852.json"), auto_unbox = TRUE, pretty = TRUE)
str(numbers)
