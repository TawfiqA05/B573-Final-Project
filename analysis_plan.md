# Analysis plan

Tawfiq Abulail and Abdul Djama, INFO-B473/B573, Fall 2026.
Written on Dec 2, 2026, before any analysis code. Our proposal (Oct 14, 2026) is the plan of record. This file turns it into exact inputs, models and outputs. Anything that differs from the proposal goes in `deviations.md` with the reason.

## Question

Which genes are expressed at different levels in breast tumors and normal breast tissue, and do those differences hold up in a second group of patients measured on a different platform?

Aims:
1. Find differentially expressed genes (DEGs) between primary tumor and normal tissue in TCGA-BRCA RNA-seq, across all samples and within matched patients.
2. Check how many replicate, in the same direction, in GSE15852 (microarray, 43 matched pairs).
3. Find the pathways the replicated genes fall into.
4. Test whether a small gene set picked from TCGA alone separates tumor from normal in GSE15852.

Success rules, fixed in the proposal:
- Replicated: at least half of the TCGA DEGs measured on both platforms are consensus DEGs, and the Spearman correlation of log2 fold changes across shared genes is at least 0.5, and both the Spearman test and Fisher's exact test have p < 0.05.
- Classifier: ROC AUC on GSE15852 of at least 0.90.

## Inputs

| Input | Source | What we use |
|---|---|---|
| TCGA-BRCA RNA-seq | NCI GDC, release read from the API at download time | STAR - Counts files (`*.rna_seq.augmented_star_gene_counts.tsv`), `unstranded` column, GENCODE v36 |
| TCGA sample and case data | GDC API `/files` and `/cases` | sample type, sex, barcodes (tissue source site, plate), age, stage |
| PAM50 calls | `TCGAbiolinks::TCGAquery_subtype("brca")` | subtype per patient (optional check) |
| GSE15852 | NCBI GEO | `GSE15852_RAW.tar` (CEL files), `GSE15852_series_matrix.txt.gz` (labels), platform GPL96 |
| Gene annotation | `org.Hs.eg.db`, `hgu133a.db`, `hgu133acdf`, gene names in the GDC files | Ensembl to Entrez, probe to Entrez |
| Gene sets | MSigDB Hallmark via `msigdbr`; GO BP via `org.Hs.eg.db`; KEGG human pathways | pathway analysis |
| Published gene list | Pau Ni et al. 2010, 33 genes | comparison with our consensus list |

Every download is recorded in `data/provenance/` with the release, file counts, sizes, md5 checksums and the date.

## Sample rules

TCGA:
1. Start from all open-access STAR - Counts files for TCGA-BRCA.
2. Keep sample types Primary Tumor (code 01) and Solid Tissue Normal (code 11). Metastatic (06) is dropped.
3. Keep female patients only (sex recorded in GDC). Patients with no recorded sex are dropped.
4. One sample per patient per sample type: when a patient has more than one file of the same type, keep the file with the largest sum of `unstranded` gene counts.
5. Matched pairs are patients who still have both a tumor and a normal sample.

We report the count after each step.

GSE15852: all 86 arrays, labelled tumor or normal and paired by patient from the series matrix. If the labels do not give 43 pairs, we stop and look before going on.

## Steps, models and outputs

Reference level everywhere: **normal**. Contrast everywhere: **tumor vs normal**. A positive log2 fold change means higher in tumor.

### 1. Download and verify (`01_download_data.py`)
Output: raw files in `data/raw/`, provenance records, md5 check of every file.

### 2. TCGA counts and sample sheet (`02_build_tcga_counts.py`)
Output: `data/processed/tcga_counts.tsv.gz` (genes by samples, raw counts), `tcga_samples.tsv`, `tcga_genes.tsv`, the filter table.

### 3. Preprocessing
TCGA (`03_preprocess_tcga.R`):
- Strip Ensembl version numbers. The `_PAR_Y` copies of pseudoautosomal genes are dropped, since they would duplicate their X-linked IDs.
- Gene symbols come from the GDC files. Entrez IDs come from `org.Hs.eg.db` (ENSEMBL to ENTREZID). An Ensembl ID that maps to more than one Entrez ID is treated as unmapped for the Entrez steps. When several Ensembl IDs map to one Entrez ID, keep the one with the highest mean count.
- Remove low-count genes with `edgeR::filterByExpr`, grouped by tumor or normal.
- VST (`DESeq2::vst`, blind) for PCA and heatmaps only.

GSE15852 (`04_preprocess_gse15852.R`):
- `affy::ReadAffy` and `rma()` (background correction, quantile normalization, median polish, log2).
- Drop AFFX control probe sets. Map probe sets to Entrez with `hgu133a.db`. Probe sets with no Entrez ID or more than one are dropped. When several probe sets map to one gene, keep the one with the highest mean expression.

We report how many IDs mapped, how many were dropped and why, and how many genes remain.

### 4. Quality control (`05_qc.R`)
- PCA on the 500 most variable genes in each dataset, colored by tumor or normal.
- TCGA batch check: tissue source site (barcode field 2) and plate (aliquot barcode field 6). For PC1 to PC5 we report the adjusted R squared for condition, site and plate, and the same for site and plate after removing the condition effect. We also tabulate site and plate against condition to check for confounding.
- Rule set before looking: a batch factor is "large" if, after removing the condition effect, it has adjusted R squared of 0.30 or more on PC1 or PC2. If so, and it is not confounded with condition, we refit the unpaired model with that factor as a covariate and compare the top genes.
- Hierarchical clustering heatmap of sample correlations on the same 500 genes.
- A sample that sits with the wrong group or far from the rest is listed and checked. We drop a sample only for a technical reason, and every dropped sample is listed with the reason.

### 5. Differential expression
TCGA (`06_de_tcga.R`), DESeq2:

| Model | Samples | Design | Test |
|---|---|---|---|
| Unpaired | all tumor and normal samples | `~ condition` | `results(lfcThreshold = 1, altHypothesis = "greaterAbs")`, BH adjusted p < 0.05 |
| Paired | matched patients only | `~ patient + condition` | same test on the condition coefficient |
| Standard test | unpaired model | `~ condition` | `results()` with no threshold; its Wald statistic is used only for ranking (GSEA, classifier) |

- Wilcoxon rank-sum test on DESeq2 normalized counts from the unpaired sample set, BH corrected. A gene passes at adjusted p < 0.05.
- **TCGA DEG** = passes the unpaired threshold test, the paired threshold test (same direction) and the Wilcoxon test.
- `lfcShrink` (apeglm) is used only for plots and for sorting tables.
- We report how the DESeq2 calls and the Wilcoxon calls overlap.

GSE15852 (`07_de_gse15852.R`), limma: design `~ patient + condition`, `lmFit`, `eBayes`, BH adjusted p values for the condition coefficient.

### 6. Cross-platform replication (`08_replication.R`)
- Shared genes: Entrez IDs tested in both datasets.
- **Consensus DEG**: a TCGA DEG with adjusted p < 0.05 in GSE15852 and the same sign there. No fold change cutoff in GSE15852.
- Spearman correlation of log2 fold changes across all shared genes (TCGA unpaired model, unshrunken, against limma).
- Fisher's exact test, one-sided (more overlap than chance), on the 2 by 2 table of all shared genes: TCGA DEG or not, by significant in GSE15852 with the same sign as TCGA or not.
- Overlap of our consensus list with the paper's 33 genes.
- The replicated yes or no comes from the rule above, computed in the script.

### 7. Pathways (`09_pathways.R`)
- ORA with clusterProfiler on up and down consensus genes separately: GO biological process and KEGG. Background: the shared genes.
- GSEA with `clusterProfiler::GSEA` on all tested TCGA genes ranked by the standard-test Wald statistic, against the 50 Hallmark sets. Seed fixed.
- Sanity check written down in advance: E2F targets and G2M checkpoint up in tumor, adipogenesis down.

### 8. Classifier (`10_classifier_fold_de.R`, `11_classifier.py`)
- Features: the 50 TCGA DEGs with the largest absolute standard-test Wald statistic that are also on the U133A array. Picked from TCGA only.
- Each sample's 50 values are replaced by their ranks within that sample (raw counts for TCGA, RMA values for GSE15852).
- Models: L1 logistic regression and random forest, balanced class weights.
- Stratified 5-fold cross-validation in TCGA. Inside each fold the genes are reselected by rerunning both DESeq2 models and the Wilcoxon test on that fold's training samples only. Tuning uses an inner 3-fold cross-validation on the training samples.
- The final model is trained on all of TCGA and applied to GSE15852 once, unchanged. GSE15852 is never used to pick genes, tune or train.
- Reported: ROC AUC (main measure), balanced accuracy, sensitivity, specificity, confusion matrix.

### 9. Optional PAM50 check (`12_pam50_check.R`)
Only if time allows: whether the consensus genes change in the same direction in each PAM50 subtype against normal.

### 10. Figures and numbers
- Figures (`13_figures_python.py`, `14_figures_r.R`): PCA plots, volcano plots, cross-platform scatter, consensus heatmap, enrichment dot plot, ROC curves. Colorblind-safe (Okabe-Ito), PNG at 300 dpi plus PDF.
- Every reported number is written by a script to `results/numbers/` and merged into `results/numbers.json` (`15_collect_numbers.py`). Nothing is typed by hand.
- `results/summary.md` lists the main findings with the numbers.json key each one comes from, and `16_check_summary.py` checks them.

## Positive controls
Checked after step 5 and step 7, written to `results/tables/positive_controls.tsv`:
- LEP, LPL, CD36, AKR1C1, AKR1C2, AKR1C3 lower in tumor in both datasets.
- Hallmark E2F targets and G2M checkpoint higher in tumor; adipogenesis lower.

If one goes the other way, we stop and find out why before moving on.

## Reproducibility
- Seeds are fixed in every script that uses random numbers.
- `env/` holds `environment.yml`, `conda list`, `pip freeze` and R `sessionInfo()`.
- The README says how to run everything from the raw files and which script makes which figure and table.

## Note added after the plan was written
The script names in section 10 were updated when the figure script was split into a Python part and an R part (Dec 2, 2026). Nothing else in this plan was changed after the analysis started. Changes in what we actually did are in `deviations.md`.
