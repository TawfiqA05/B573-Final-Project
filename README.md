# Computational Analysis of Gene Expression Differences Between Breast Cancer and Normal Breast Tissue

Tawfiq Abulail and Abdul Djama. Final project for INFO-B473/B573 Programming for Science Informatics, Fall 2026.

We compare gene expression in breast tumors and normal breast tissue in TCGA-BRCA (RNA-seq), then check which differences replicate in GSE15852, a microarray study of 43 tumors with matched normal tissue from different patients. We also ask which pathways the replicated genes fall into, and whether a small gene set picked from TCGA alone can tell tumor from normal in GSE15852.

- The plan, written before any code: [analysis_plan.md](analysis_plan.md)
- What changed from our proposal, and why: [deviations.md](deviations.md)
- The main findings, each tied to a number in `results/numbers.json`: [results/summary.md](results/summary.md)

Statistics are in R (Bioconductor). Data handling, the classifier and most figures are in Python.

## Layout

```
scripts/      numbered scripts, run in order
config/       three small hand-made input files (see config/README.md)
tests/        checks: chunked DESeq2 equals a plain DESeq() call; no train/test leakage in the classifier
env/          conda environment, package lists, R session info
results/
  numbers.json   every number we report
  summary.md     main findings
  tables/        result tables
  figures/       figures as PNG (300 dpi) and PDF
data/         raw and processed data (not in git; script 01 downloads the raw files)
```

## How to run

```bash
mamba env create -f env/environment.yml      # see env/README.md for two notes
mamba activate b573-final

python  scripts/01_download_data.py          # about 2.3 GB; then verifies every file
python  scripts/02_build_tcga_counts.py
Rscript scripts/03_preprocess_tcga.R
Rscript scripts/04_preprocess_gse15852.R
Rscript scripts/05_qc.R
Rscript scripts/06_de_tcga.R                 # about 30 minutes on 2 cores
Rscript scripts/07_de_gse15852.R
Rscript scripts/08_replication.R
Rscript scripts/09_pathways.R
Rscript scripts/10_classifier_fold_de.R      # about 1.5 hours: reruns the TCGA tests inside each fold
python  scripts/11_classifier.py
Rscript scripts/12_pam50_check.R             # optional
python  scripts/13_figures_python.py
Rscript scripts/14_figures_r.R
python  scripts/15_collect_numbers.py
python  scripts/16_check_summary.py
Rscript scripts/00_session_info.R
```

Scripts 06, 10 and 12 keep finished pieces in `data/processed/` and pick up where they stopped if they are interrupted. Everything runs in 7 GB of memory and needs about 10 GB of free disk.

`Rscript tests/test_chunked_deseq.R` prints `CHUNKED_EQUALS_DESEQ` if our memory-saving way of running DESeq2 gives the same answer as `DESeq()` (see deviations.md, D4).

`Rscript tests/test_leakage.R` prints `LEAKAGE_CHECKS_OK` if the classifier's training and test samples are kept apart: the check that guards gene selection stops on a deliberately overlapping input, no patient is on both sides of a split, and each fold's model was fit on its training samples only.

## What each script does and makes

| Script | Language | What it does | Tables | Figures |
|---|---|---|---|---|
| `01_download_data.py` | Python | Queries the GDC API, downloads TCGA-BRCA STAR counts, GSE15852 and the KEGG lists, checks every md5 | `data/provenance/*` | |
| `02_build_tcga_counts.py` | Python | Builds the count matrix; keeps female patients, sample types 01 and 11, one file per patient per type | `tcga_filter_steps.tsv` | |
| `03_preprocess_tcga.R` | R | Ensembl to Entrez mapping, low-count filter (edgeR `filterByExpr`), VST for plots | | |
| `04_preprocess_gse15852.R` | R | Sample labels (GEOquery), RMA (affy), probe sets to genes (hgu133a.db) | | |
| `05_qc.R` | R | PCA, batch checks, sample clustering, flagged samples | `qc_*.tsv` | `qc_tcga_sample_clustering` |
| `06_de_tcga.R` | R | DESeq2 unpaired and paired, tested against a 2-fold change; Wilcoxon check | `tcga_de_results.tsv.gz`, `tcga_degs.tsv` | |
| `07_de_gse15852.R` | R | limma, paired by patient | `gse15852_de_results.tsv` | |
| `08_replication.R` | R | Consensus DEGs, Spearman correlation, Fisher's exact test, the paper's 33 genes, control genes | `replication_shared_genes.tsv`, `consensus_degs.tsv`, `pau_ni_2010_overlap.tsv`, `positive_controls_genes.tsv` | |
| `09_pathways.R` | R | ORA (GO BP, KEGG) and Hallmark GSEA with clusterProfiler | `ora_go_bp.tsv`, `ora_kegg.tsv`, `gsea_hallmark.tsv`, `positive_controls_gene_sets.tsv` | |
| `10_classifier_fold_de.R` | R | Cross-validation folds; reselects the 50 genes inside each fold | `classifier_features.tsv` | |
| `11_classifier.py` | Python | L1 logistic regression and random forest (scikit-learn); cross-validation in TCGA, one test on GSE15852 | `classifier_cv_folds.tsv`, `classifier_cv_predictions.tsv`, `classifier_external_predictions.tsv`, `classifier_final_model.tsv` | |
| `12_pam50_check.R` | R | Optional: consensus genes by PAM50 subtype (about 25 minutes) | `pam50_*.tsv` | |
| `13_figures_python.py` | Python | matplotlib figures | | `fig1_pca`, `fig2_volcano`, `fig3_cross_platform_scatter`, `fig6_roc_curves`, `figS1_tcga_pca_pc2_pc3`, `figS2_tcga_batch_check` |
| `14_figures_r.R` | R | ggplot2 figures | | `fig4_consensus_heatmap`, `fig5_enrichment_dotplot`, `figS3_ora_go_kegg` |
| `15_collect_numbers.py` | Python | Merges `results/numbers/*.json` into `results/numbers.json` | | |
| `16_check_summary.py` | Python | Checks every number quoted in `results/summary.md` against `numbers.json` | | |
| `00_session_info.R` | R | Writes `env/R_sessionInfo.txt` | | |
| `de_functions.R` | R | The TCGA tests and the leakage guard, shared by scripts 06, 10 and 12 | | |

All tables are in `results/tables/`, all figures in `results/figures/`.

## Conventions

- Reference level is normal tissue everywhere. A positive log2 fold change means higher in tumor.
- Every number we report is written by a script to `results/numbers/` and merged into `results/numbers.json`. Nothing is typed by hand.
- Seeds are fixed (20261202). Package versions are in `env/`.
- Colors are from the Okabe-Ito palette (blue for normal or lower in tumor, vermillion for tumor or higher in tumor), and the two groups also differ in marker shape.

## Data sources

- TCGA-BRCA: NCI Genomic Data Commons, https://portal.gdc.cancer.gov/projects/TCGA-BRCA (open access STAR - Counts files; the data release is recorded in `results/numbers.json`).
- GSE15852: NCBI Gene Expression Omnibus, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852 (Affymetrix U133A, GPL96).
- Gene sets: MSigDB Hallmark collection through `msigdbr`; GO through `org.Hs.eg.db`; KEGG pathway lists from https://rest.kegg.jp.
