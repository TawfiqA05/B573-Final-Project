# Deviations from the proposal

Our proposal (Oct 14, 2026) is the plan of record. Every change from it is listed here with the reason. Entries are added as they come up.

## D1. No Quartz, no SLURM
- Proposal: run the heavy steps as SLURM batch jobs on IU's Quartz cluster.
- What we did: ran everything in a cloud Linux workspace (2 CPUs, 7 GB RAM) with a conda environment (`env/environment.yml`).
- Why: the count matrix (about 1,200 samples) fit in memory there, so the cluster was not needed. The scripts are plain R and Python and run the same way on Quartz.
- Effect on results: none expected. Package versions and seeds are recorded in `env/`.

## D2. Data fetched straight from the GDC API and the GEO file server
- Proposal: download TCGA with TCGAbiolinks (`GDCquery`, `GDCdownload`) and GSE15852 with GEOquery (`getGEO`, `getGEOSuppFiles`); clinical data with `GDCquery_clinic`.
- What we did: the machine that ran R could not reach GDC or GEO, so we fetched the same files over HTTPS on Dec 2, 2026: the GDC API (`/files`, `/cases`, `/data`) for the STAR - Counts files and case data, and the GEO file server for `GSE15852_RAW.tar` and the series matrix. The sample labels are still read with `GEOquery::getGEO(filename = ...)`, and PAM50 calls still come from `TCGAbiolinks::TCGAquery_subtype`.
- Why: network access, not a change of data. These are the files TCGAbiolinks and GEOquery would have downloaded.
- Check: every GDC file's md5 matches the md5 in the GDC metadata; the GEO files' sizes and md5s are recorded in `data/provenance/`.

## D3. KEGG over-representation from saved KEGG lists
- Proposal: KEGG ORA with clusterProfiler.
- What we did: `clusterProfiler::enricher()` with the human pathway-to-gene list saved from the KEGG REST service (`rest.kegg.jp/link/pathway/hsa`, `list/pathway/hsa`) on Dec 2, 2026, instead of `enrichKEGG()`, which fetches the same lists live.
- Why: the machine that ran R could not reach KEGG. Same test, same data source, and the saved file makes the result repeatable.

## D4. DESeq2 run over chunks of genes
- Proposal: DESeq2 on the full count matrix, on Quartz.
- What we did: `DESeq()` on 1,194 samples and 27,023 genes needed more memory than the 7 GB we had (see D1). We ran the same DESeq2 steps over chunks of genes, the way DESeq2's own parallel mode (`DESeq(parallel = TRUE)`) splits the work: size factors, the dispersion trend and the dispersion prior are estimated from all genes, and everything else is done chunk by chunk (`scripts/de_functions.R`).
- Effect on results: none. `tests/test_chunked_deseq.R` compares the chunked run with a plain `DESeq()` call on a subset that fits in memory (400 samples, 4,005 genes, unpaired and paired designs) and finds identical fold changes, statistics, p-values, adjusted p-values, dispersions and shrunken fold changes.

## D5. Volcano and scatter plots show unshrunken fold changes
- Proposal: use `lfcShrink` for plots and for sorting the results tables.
- What we did: the tables are still sorted by the apeglm-shrunken fold change, but the TCGA volcano plot and the cross-platform scatter plot show the unshrunken estimate from the unpaired model.
- Why: apeglm works on the original counts, while DESeq2's test works on counts in which extreme outlier samples have been replaced. For a small number of genes with a few extreme samples (muscle genes such as MB and MYLK2, which are very high in a handful of normal samples) the two estimates have opposite signs. Plotting the shrunken value would put those DEGs on the wrong side of the plot. The counts are in `results/numbers.json` (`de.tcga_shrunk_sign_differs`, `de.tcga_shrunk_sign_differs_degs`).
- Effect on results: none on any test or gene list. Only the TCGA axis of two figures.

## Clarifications (points the proposal left open)
- C1. Female only: a patient with no sex recorded in GDC is dropped, since we cannot confirm the filter.
- C2. "Most total reads" for choosing between aliquots is the sum of the `unstranded` gene counts in the file.
- C3. An Ensembl ID that maps to more than one Entrez ID is treated as unmapped for the Entrez-based steps. The `_PAR_Y` gene copies are dropped.
- C4. Fisher's exact test is one-sided (more overlap than expected by chance).
- C5. A batch factor counts as "large" at adjusted R squared of 0.30 or more on PC1 or PC2 after removing the tumor/normal effect. This threshold was set before looking at the data.
- C6. Cross-validation folds keep both samples of a patient in the same fold (stratified by tumor/normal). The proposal said stratified 5-fold; keeping patients together is stricter and is needed to fit the paired model inside a fold.
- C7. "Sits with the wrong group" in QC means most of a sample's 10 nearest neighbours in the first 10 principal components have the other label. "Far from the rest" means a z-score above 5 (computed from the median and the median absolute deviation) on PC1, PC2 or PC3. Flagged samples are listed in `results/tables/qc_flagged_samples.tsv`. We drop a sample only for a technical reason (fewer than 10 million assigned reads); none met it.
- C8. The 2-fold test uses `altHypothesis = "greaterAbs"`. Genes that DESeq2's independent filtering or Cook's distance step leaves without an adjusted p-value count as not significant.
- C9. The classifier target (ROC AUC of at least 0.90 on GSE15852) did not say which model it applies to. We fit two, as planned, and report both. `clf.models_meeting_auc_target` counts how many reach it.
- C10. Tumor/normal calls use a probability cutoff of 0.5, fixed before GSE15852 was read. We did not move the cutoff after seeing the GSE15852 result, because that would be tuning on the test set. Sensitivity, specificity and balanced accuracy on GSE15852 are reported at that fixed cutoff.
- C11. We added a 95% bootstrap interval for the GSE15852 AUC (2,000 resamples of patients, both samples of a patient kept together). The proposal did not ask for one. It is there because the test set is small (43 pairs).
- C12. Seeds. The first run of `11_classifier.py` did not pass the seed to the logistic regression solver (liblinear shuffles features, so its result can move slightly between runs). That run gave a GSE15852 AUC of 0.9016 for the L1 model. With the seed set, the script gives 0.9005 every time, and that is the number we report. No setting, gene list or grid was changed between the two runs. Both values sit just above the 0.90 target, well inside the interval in C11.
- C13. The optional PAM50 check was run (`12_pam50_check.R`). Subtype calls come from the table TCGAbiolinks ships (`TCGAquery_subtype("brca")`). It is one DESeq2 model with normal tissue plus the five subtypes as groups, each subtype compared with the same 112 normals.
