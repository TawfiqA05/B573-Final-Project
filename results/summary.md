# Main findings

Every number below is quoted from `results/numbers.json` as a key, an equals sign and the value, inside backticks. `scripts/16_check_summary.py` checks each one against the file. Tables are in `results/tables/`, figures in `results/figures/`.

A positive log2 fold change means higher in tumor. "Significant" means adjusted p below `de.alpha = 0.05`.

## 1. Data

1. TCGA-BRCA came from the GDC (`data.gdc_release = Data Release 46.0 - August 10, 2026`, queried `data.gdc_query_date = 2026-12-02`). The project has `tcga.files_all = 1231` open STAR count files. We downloaded the `data.tcga_files_selected = 1210` we needed and the md5 matched for all of them (`data.tcga_files_md5_ok = 1210`).
2. Sample filtering, step by step (`tcga_filter_steps.tsv`): primary tumor or solid normal tissue `tcga.files_01_11 = 1224`; female only `tcga.files_female = 1210` (dropped `tcga.files_dropped_male = 13` male files and `tcga.files_dropped_sex_not_recorded = 1` with no sex recorded); one file per patient and tissue type, keeping the one with the most reads (removed `tcga.duplicate_files_removed = 16` files from `tcga.patients_with_duplicates = 11` patients).
3. Final TCGA set: `tcga.samples_final = 1194` samples, `tcga.tumor_final = 1082` tumors and `tcga.normal_final = 112` normals from `tcga.patients_final = 1082` patients. All 112 normals have a tumor from the same patient (`tcga.matched_pairs = 112`).
4. Genes: `tcga.genes_in_files = 60660` in the files, `tcga.genes_tested = 27023` after the low-count filter (`tcga.genes_tested_protein_coding = 17030` protein coding, `tcga.genes_tested_with_entrez = 20446` with one Entrez ID).
5. GSE15852: `gse.cel_files = 86` CEL files, md5 checked for all (`gse.cel_md5_checked = 86`). That is `gse.tumor = 43` tumors and `gse.normal = 43` normals in `gse.pairs = 43` pairs. After RMA, `gse.probe_sets = 22283` probe sets collapse to `gse.genes = 12650` genes.

## 2. Quality control

6. TCGA (`fig1_pca`, `figS1_tcga_pca_pc2_pc3`): PC1 holds `qc.tcga_pc1_variance_pct = 19.5` percent of the variance and PC2 `qc.tcga_pc2_variance_pct = 11.8`. Tumor and normal separate best on `qc.tcga_best_pc = PC3` (AUC `qc.tcga_best_pc_auc = 0.922`). `qc.tcga_pct_samples_with_own_group = 99.3` percent of samples have most of their nearest neighbours in their own group.
7. TCGA batch (`figS2_tcga_batch_check`): after removing the tumor/normal effect, tissue source site explains at most `qc.tcga_max_adj_r2_tss_after_condition_pc1_pc2 = 0.047` and plate at most `qc.tcga_max_adj_r2_plate_after_condition_pc1_pc2 = 0.05` of PC1 or PC2. Both are far below the `qc.batch_r2_threshold = 0.3` we set in advance, so we did not add a batch term. No sample was dropped (`qc.tcga_samples_dropped = 0`).
8. GSE15852 (`fig1_pca`): the largest axis is not tumor versus normal. PC1 (`qc.gse_pc1_variance_pct = 35.1` percent) follows scan month (`qc.gse_pc1_adj_r2_scan_month = 0.191`) and barely follows tissue (`qc.gse_pc1_adj_r2_condition = 0.018`). Tumor versus normal is PC2 (`qc.gse_pc2_variance_pct = 29.1` percent, `qc.gse_pc2_adj_r2_condition = 0.648`, AUC `qc.gse_best_pc_auc = 0.957`).
9. The arrays were scanned over `qc.gse_scan_months = 11` different months, but `qc.gse_pairs_scanned_same_day = 36` of the 43 pairs were scanned on the same day. The paired model compares each tumor with its own normal, which takes most of that batch effect out. No array was dropped (`qc.gse_samples_dropped = 0`).

## 3. Differential expression

10. TCGA DEGs (`fig2_volcano`, `tcga_degs.tsv`): `de.tcga_degs = 3053` genes, `de.tcga_degs_up = 1294` higher in tumor and `de.tcga_degs_down = 1759` lower. A DEG has to pass three tests: DESeq2 on all samples against a 2-fold change (`de.tcga_pass_unpaired = 4878` pass), DESeq2 on the 112 pairs against a 2-fold change (`de.tcga_pass_paired = 4383`), same direction in both (`de.tcga_pass_unpaired_and_paired = 3055`), and the Wilcoxon test (only `de.tcga_unpaired_and_paired_failing_wilcoxon = 2` of those fail it).
11. DESeq2 against Wilcoxon, with no fold-change threshold: DESeq2 calls `de.tcga_standard_deseq2_sig = 21335` of the 27,023 genes significant and Wilcoxon calls `de.tcga_pass_wilcoxon = 21990`. They agree on `de.tcga_standard_deseq2_and_wilcoxon = 18789`. With more than a thousand samples almost every gene is "significant", so the 2-fold threshold is what makes the list useful.
12. GSE15852 (limma, paired): `de.gse_significant = 3119` of `de.gse_genes_tested = 12650` genes are significant, `de.gse_significant_up = 1949` up and `de.gse_significant_down = 1170` down. Only `de.gse_significant_over_2fold = 22` of them change more than 2-fold.

## 4. Replication across platforms

13. `rep.shared_genes = 11679` genes were tested in both datasets. `rep.tcga_degs_shared = 1415` of the TCGA DEGs are among them (`rep.tcga_degs_not_on_array = 1638` are not on the array).
14. Consensus DEGs (`fig4_consensus_heatmap`, `consensus_degs.tsv`): `rep.consensus_degs = 484` genes, `rep.consensus_up = 177` up and `rep.consensus_down = 307` down. That is `rep.consensus_fraction_pct = 34.2` percent of the shared TCGA DEGs. Down genes replicate more often (`rep.consensus_fraction_down_pct = 39` percent) than up genes (`rep.consensus_fraction_up_pct = 28.2` percent).
15. Fold changes across all shared genes (`fig3_cross_platform_scatter`): Spearman `rep.spearman_rho = 0.313` (p `rep.spearman_p = 1.91e-264`). The overlap is larger than chance: Fisher's exact test odds ratio `rep.fisher_odds_ratio = 2.28`, p `rep.fisher_p = 2.99e-38`.
16. **By the rule in our proposal, the TCGA result did not replicate** (`rep.replicated = False`). The rule needed at least `rep.rule_min_fraction_pct = 50` percent of shared DEGs in the consensus and a correlation of at least `rep.rule_min_rho = 0.5`. We got 34.2 percent and 0.313.
17. The direction mostly agrees, the size does not. `rep.shared_degs_same_sign_pct = 72.2` percent of the shared TCGA DEGs change in the same direction on the array, and only `rep.shared_degs_sig_opposite_sign = 30` are significant in the opposite direction. But the array's fold changes are much smaller: the median absolute log2 fold change is `rep.gse_abs_lfc_median = 0.04` on the array against `rep.tcga_abs_lfc_median = 0.51` in TCGA. Among the TCGA DEGs alone the correlation is `rep.spearman_rho_degs_only = 0.503`.
18. The 33 genes reported by the GSE15852 paper (Pau Ni et al. 2010; `pau_ni_2010_overlap.tsv`): `rep.paper_genes_on_both_platforms = 30` could be checked on both platforms. `rep.paper_genes_same_direction_in_our_gse = 29` go the same direction in our reanalysis of their arrays, `rep.paper_genes_tcga_deg = 24` are TCGA DEGs and `rep.paper_genes_in_consensus = 23` are consensus DEGs. One thing to know: the paper's Figure 1 puts CD9 in the up cluster and its Discussion calls it down. In our analysis it is higher in tumor on both platforms.
19. Control genes chosen in advance (LEP, LPL, CD36 and the AKR1C genes should be lower in tumor): `controls.genes_pass = 6` of `controls.genes_total = 6` go the expected way.

## 5. Pathways

20. Hallmark GSEA on all TCGA genes (`fig5_enrichment_dotplot`, `gsea_hallmark.tsv`): `path.gsea_sets_significant = 31` of `path.gsea_sets_tested = 50` sets are significant, `path.gsea_sets_up = 18` up in tumor and `path.gsea_sets_down = 13` down. Strongest up: E2F targets (NES `path.gsea_e2f_targets_nes = 3.41`) and G2M checkpoint (NES `path.gsea_g2m_checkpoint_nes = 3.25`). Strongest down: adipogenesis (NES `path.gsea_adipogenesis_nes = -2.66`). These three were our control sets, and all pass (`controls.gene_sets_pass = 3` of `controls.gene_sets_total = 3`).
21. Over-representation in the consensus genes (`figS3_ora_go_kegg`, `ora_go_bp.tsv`, `ora_kegg.tsv`), against the `path.universe_genes = 11679` shared genes. Up genes: top GO term `path.go_bp_top_up = nuclear division`, top KEGG pathway `path.kegg_top_up = Cell cycle`. Down genes: top GO term `path.go_bp_top_down = angiogenesis`, top KEGG pathway `path.kegg_top_down = Regulation of lipolysis in adipocytes`.
22. In short: tumors show more cell division, and less of the fat-tissue program. The second part likely reflects tissue makeup as much as cancer biology, since normal breast samples contain a lot of fat.

## 6. Classifier

23. Setup: 50 genes picked from TCGA only, ranked within each sample, two models (L1 logistic regression and random forest). In cross-validation the genes were picked again inside each fold from that fold's training samples. GSE15852 was read once, after the final models were fit. `tests/test_leakage.R` checks the separation.
24. Inside TCGA (`fig6_roc_curves`, 5-fold cross-validation, `clf.tcga_samples = 1194` samples): pooled AUC `clf.l1_logistic.cv_auc_pooled = 0.9991` for L1 logistic regression and `clf.random_forest.cv_auc_pooled = 0.9993` for random forest.
25. On GSE15852 (`clf.gse_samples = 86` arrays): L1 logistic regression AUC `clf.l1_logistic.gse_auc = 0.9005`, 95% interval `clf.l1_logistic.gse_auc_ci95_low = 0.83` to `clf.l1_logistic.gse_auc_ci95_high = 0.961`. Random forest AUC `clf.random_forest.gse_auc = 0.6936`, interval `clf.random_forest.gse_auc_ci95_low = 0.584` to `clf.random_forest.gse_auc_ci95_high = 0.794`.
26. Our target was an AUC of at least `clf.auc_target = 0.9`. `clf.models_meeting_auc_target = 1` of `clf.models_tested = 2` models reaches it, and only just: the interval for the L1 model goes well below 0.90, so we cannot claim more than "about 0.90".
27. The ranking carries over, the cutoff does not. At the 0.5 probability cutoff both models call every GSE15852 sample a tumor: sensitivity `clf.l1_logistic.gse_sensitivity = 1.0`, specificity `clf.l1_logistic.gse_specificity = 0.0`, balanced accuracy `clf.l1_logistic.gse_balanced_accuracy = 0.5` (`clf.l1_logistic.gse_false_positive = 43` false positives). We did not move the cutoff afterwards, because that would be tuning on the test set. A model trained on RNA-seq would need recalibrating before it could label array samples.
28. The final L1 model keeps `clf.l1_logistic.genes_with_nonzero_coefficient = 20` of the 50 genes (`classifier_final_model.tsv`).

## 7. PAM50 subtypes (optional check)

29. All `pam50.tumors_with_call = 1082` tumors have a PAM50 call: `pam50.LumA.tumors = 561` LumA, `pam50.LumB.tumors = 209` LumB, `pam50.Her2.tumors = 82` Her2, `pam50.Basal.tumors = 190` Basal and `pam50.NormalLike.tumors = 40` Normal-like.
30. `pam50.consensus_same_direction_significant_in_all_5 = 442` of the `pam50.consensus_genes = 484` consensus genes (`pam50.consensus_same_direction_significant_in_all_5_pct = 91.3` percent) are significant in the same direction in every subtype against normal. Per subtype: LumA `pam50.LumA.same_direction_significant_pct = 100.0` percent, LumB `pam50.LumB.same_direction_significant_pct = 100.0`, Her2 `pam50.Her2.same_direction_significant_pct = 99.4`, Basal `pam50.Basal.same_direction_significant_pct = 95.7`, Normal-like `pam50.NormalLike.same_direction_significant_pct = 96.1`.
31. Read this with care. The consensus genes were chosen using all tumors together and every subtype is compared with the same 112 normals, so high agreement is expected. What the check does show is that no single subtype is behind the consensus list.

## 8. What changed from the proposal

Full list with reasons in `deviations.md`. The short version:

- We did not use Quartz. Everything ran in 7 GB of memory by fitting DESeq2 in chunks of genes, which gives the same result as a plain `DESeq()` call (`tests/test_chunked_deseq.R`).
- Data were fetched from the GDC API and the GEO file server directly, with md5 checks, not through TCGAbiolinks and GEOquery downloads.
- KEGG enrichment used KEGG lists saved on `path.kegg_pathways_tested_source_date = 2026-12-02`.
- The volcano and scatter plots show unshrunken fold changes, because the shrunken estimate has the opposite sign for `de.tcga_shrunk_sign_differs = 388` genes (`de.tcga_shrunk_sign_differs_degs = 12` of them DEGs).

## 9. Limits

- GSE15852 is small (43 pairs), from one study, on an older array that measures 12,650 genes. More than half of the TCGA DEGs could not be checked at all.
- Tumor and normal tissue differ in cell makeup (fat, stroma, epithelium). Some of what we call tumor versus normal is tissue composition.
- TCGA normals are tissue next to a tumor, not tissue from healthy women.
- The classifier was tested on one outside dataset. One of two models reached the target, by a small margin.
