# Computational Analysis of Gene Expression Differences Between Breast Cancer and Normal Breast Tissue

Tawfiq Abulail and Abdul Djama. Final project for INFO-B473/B573 Programming for Science Informatics, Fall 2026.

We compare gene expression in breast tumors and normal breast tissue in TCGA-BRCA (RNA-seq), then check which differences replicate in GSE15852, a microarray study of 43 tumors with matched normal tissue. The full plan is in [analysis_plan.md](analysis_plan.md). Changes from our proposal are in [deviations.md](deviations.md).

## Status

Work in progress. This README is updated as each step is run and checked.

- [x] Plan written (`analysis_plan.md`)
- [ ] 01 Download and verify
- [ ] 02 TCGA counts and sample sheet
- [ ] 03 Preprocess TCGA
- [ ] 04 Preprocess GSE15852
- [ ] 05 Quality control
- [ ] 06 Differential expression, TCGA
- [ ] 07 Differential expression, GSE15852
- [ ] 08 Cross-platform replication
- [ ] 09 Pathways
- [ ] 10-11 Classifier
- [ ] 12 PAM50 check (optional)
- [ ] 13 Figures
- [ ] 14-15 Numbers and summary

## Layout

```
scripts/      numbered scripts, run in order
data/         raw and processed data (not in git)
results/      tables, figures, numbers.json, summary.md
env/          environment files and session info
```

How to run each step, and which script makes which figure and table, will be filled in below as the scripts are added.
