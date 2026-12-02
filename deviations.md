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

## Clarifications (points the proposal left open)
- C1. Female only: a patient with no sex recorded in GDC is dropped, since we cannot confirm the filter.
- C2. "Most total reads" for choosing between aliquots is the sum of the `unstranded` gene counts in the file.
- C3. An Ensembl ID that maps to more than one Entrez ID is treated as unmapped for the Entrez-based steps. The `_PAR_Y` gene copies are dropped.
- C4. Fisher's exact test is one-sided (more overlap than expected by chance).
- C5. A batch factor counts as "large" at adjusted R squared of 0.30 or more on PC1 or PC2 after removing the tumor/normal effect. This threshold was set before looking at the data.
