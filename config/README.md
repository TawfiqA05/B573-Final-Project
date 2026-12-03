# config

Small hand-made input files. Everything else in the analysis is computed.

- `pau_ni_2010_genes.tsv`: the 33 genes reported for GSE15852 by Pau Ni et al. (2010), *Pathology - Research and Practice*, 206(4), 223-228, https://doi.org/10.1016/j.prp.2009.11.006. The paper gives the list only as the row labels of its Figure 1 (40 probe sets, 33 genes: 9 higher and 24 lower in tumor) and in an online supplement. We copied the labels from Figure 1 exactly as printed. `direction_in_paper` is the cluster the gene sits in. Three labels name two genes for one probe set; we use the first symbol. Two things to know: TACSTD1 is an old symbol (the script matches old symbols through the alias table in org.Hs.eg.db and reports how many needed it), and CD9 is in the upregulated cluster of the figure although the paper's Discussion calls it downregulated.
- `positive_control_genes.tsv`: genes whose direction we expect in advance, taken from our proposal. Used as a sanity check on the pipeline.
- `positive_control_gene_sets.tsv`: the Hallmark gene sets whose direction we wrote down in the proposal before running anything.
