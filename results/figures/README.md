# Figures Guide

This directory contains pipeline visualization outputs produced by `src/03_clustering.py`
and `src/04_annotation.py`.

## Files

- `qc_violin_before.png`
  - Violin plots of per-cell QC metrics before filtering:
    - `n_genes_by_counts`
    - `total_counts`
    - `pct_counts_mt`

- `qc_scatter_before.png`
  - Scatter plot of total counts vs mitochondrial fraction before filtering.

- `qc_violin_after.png`
  - Same QC metrics after filtering and normalization.

- `qc_scatter_after.png`
  - Scatter plot of total counts vs mitochondrial fraction after QC.

- `resolution_ari_heatmap.png`
  - Adjusted Rand Index matrix comparing Leiden clusterings at resolutions
    0.4, 0.8, and 1.2.

- `umap_leiden_r0.4.png`, `umap_leiden_r0.8.png`, `umap_leiden_r1.2.png`
  - UMAP embeddings colored by Leiden cluster labels at each resolution.

- `marker_dotplot.png`
  - Dot plot summarizing canonical marker gene expression across clusters.

- `umap_celltype.png`
  - UMAP embedding colored by assigned cell-type labels from canonical marker scoring.
