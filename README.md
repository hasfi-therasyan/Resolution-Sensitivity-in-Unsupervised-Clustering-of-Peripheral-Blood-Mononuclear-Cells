# Single-Cell RNA-seq Clustering & Cell-Type Annotation of Human PBMCs

An explainable, end-to-end single-cell RNA-seq pipeline built on the classic
**PBMC3k** dataset (3,000 peripheral blood mononuclear cells from a healthy
donor, 10x Genomics). This project combines robust preprocessing, multi-
resolution clustering, and canonical marker-based annotation to show how
biological interpretation can shift with analysis choices.

## Overview

This pipeline is designed to answer two practical questions for PBMC single-
cell analysis:

- Can standard QC, normalization, and HVG selection recover a clean, reusable
  dataset from the PBMC3k data?
- How stable are Leiden cluster assignments and cell-type labels when the
  clustering resolution changes?

It does this by running a full workflow in four modular steps:

1. **Load** raw PBMC3k counts from `scanpy.datasets.pbmc3k()`.
2. **QC + preprocessing**: filter low-quality cells/genes, normalize,
   log-transform, identify highly variable genes, regress out confounders,
   and scale the HVG subset.
3. **Dimensionality reduction + clustering**: PCA → neighbors → UMAP → Leiden
   clustering at resolutions 0.4, 0.8, and 1.2.
4. **Annotation**: rank marker genes per cluster, score canonical PBMC marker
   sets, assign cell-type labels, and quantify annotation stability across
   resolutions.

## Why this matters

Most tutorials stop after a single clustering result. This project goes further
by explicitly measuring how much that result changes when a key parameter
(resolution) is varied. The central takeaways are:

- Broad lineages (T cells, B cells, myeloid, NK cells) are generally stable.
- Subtype splits (CD14+ vs. FCGR3A+ monocytes, CD4+ vs. CD8+ T cells) emerge
  only at higher resolution.
- The same higher-resolution regime can also produce noisy, over-split groups.

That makes the workflow useful both as a methodological benchmark and as a
portfolio example for robust single-cell analysis.

## What outputs are generated

The pipeline produces both intermediate AnnData objects and final tables/
figures under `data/` and `results/`.

### Key output files

- `data/pbmc3k_raw.h5ad`
- `data/pbmc3k_qc.h5ad`
- `data/pbmc3k_processed.h5ad`
- `data/pbmc3k_clustered.h5ad`
- `data/pbmc3k_annotated.h5ad`

### Result tables

- `results/tables/resolution_sensitivity.csv`
- `results/tables/marker_genes_top10.csv`
- `results/tables/cluster_annotation.csv`
- `results/tables/annotation_stability.csv`

### Result figures

- `results/figures/qc_violin_before.png`
- `results/figures/qc_scatter_before.png`
- `results/figures/qc_violin_after.png`
- `results/figures/qc_scatter_after.png`
- `results/figures/resolution_ari_heatmap.png`
- `results/figures/umap_leiden_r0.4.png`
- `results/figures/umap_leiden_r0.8.png`
- `results/figures/umap_leiden_r1.2.png`
- `results/figures/marker_dotplot.png`
- `results/figures/umap_celltype.png`

See `results/figures/README.md` for a guided description of each figure.

## Example visual summary

![QC Violin Before](results/figures/qc_violin_before.png)

![UMAP Cell Type Annotation](results/figures/umap_celltype.png)

![Resolution ARI Heatmap](results/figures/resolution_ari_heatmap.png)

## Repository structure

```
pbmc_pipeline/
├── README.md
├── requirements.txt
├── src/
│   ├── config.py              # paths, thresholds, marker gene panel
│   ├── 01_load_data.py        # fetch raw PBMC3k
│   ├── 02_preprocessing.py    # QC, normalization, HVG selection, scaling
│   ├── 03_clustering.py       # PCA, UMAP, Leiden grid, ARI sensitivity
│   ├── 04_annotation.py       # marker genes, cell-type scoring, stability check
│   └── run_pipeline.py        # runs all steps end to end
├── data/                      # generated .h5ad files
└── results/
    ├── figures/               # output plots and visual summaries
    └── tables/                # marker tables, annotation tables, ARI/stability CSVs
```

## Running locally

```bash
pip install -r requirements.txt
cd src
python run_pipeline.py
```

If you prefer stepwise execution:

```bash
python 01_load_data.py
python 02_preprocessing.py
python 03_clustering.py
python 04_annotation.py
```

Each script consumes the previous step's saved `.h5ad` file.

## Running in Google Colab

Open `notebook.ipynb` and run the notebook cells. The notebook installs
packages using Colab's Python environment, loads PBMC3k, and reproduces the
same analysis without manual local setup.

## Environment note

This repository is sensitive to the Python/Scanpy/AnnData environment used for
reading and writing `.h5ad` files. If you encounter file compatibility errors,
re-run the full pipeline in the same interpreter with:

```bash
cd src
python run_pipeline.py
```

## Dependencies

- scanpy
- leidenalg
- python-igraph
- scikit-learn
- pandas
- numpy
- matplotlib

See `requirements.txt` for exact install requirements.

## Author

Hasfi — Informatics Engineering, Universitas Brawijaya.
This project is a methodological companion to an explainable bulk-expression
classification pipeline (Golub et al. leukemia dataset) and is intended as a
bioinformatics portfolio example.
