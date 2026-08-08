"""
Step 2 — Quality control and preprocessing.

Pipeline:
    1. Compute per-cell QC metrics (gene count, total counts, % mitochondrial).
    2. Filter low-quality cells and rarely-detected genes.
    3. Normalize (library-size normalization + log1p).
    4. Select highly variable genes (HVGs).
    5. Scale and regress out total-count / mitochondrial confounders.

Input:  data/pbmc3k_raw.h5ad
Output: data/pbmc3k_qc.h5ad          (filtered, normalized, log1p — full gene set kept in .raw)
        data/pbmc3k_processed.h5ad  (HVG-subset, scaled — ready for PCA)
        results/figures/qc_violin.png
        results/figures/qc_scatter.png
"""

import scanpy as sc
import matplotlib.pyplot as plt

from config import (
    RAW_H5AD, QC_H5AD, PROCESSED_H5AD, FIGURES_DIR,
    MIN_GENES_PER_CELL, MIN_CELLS_PER_GENE, MAX_PCT_MITO, MAX_GENES_PER_CELL,
    TARGET_SUM, N_TOP_HVGS, MITO_PREFIX,
)

sc.settings.verbosity = 1
sc.settings.figdir = FIGURES_DIR


def compute_qc_metrics(adata):
    adata.var["mt"] = adata.var_names.str.startswith(MITO_PREFIX)
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    return adata


def plot_qc(adata, suffix="before"):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    sc.pl.violin(adata, "n_genes_by_counts", ax=axes[0], show=False)
    sc.pl.violin(adata, "total_counts", ax=axes[1], show=False)
    sc.pl.violin(adata, "pct_counts_mt", ax=axes[2], show=False)
    fig.tight_layout()
    fig.savefig(f"{FIGURES_DIR}/qc_violin_{suffix}.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 4))
    sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", ax=ax, show=False)
    fig.tight_layout()
    fig.savefig(f"{FIGURES_DIR}/qc_scatter_{suffix}.png", dpi=150)
    plt.close(fig)


def filter_cells_and_genes(adata):
    n_before = adata.n_obs
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
    adata = adata[adata.obs.n_genes_by_counts < MAX_GENES_PER_CELL, :].copy()
    adata = adata[adata.obs.pct_counts_mt < MAX_PCT_MITO, :].copy()
    print(f"Cells retained after QC filtering: {adata.n_obs} / {n_before}")
    return adata


def normalize_and_select_hvgs(adata):
    # Keep an untouched, normalized-but-not-scaled copy in .raw for later
    # differential expression / marker gene tests (Wilcoxon works best on
    # log-normalized, non-scaled values).
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(
        adata, n_top_genes=N_TOP_HVGS, flavor="seurat", subset=False
    )
    return adata


def scale_for_pca(adata):
    adata_hvg = adata[:, adata.var.highly_variable].copy()
    sc.pp.regress_out(adata_hvg, ["total_counts", "pct_counts_mt"])
    sc.pp.scale(adata_hvg, max_value=10)
    return adata_hvg


def run_preprocessing():
    adata = sc.read_h5ad(RAW_H5AD)
    adata = compute_qc_metrics(adata)
    plot_qc(adata, suffix="before")

    adata = filter_cells_and_genes(adata)
    adata = normalize_and_select_hvgs(adata)
    plot_qc(adata, suffix="after")

    adata.write(QC_H5AD)
    print(f"Saved QC'd / normalized AnnData (all genes, .raw set) to {QC_H5AD}")

    adata_hvg = scale_for_pca(adata)
    adata_hvg.write(PROCESSED_H5AD)
    print(f"Saved scaled HVG-subset AnnData ({adata_hvg.n_vars} genes) to {PROCESSED_H5AD}")

    return adata_hvg


if __name__ == "__main__":
    run_preprocessing()
