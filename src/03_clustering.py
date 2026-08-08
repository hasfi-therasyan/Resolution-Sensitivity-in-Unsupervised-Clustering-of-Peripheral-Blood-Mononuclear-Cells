"""
Step 3 — Dimensionality reduction and clustering.

Pipeline:
    1. PCA on the scaled HVG matrix.
    2. k-NN graph + UMAP embedding.
    3. Leiden clustering at several resolutions (config.LEIDEN_RESOLUTIONS).
    4. Resolution-sensitivity analysis: pairwise Adjusted Rand Index (ARI)
       between clusterings at different resolutions, and cluster counts.
       This quantifies how much cluster structure actually changes across
       "reasonable" resolution choices — the central analytic question this
       project asks (see journal draft, Results section).

Input:  data/pbmc3k_processed.h5ad (scaled, HVG-subset — for PCA/neighbors)
        data/pbmc3k_qc.h5ad        (full gene set, log-normalized — carries results)
Output: data/pbmc3k_clustered.h5ad
        results/tables/resolution_sensitivity.csv
        results/figures/umap_leiden_r*.png
        results/figures/resolution_ari_heatmap.png
"""

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.metrics import adjusted_rand_score

from config import (
    QC_H5AD, PROCESSED_H5AD, CLUSTERED_H5AD, FIGURES_DIR, TABLES_DIR,
    N_PCS, N_NEIGHBORS, RANDOM_STATE, LEIDEN_RESOLUTIONS,
)

sc.settings.verbosity = 1
sc.settings.figdir = FIGURES_DIR


def run_pca_and_neighbors(adata_hvg):
    sc.tl.pca(adata_hvg, n_comps=N_PCS, svd_solver="arpack", random_state=RANDOM_STATE)
    sc.pp.neighbors(adata_hvg, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, random_state=RANDOM_STATE)
    sc.tl.umap(adata_hvg, random_state=RANDOM_STATE)
    return adata_hvg


def run_leiden_grid(adata_hvg):
    """Cluster at each resolution in the grid; keys are `leiden_r{res}`."""
    keys = []
    for res in LEIDEN_RESOLUTIONS:
        key = f"leiden_r{res}"
        sc.tl.leiden(
            adata_hvg, resolution=res, key_added=key, random_state=RANDOM_STATE,
            flavor="igraph", n_iterations=2, directed=False,
        )
        n_clusters = adata_hvg.obs[key].nunique()
        print(f"resolution={res}: {n_clusters} clusters")
        keys.append(key)
    return adata_hvg, keys


def resolution_sensitivity(adata_hvg, keys):
    """Pairwise ARI between every pair of resolutions in the grid."""
    n = len(keys)
    ari_matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            ari_matrix[i, j] = adjusted_rand_score(
                adata_hvg.obs[keys[i]], adata_hvg.obs[keys[j]]
            )

    labels = [k.replace("leiden_r", "res=") for k in keys]
    df = pd.DataFrame(ari_matrix, index=labels, columns=labels)
    df.to_csv(f"{TABLES_DIR}/resolution_sensitivity.csv")

    fig, ax = plt.subplots(figsize=(4.5, 4))
    im = ax.imshow(ari_matrix, vmin=0, vmax=1, cmap="viridis")
    ax.set_xticks(range(n)); ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_yticks(range(n)); ax.set_yticklabels(labels)
    for i in range(n):
        for j in range(n):
            ax.text(j, i, f"{ari_matrix[i, j]:.2f}", ha="center", va="center",
                     color="white" if ari_matrix[i, j] < 0.5 else "black")
    ax.set_title("Adjusted Rand Index between resolutions")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(f"{FIGURES_DIR}/resolution_ari_heatmap.png", dpi=150)
    plt.close(fig)

    print("Resolution-sensitivity (ARI) matrix:")
    print(df.round(3))
    return df


def plot_umaps(adata_hvg, keys):
    for key in keys:
        fig = sc.pl.umap(adata_hvg, color=key, legend_loc="on data",
                          title=key, return_fig=True, show=False)
        fig.tight_layout()
        fig.savefig(f"{FIGURES_DIR}/umap_{key}.png", dpi=150)
        plt.close(fig)


def run_clustering():
    adata_hvg = sc.read_h5ad(PROCESSED_H5AD)
    adata_hvg = run_pca_and_neighbors(adata_hvg)
    adata_hvg, keys = run_leiden_grid(adata_hvg)

    resolution_sensitivity(adata_hvg, keys)
    plot_umaps(adata_hvg, keys)

    # Carry the PCA/UMAP/cluster results back onto the full-gene, log-normalized
    # AnnData so downstream marker-gene tests use the complete gene set, not
    # just the HVG subset used for the embedding.
    adata_full = sc.read_h5ad(QC_H5AD)
    adata_full = adata_full[adata_hvg.obs_names].copy()
    adata_full.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata_full.obsm["X_umap"] = adata_hvg.obsm["X_umap"]
    for key in keys:
        adata_full.obs[key] = adata_hvg.obs[key].values

    adata_full.write(CLUSTERED_H5AD)
    print(f"Saved clustered AnnData to {CLUSTERED_H5AD}")
    return adata_full, keys


if __name__ == "__main__":
    run_clustering()
