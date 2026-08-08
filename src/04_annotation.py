"""
Step 4 — Marker gene discovery and cell-type annotation.

Pipeline:
    1. Rank differentially expressed genes per cluster (Wilcoxon rank-sum),
       at the default resolution (config.DEFAULT_RESOLUTION).
    2. Score each cluster against a canonical PBMC marker panel
       (config.CANONICAL_MARKERS) and assign the best-matching cell type.
    3. Check annotation stability: for every resolution in the grid, re-run
       the same marker-scoring procedure and report whether each canonical
       cell type maps to exactly one cluster, or is split/merged. This is
       the biological complement to the ARI analysis in step 3 — clusters
       can be numerically distinct (low ARI) while still resolving to the
       same set of cell-type identities, or vice versa.

Input:  data/pbmc3k_clustered.h5ad
Output: data/pbmc3k_annotated.h5ad
        results/tables/marker_genes_top10.csv
        results/tables/cluster_annotation.csv
        results/tables/annotation_stability.csv
        results/figures/marker_dotplot.png
        results/figures/umap_celltype.png
"""

import anndata
import scanpy as sc
import pandas as pd
import numpy as np
import sys

from config import (
    CLUSTERED_H5AD, ANNOTATED_H5AD, FIGURES_DIR, TABLES_DIR,
    CANONICAL_MARKERS, MARKER_GENE_LIST, LEIDEN_RESOLUTIONS, DEFAULT_RESOLUTION,
)

sc.settings.verbosity = 1
sc.settings.figdir = FIGURES_DIR

DEFAULT_KEY = f"leiden_r{DEFAULT_RESOLUTION}"


def read_clustered_adata(path):
    try:
        return sc.read_h5ad(path)
    except Exception as exc:
        if isinstance(exc, anndata._io.specs.registry.IORegistryError) or \
           "IOSpec(encoding_type='null'" in str(exc):
            raise RuntimeError(
                f"Cannot read {path}. This usually means the file was written by a "
                "different AnnData/Scanpy version than the one currently installed. "
                "Regenerate it by rerunning src/03_clustering.py or src/run_pipeline.py "
                "in the same Python environment."
            ) from exc
        raise


def rank_marker_genes(adata, cluster_key):
    sc.tl.rank_genes_groups(adata, groupby=cluster_key, method="wilcoxon")
    groups = adata.obs[cluster_key].cat.categories
    rows = []
    for g in groups:
        names = adata.uns["rank_genes_groups"]["names"][g][:10]
        scores = adata.uns["rank_genes_groups"]["scores"][g][:10]
        for rank, (name, score) in enumerate(zip(names, scores), start=1):
            rows.append({"cluster": g, "rank": rank, "gene": name, "score": float(score)})
    df = pd.DataFrame(rows)
    return df


def score_clusters_against_markers(adata, cluster_key):
    """
    For each cluster, compute the mean expression of each canonical
    marker set (scanpy score_genes) and assign the cell type whose marker
    set scores highest. Returns a per-cluster assignment table.
    """
    for cell_type, genes in CANONICAL_MARKERS.items():
        genes_present = [g for g in genes if g in adata.var_names]
        score_name = f"score_{cell_type.replace(' ', '_').replace('+', 'pos')}"
        if genes_present:
            sc.tl.score_genes(adata, genes_present, score_name=score_name)
        else:
            adata.obs[score_name] = np.nan

    score_cols = {
        ct: f"score_{ct.replace(' ', '_').replace('+', 'pos')}"
        for ct in CANONICAL_MARKERS
    }
    cluster_scores = adata.obs.groupby(cluster_key, observed=True)[list(score_cols.values())].mean()
    cluster_scores.columns = list(score_cols.keys())

    assignment = cluster_scores.idxmax(axis=1)
    confidence = cluster_scores.max(axis=1) - cluster_scores.apply(
        lambda row: row.nlargest(2).iloc[-1], axis=1
    )

    result = pd.DataFrame({
        "cluster": assignment.index,
        "assigned_cell_type": assignment.values,
        "confidence_gap": confidence.values,
        "n_cells": adata.obs[cluster_key].value_counts().reindex(assignment.index).values,
    })
    return result, cluster_scores


def annotation_stability_across_resolutions(adata):
    """
    Re-run cluster -> cell-type scoring at every resolution and check, for
    each canonical cell type, how many distinct clusters it is assigned to.
    A value of 1 means a clean one-to-one mapping; >1 means that cell type
    is being split across multiple clusters at that resolution.
    """
    rows = []
    for res in LEIDEN_RESOLUTIONS:
        key = f"leiden_r{res}"
        assignment, _ = score_clusters_against_markers(adata, key)
        counts = assignment["assigned_cell_type"].value_counts()
        for cell_type in CANONICAL_MARKERS:
            rows.append({
                "resolution": res,
                "cell_type": cell_type,
                "n_clusters_assigned": int(counts.get(cell_type, 0)),
            })
    df = pd.DataFrame(rows)
    pivot = df.pivot(index="cell_type", columns="resolution", values="n_clusters_assigned").fillna(0).astype(int)
    pivot.to_csv(f"{TABLES_DIR}/annotation_stability.csv")
    print("Cell types assigned to N clusters, by resolution:")
    print(pivot)
    return pivot


def plot_marker_dotplot(adata, cluster_key):
    genes_present = [g for g in MARKER_GENE_LIST if g in adata.var_names]
    fig = sc.pl.dotplot(
        adata, genes_present, groupby=cluster_key,
        return_fig=True, show=False,
    )
    fig.savefig(f"{FIGURES_DIR}/marker_dotplot.png", dpi=150, bbox_inches="tight")


def plot_umap_celltype(adata):
    fig = sc.pl.umap(
        adata, color="cell_type", legend_loc="right margin",
        title="PBMC3k — annotated cell types", return_fig=True, show=False,
    )
    fig.tight_layout()
    fig.savefig(f"{FIGURES_DIR}/umap_celltype.png", dpi=150)


def run_annotation():
    adata = read_clustered_adata(CLUSTERED_H5AD)
    if DEFAULT_KEY not in adata.obs.columns:
        raise KeyError(
            f"Expected cluster key '{DEFAULT_KEY}' in {CLUSTERED_H5AD}, but it was not found. "
            "Please rerun the clustering step with src/03_clustering.py or src/run_pipeline.py."
        )
    adata.obs[DEFAULT_KEY] = adata.obs[DEFAULT_KEY].astype("category")

    marker_df = rank_marker_genes(adata, DEFAULT_KEY)
    marker_df.to_csv(f"{TABLES_DIR}/marker_genes_top10.csv", index=False)

    assignment, cluster_scores = score_clusters_against_markers(adata, DEFAULT_KEY)
    assignment.to_csv(f"{TABLES_DIR}/cluster_annotation.csv", index=False)
    print("Cluster -> cell type assignment (default resolution):")
    print(assignment)

    cell_type_map = dict(zip(assignment["cluster"], assignment["assigned_cell_type"]))
    adata.obs["cell_type"] = adata.obs[DEFAULT_KEY].map(cell_type_map).astype("category")

    plot_marker_dotplot(adata, DEFAULT_KEY)
    plot_umap_celltype(adata)

    annotation_stability_across_resolutions(adata)

    adata.write(ANNOTATED_H5AD)
    print(f"Saved annotated AnnData to {ANNOTATED_H5AD}")
    return adata


if __name__ == "__main__":
    run_annotation()
