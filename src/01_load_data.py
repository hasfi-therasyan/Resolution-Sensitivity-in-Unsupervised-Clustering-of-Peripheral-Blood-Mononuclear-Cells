"""
Step 1 — Load the raw PBMC3k dataset (3,000 peripheral blood mononuclear
cells from a healthy donor, 10x Genomics, v1.1.0).

The dataset is fetched via scanpy's built-in loader, which downloads and
caches the official 10x Genomics filtered gene-barcode matrix the first
time it is called. Re-running the script reuses the local cache.

Output:
    data/pbmc3k_raw.h5ad
"""

import scanpy as sc

from config import RAW_H5AD

sc.settings.verbosity = 1


def load_raw_data():
    print("Downloading / loading raw PBMC3k dataset (10x Genomics)...")
    adata = sc.datasets.pbmc3k()

    # Make gene names unique in case of duplicate symbols in the reference.
    adata.var_names_make_unique()

    print(f"Loaded {adata.n_obs} cells x {adata.n_vars} genes.")
    adata.write(RAW_H5AD)
    print(f"Saved raw AnnData to {RAW_H5AD}")
    return adata


if __name__ == "__main__":
    load_raw_data()
