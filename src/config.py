"""
Shared configuration and constants for the PBMC single-cell pipeline.
"""

import anndata
import os

# Allow writing nullable string arrays in AnnData H5AD files when using
# newer pandas/scanpy/anndata versions that use pd.arrays.StringArray.
anndata.settings.allow_write_nullable_strings = True

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT_DIR, "data")
RESULTS_DIR = os.path.join(ROOT_DIR, "results")
FIGURES_DIR = os.path.join(RESULTS_DIR, "figures")
TABLES_DIR = os.path.join(RESULTS_DIR, "tables")

RAW_H5AD = os.path.join(DATA_DIR, "pbmc3k_raw.h5ad")
QC_H5AD = os.path.join(DATA_DIR, "pbmc3k_qc.h5ad")
PROCESSED_H5AD = os.path.join(DATA_DIR, "pbmc3k_processed.h5ad")
CLUSTERED_H5AD = os.path.join(DATA_DIR, "pbmc3k_clustered.h5ad")
ANNOTATED_H5AD = os.path.join(DATA_DIR, "pbmc3k_annotated.h5ad")

for d in (DATA_DIR, RESULTS_DIR, FIGURES_DIR, TABLES_DIR):
    os.makedirs(d, exist_ok=True)

# ---------------------------------------------------------------------------
# QC thresholds
# ---------------------------------------------------------------------------
MIN_GENES_PER_CELL = 200
MIN_CELLS_PER_GENE = 3
MAX_PCT_MITO = 5.0          # % mitochondrial counts, cells above this are dropped
MAX_GENES_PER_CELL = 2500   # crude doublet filter

# ---------------------------------------------------------------------------
# Preprocessing
# ---------------------------------------------------------------------------
TARGET_SUM = 1e4            # normalize_total target
N_TOP_HVGS = 2000
N_PCS = 40
N_NEIGHBORS = 15
RANDOM_STATE = 0

# ---------------------------------------------------------------------------
# Clustering — this is the resolution grid used for the sensitivity analysis
# that anchors the write-up (see notebook / journal draft).
# ---------------------------------------------------------------------------
LEIDEN_RESOLUTIONS = [0.4, 0.8, 1.2]
DEFAULT_RESOLUTION = 0.8

# ---------------------------------------------------------------------------
# Canonical PBMC marker genes used for manual cluster annotation.
# Standard panel used in the Seurat / Scanpy PBMC3k tutorials, cross-checked
# against the Human Protein Atlas blood-cell marker set.
# ---------------------------------------------------------------------------
CANONICAL_MARKERS = {
    "CD4+ T cell": ["IL7R", "CD3D", "CD3E"],
    "CD8+ T cell": ["CD8A", "CD3D", "CD3E"],
    "B cell": ["MS4A1", "CD79A", "CD79B"],
    "CD14+ Monocyte": ["CD14", "LYZ", "S100A8"],
    "FCGR3A+ Monocyte": ["FCGR3A", "MS4A7"],
    "NK cell": ["GNLY", "NKG7", "KLRB1"],
    "Dendritic cell": ["FCER1A", "CST3"],
    "Megakaryocyte": ["PPBP", "PF4"],
}

# Flat list, deduplicated, preserving order — used for dot plots.
MARKER_GENE_LIST = list(
    dict.fromkeys(g for genes in CANONICAL_MARKERS.values() for g in genes)
)

MITO_PREFIX = "MT-"
