"""
Run the full PBMC3k pipeline end to end:
    1. Load raw data
    2. QC + preprocessing
    3. PCA / neighbors / UMAP / Leiden clustering (+ resolution sensitivity)
    4. Marker gene discovery + cell-type annotation (+ stability check)

Usage:
    python run_pipeline.py
"""

import importlib
import time

STEPS = [
    ("01_load_data", "load_raw_data"),
    ("02_preprocessing", "run_preprocessing"),
    ("03_clustering", "run_clustering"),
    ("04_annotation", "run_annotation"),
]


def main():
    for module_name, func_name in STEPS:
        print("\n" + "=" * 70)
        print(f"STEP: {module_name}.{func_name}()")
        print("=" * 70)
        t0 = time.time()
        module = importlib.import_module(module_name)
        getattr(module, func_name)()
        print(f"[{module_name}] done in {time.time() - t0:.1f}s")

    print("\nPipeline complete. See ../results/figures and ../results/tables.")


if __name__ == "__main__":
    main()
