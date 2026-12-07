
# --------------------------------------------------
# 12_qc_benchmark.py
# Benchmarking different QC filtering strategies
# --------------------------------------------------

from pathlib import Path
import scanpy as sc
import pandas as pd


# --------------------------------------------------
# 1. PROJECT DIRECTORIES
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 2. DEFINE QC STRATEGIES
# --------------------------------------------------

strategies = {
    "minimal": {
        "min_genes": 500,
        "min_counts": 1000
    },

    "moderate": {
        "min_genes": 750,
        "min_counts": 1500
    },

    "stringent": {
        "min_genes": 1000,
        "min_counts": 2500
    }
}


# --------------------------------------------------
# 3. FIND PROCESSED DATASETS
# --------------------------------------------------

files = sorted(DATA_DIR.glob("*.h5ad"))

if len(files) != 6:
    raise ValueError(
        f"Expected 6 datasets, but found {len(files)}. "
        f"Check the directory: {DATA_DIR}"
    )

print("Found datasets:", len(files))


# --------------------------------------------------
# 4. PROCESS EACH SAMPLE
# --------------------------------------------------

results = []

for file in files:

    # Load dataset
    adata = sc.read_h5ad(file)

    sample = file.stem

    print("\n===================================")
    print("Sample:", sample)
    print("Original cells:", adata.n_obs)
    print("===================================")

    # Check that original counts are available
    if "counts" not in adata.layers:
        raise ValueError(
            f"Original counts layer missing in {sample}"
        )

    # Restore original raw counts for QC calculation
    adata.X = adata.layers["counts"].copy()

    # Calculate QC metrics
    sc.pp.calculate_qc_metrics(
        adata,
        percent_top=None,
        inplace=True
    )

    # Confirm required metrics exist
    required_columns = [
        "n_genes_by_counts",
        "total_counts"
    ]

    for column in required_columns:
        if column not in adata.obs.columns:
            raise ValueError(
                f"Missing QC metric: {column} in {sample}"
            )

    # Compare each QC strategy
    for strategy_name, thresholds in strategies.items():

        min_genes = thresholds["min_genes"]
        min_counts = thresholds["min_counts"]

        # Identify cells passing both thresholds
        keep = (
            (adata.obs["n_genes_by_counts"] >= min_genes)
            &
            (adata.obs["total_counts"] >= min_counts)
        )

        retained = int(keep.sum())
        removed = int((~keep).sum())

        retention_percentage = (
            retained / adata.n_obs
        ) * 100

        removal_percentage = (
            removed / adata.n_obs
        ) * 100

        # Store results
        results.append({
            "sample": sample,
            "species": adata.obs["species"].iloc[0],
            "strategy": strategy_name,
            "original_cells": adata.n_obs,
            "retained_cells": retained,
            "removed_cells": removed,
            "retention_percent": round(
                retention_percentage, 2
            ),
            "removal_percent": round(
                removal_percentage, 2
            ),
            "min_genes": min_genes,
            "min_counts": min_counts
        })

        # Display results
        print(
            f"{strategy_name:10s} | "
            f"Retained: {retained:5d} | "
            f"Removed: {removed:5d} | "
            f"Retention: {retention_percentage:6.2f}%"
        )


# --------------------------------------------------
# 5. CREATE RESULTS TABLE
# --------------------------------------------------

results_df = pd.DataFrame(results)


# --------------------------------------------------
# 6. SAVE RESULTS
# --------------------------------------------------

output_file = (
    RESULTS_DIR / "qc_strategy_comparison.csv"
)

results_df.to_csv(
    output_file,
    index=False
)


# --------------------------------------------------
# 7. DISPLAY FINAL SUMMARY
# --------------------------------------------------

print("\n===================================")
print("QC BENCHMARK COMPLETED")
print("===================================")

print(
    results_df.to_string(index=False)
)

print("\nResults saved successfully:")
print(output_file)
