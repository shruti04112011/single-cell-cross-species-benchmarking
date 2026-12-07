
from pathlib import Path
import scanpy as sc
import pandas as pd
import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

files = sorted(DATA_DIR.glob("*.h5ad"))

qc_summaries = []

for file in files:

    print("\nProcessing:", file.name)

    adata = sc.read_h5ad(file)

    # Restore original raw counts for QC calculations
    adata.X = adata.layers["counts"].copy()

    # Identify mitochondrial genes using species-specific naming
    species = adata.obs["species"].iloc[0]

    if species == "human":
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
    else:
        adata.var["mt"] = adata.var_names.str.startswith("mt-")

    # Calculate QC metrics
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True
    )

    # Summary statistics
    metrics = [
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt"
    ]

    print("\nQC summary:")
    print(adata.obs[metrics].describe())

    qc_summaries.append({
        "Sample": file.stem,
        "Species": species,
        "Cells": adata.n_obs,
        "Median total counts": adata.obs["total_counts"].median(),
        "Median genes detected": adata.obs["n_genes_by_counts"].median(),
        "Median mitochondrial percentage": adata.obs["pct_counts_mt"].median(),
        "Mitochondrial genes identified": int(adata.var["mt"].sum())
    })

    # Save QC metrics for each sample
    output_file = RESULTS_DIR / f"{file.stem}_qc_metrics.csv"

    adata.obs.to_csv(output_file)

    print("\nSaved:", output_file)

# Combine all sample summaries
summary_df = pd.DataFrame(qc_summaries)

summary_file = RESULTS_DIR / "qc_summary_all_samples.csv"

summary_df.to_csv(summary_file, index=False)

print("\n========== FINAL QC SUMMARY ==========")
print(summary_df.to_string(index=False))

print("\nSUCCESS: QC metrics calculated for all six samples!")
