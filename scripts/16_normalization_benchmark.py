import scanpy as sc
import pandas as pd
import numpy as np
import scipy.sparse as sp
from pathlib import Path
import gc

# --------------------------------------------------
# PATHS
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

SAMPLES = [
    "GSM2230757",
    "GSM2230758",
    "GSM2230759",
    "GSM2230760",
    "GSM2230761",
    "GSM2230762"
]


# --------------------------------------------------
# MATRIX SUMMARY FUNCTION
# --------------------------------------------------

def calculate_matrix_metrics(matrix):

    total_values = matrix.shape[0] * matrix.shape[1]

    if sp.issparse(matrix):

        matrix = matrix.tocsr()

        nonzero_values = matrix.nnz
        negative_values = np.count_nonzero(matrix.data < 0)

        matrix_sum = matrix.sum()
        squared_sum = matrix.multiply(matrix).sum()

    else:

        nonzero_values = np.count_nonzero(matrix)
        negative_values = np.count_nonzero(matrix < 0)

        matrix_sum = np.sum(matrix)
        squared_sum = np.sum(matrix ** 2)

    mean_value = float(matrix_sum / total_values)

    variance = float(
        squared_sum / total_values - mean_value ** 2
    )

    return {
        "mean_expression": mean_value,
        "expression_variance": variance,
        "zero_fraction": 1 - nonzero_values / total_values,
        "negative_value_fraction": negative_values / total_values
    }


# --------------------------------------------------
# NORMALIZATION BENCHMARK
# --------------------------------------------------

all_results = []

for sample in SAMPLES:

    print(f"\nProcessing sample: {sample}")

    input_file = DATA_DIR / f"{sample}.h5ad"

    if not input_file.exists():
        print(f"Missing file: {input_file}")
        continue

    adata = sc.read_h5ad(input_file)

    if "counts" not in adata.layers:
        raise ValueError(
            f"Raw counts layer missing in {sample}"
        )

    print(
        f"Cells: {adata.n_obs}, "
        f"Genes: {adata.n_vars}"
    )

    raw_counts = adata.layers["counts"].copy()

    # ----------------------------------------------
    # METHOD 1: TOTAL COUNT + LOG1P
    # ----------------------------------------------

    print("Running total-count normalization...")

    norm_adata = adata.copy()
    norm_adata.X = raw_counts.copy()

    sc.pp.normalize_total(
        norm_adata,
        target_sum=10000
    )

    sc.pp.log1p(norm_adata)

    metrics = calculate_matrix_metrics(norm_adata.X)

    all_results.append({
        "sample": sample,
        "method": "Total-count + log1p",
        "cells": norm_adata.n_obs,
        "genes": norm_adata.n_vars,
        **metrics
    })

    del norm_adata
    gc.collect()

    # ----------------------------------------------
    # METHOD 2: PEARSON RESIDUAL NORMALIZATION
    # ----------------------------------------------

    print("Running Pearson residual normalization...")

    pearson_adata = adata.copy()
    pearson_adata.X = raw_counts.copy()

    sc.experimental.pp.normalize_pearson_residuals(
        pearson_adata,
        theta=100,
        check_values=True,
        inplace=True
    )

    metrics = calculate_matrix_metrics(pearson_adata.X)

    all_results.append({
        "sample": sample,
        "method": "Pearson residuals",
        "cells": pearson_adata.n_obs,
        "genes": pearson_adata.n_vars,
        **metrics
    })

    del pearson_adata
    del adata
    del raw_counts

    gc.collect()

    print(f"Completed: {sample}")


# --------------------------------------------------
# SAVE RESULTS
# --------------------------------------------------

results_df = pd.DataFrame(all_results)

output_file = RESULTS_DIR / "normalization_benchmark.csv"

results_df.to_csv(output_file, index=False)

print("\n====================================")
print("NORMALIZATION BENCHMARK COMPLETED")
print("====================================")

print(results_df.to_string(index=False))

print(f"\nResults saved to: {output_file}")

