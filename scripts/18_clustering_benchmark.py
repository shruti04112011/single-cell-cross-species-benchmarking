# ============================================================
# SCRIPT 18: CLUSTERING BENCHMARK
# ============================================================
# Objective:
# Compare four combinations of:
# 1. Seurat HVGs + Log-normalized expression
# 2. Pearson HVGs + Log-normalized expression
# 3. Seurat HVGs + Pearson residuals
# 4. Pearson HVGs + Pearson residuals
#
# Evaluation:
# - Adjusted Rand Index (ARI)
# - Normalized Mutual Information (NMI)
# - Silhouette Score
#
# Reference labels:
# cell_type_reference
#
# IMPORTANT:
# Each sample is analysed independently.
# Human and mouse samples are NOT merged.
# ============================================================

from pathlib import Path

import warnings
import numpy as np
import pandas as pd
import scanpy as sc

from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score,
    silhouette_score
)

warnings.filterwarnings("ignore", category=FutureWarning)

# ------------------------------------------------------------
# 1. PROJECT PATHS
# ------------------------------------------------------------

PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"
RESULTS_DIR = PROJECT_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

HVG_FILE = RESULTS_DIR / "hvg_gene_selections.csv"

OUTPUT_FILE = RESULTS_DIR / "clustering_benchmark.csv"

# ------------------------------------------------------------
# 2. PARAMETERS
# ------------------------------------------------------------

THETA = 100
N_TOP_PCS = 30
N_NEIGHBORS = 15
LEIDEN_RESOLUTION = 0.5
RANDOM_STATE = 42

# ------------------------------------------------------------
# 3. LOAD HVG SELECTIONS
# ------------------------------------------------------------

print("\n" + "=" * 65)
print("CLUSTERING BENCHMARK")
print("=" * 65)

if not HVG_FILE.exists():
    raise FileNotFoundError(
        f"HVG file not found: {HVG_FILE}"
    )

hvg_df = pd.read_csv(HVG_FILE)

required_columns = {"sample", "species", "method", "gene"}

if not required_columns.issubset(hvg_df.columns):
    raise ValueError(
        f"HVG file must contain columns: {required_columns}. "
        f"Found: {list(hvg_df.columns)}"
    )

hvg_df["method_clean"] = (
    hvg_df["method"].astype(str).str.lower().str.strip()
)

print("\nHVG methods found:")
print(hvg_df["method"].unique())

# ------------------------------------------------------------
# 4. DEFINE EXPERIMENTAL CONDITIONS
# ------------------------------------------------------------

conditions = [
    ("Seurat", "Log-normalized"),
    ("Pearson", "Log-normalized"),
    ("Seurat", "Pearson-residuals"),
    ("Pearson", "Pearson-residuals"),
]

results = []

# ------------------------------------------------------------
# 5. PROCESS EACH SAMPLE
# ------------------------------------------------------------

sample_files = sorted(DATA_DIR.glob("*.h5ad"))

if not sample_files:
    raise FileNotFoundError(
        f"No .h5ad files found in {DATA_DIR}"
    )

for sample_file in sample_files:

    sample_id = sample_file.stem

    print("\n" + "-" * 65)
    print(f"Processing sample: {sample_id}")
    print("-" * 65)

    adata_original = sc.read_h5ad(sample_file)

    # Check required metadata
    required_obs = [
        "species",
        "cell_type_reference"
    ]

    for column in required_obs:
        if column not in adata_original.obs.columns:
            raise ValueError(
                f"{column} missing in {sample_id}"
            )

    if "counts" not in adata_original.layers:
        raise ValueError(
            f"Raw counts layer missing in {sample_id}"
        )

    species = str(
        adata_original.obs["species"].iloc[0]
    )

    n_cells = adata_original.n_obs

    # Remove cells without reference labels
    valid_mask = (
        adata_original.obs["cell_type_reference"]
        .notna()
        .to_numpy()
    )

    adata_original = adata_original[valid_mask].copy()

    print("Species:", species)
    print("Cells:", adata_original.n_obs)
    print("Genes:", adata_original.n_vars)

    # --------------------------------------------------------
    # 6. RUN FOUR EXPERIMENTAL CONDITIONS
    # --------------------------------------------------------

    for hvg_method, representation in conditions:

        print(
            f"\nCondition: {hvg_method} HVGs + {representation}"
        )

        # Select HVG genes for this sample and method
        method_mask = hvg_df["method_clean"].str.contains(
            hvg_method.lower(),
            regex=False
        )

        sample_hvgs = hvg_df[
            (hvg_df["sample"].astype(str) == sample_id)
            & method_mask
        ]["gene"].astype(str).tolist()

        if not sample_hvgs:
            raise ValueError(
                f"No {hvg_method} HVGs found for {sample_id}"
            )

        # Keep only genes present in the current AnnData object
        selected_genes = [
            gene for gene in sample_hvgs
            if gene in adata_original.var_names
        ]

        selected_genes = list(dict.fromkeys(selected_genes))

        if len(selected_genes) < 50:
            raise ValueError(
                f"Only {len(selected_genes)} HVGs available "
                f"for {sample_id}, {hvg_method}"
            )

        print("Selected HVGs:", len(selected_genes))

        # Create an independent copy
        adata = adata_original.copy()

        # Subset to selected HVGs
        adata = adata[:, selected_genes].copy()

        # Restore raw counts into X
        adata.X = adata.layers["counts"].copy()

        # ----------------------------------------------------
        # 7. GENERATE EXPRESSION REPRESENTATION
        # ----------------------------------------------------

        if representation == "Log-normalized":

            sc.pp.normalize_total(
                adata,
                target_sum=10000
            )

            sc.pp.log1p(adata)

        elif representation == "Pearson-residuals":

            sc.experimental.pp.normalize_pearson_residuals(
                adata,
                theta=THETA,
                check_values=True,
                inplace=True
            )

        # ----------------------------------------------------
        # 8. SCALE AND PCA
        # ----------------------------------------------------

        sc.pp.scale(
            adata,
            max_value=10
        )

        n_pcs = min(
            N_TOP_PCS,
            adata.n_obs - 1,
            adata.n_vars - 1
        )

        if n_pcs < 2:
            raise ValueError(
                f"Insufficient dimensions for PCA in {sample_id}"
            )

        sc.tl.pca(
            adata,
            n_comps=n_pcs,
            svd_solver="arpack",
            random_state=RANDOM_STATE
        )

        # ----------------------------------------------------
        # 9. NEAREST-NEIGHBOUR GRAPH
        # ----------------------------------------------------

        n_neighbors = min(
            N_NEIGHBORS,
            adata.n_obs - 1
        )

        sc.pp.neighbors(
            adata,
            n_neighbors=n_neighbors,
            n_pcs=n_pcs,
            use_rep="X_pca",
            random_state=RANDOM_STATE
        )

        # ----------------------------------------------------
        # 10. LEIDEN CLUSTERING
        # ----------------------------------------------------

        sc.tl.leiden(
            adata,
            resolution=LEIDEN_RESOLUTION,
            key_added="predicted_cluster",
            flavor="leidenalg",
            directed=False,
            n_iterations=-1,
            rng=RANDOM_STATE
        )

        predicted_clusters = (
            adata.obs["predicted_cluster"].astype(str)
        )

        reference_labels = (
            adata.obs["cell_type_reference"].astype(str)
        )

        # ----------------------------------------------------
        # 11. CLUSTERING EVALUATION
        # ----------------------------------------------------

        ari = adjusted_rand_score(
            reference_labels,
            predicted_clusters
        )

        nmi = normalized_mutual_info_score(
            reference_labels,
            predicted_clusters
        )

        # Silhouette measures separation of predicted clusters
        # in PCA space, not agreement with reference labels.

        unique_clusters = predicted_clusters.nunique()

        if 2 <= unique_clusters < adata.n_obs:

            silhouette = silhouette_score(
                adata.obsm["X_pca"],
                predicted_clusters,
                sample_size=min(2000, adata.n_obs),
                random_state=RANDOM_STATE
            )

        else:
            silhouette = np.nan

        # ----------------------------------------------------
        # 12. SAVE RESULTS
        # ----------------------------------------------------

        result = {
            "sample": sample_id,
            "species": species,
            "cells": adata.n_obs,
            "genes": adata.n_vars,
            "hvg_method": hvg_method,
            "representation": representation,
            "n_pcs": n_pcs,
            "n_neighbors": n_neighbors,
            "leiden_resolution": LEIDEN_RESOLUTION,
            "n_clusters": unique_clusters,
            "n_reference_cell_types": reference_labels.nunique(),
            "ARI": ari,
            "NMI": nmi,
            "silhouette_score": silhouette
        }

        results.append(result)

        print("Number of clusters:", unique_clusters)
        print(f"ARI: {ari:.4f}")
        print(f"NMI: {nmi:.4f}")
        print(f"Silhouette: {silhouette:.4f}")

# ------------------------------------------------------------
# 13. SAVE FINAL BENCHMARK
# ------------------------------------------------------------

results_df = pd.DataFrame(results)

results_df.to_csv(
    OUTPUT_FILE,
    index=False
)

print("\n" + "=" * 65)
print("CLUSTERING BENCHMARK COMPLETED")
print("=" * 65)

print("\nRESULT SUMMARY:")

print(
    results_df[
        [
            "sample",
            "species",
            "hvg_method",
            "representation",
            "n_clusters",
            "ARI",
            "NMI",
            "silhouette_score"
        ]
    ].to_string(index=False)
)

print("\nSaved results to:")
print(OUTPUT_FILE)

print("\nTotal experimental conditions:", len(results_df))
