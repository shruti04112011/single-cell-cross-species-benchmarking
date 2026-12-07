# ============================================================
# SCRIPT 17: HIGHLY VARIABLE GENE (HVG) BENCHMARK
#
# Project:
# Benchmarking Single-Cell RNA-seq Preprocessing Strategies
# for Robust Cell-Type Identification Across Species
#
# Methods:
# 1. Seurat-style HVG selection
# 2. Pearson residual-based HVG selection
#
# Scanpy version: 1.13.0
# ============================================================

from pathlib import Path
from importlib.metadata import version

import scanpy as sc
import pandas as pd

# ============================================================
# 1. PROJECT PATHS AND SETTINGS
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = PROJECT_DIR / "data" / "processed"
RESULTS_DIR = PROJECT_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

N_TOP_GENES = 2000
PEARSON_THETA = 100

print("\n==========================================")
print("HVG BENCHMARK STARTED")
print("==========================================")

print("Scanpy version:", version("scanpy"))

# ============================================================
# 2. FIND PROCESSED DATASETS
# ============================================================

h5ad_files = sorted(DATA_DIR.rglob("*.h5ad"))

if not h5ad_files:
    raise FileNotFoundError(
        f"No .h5ad files found inside {DATA_DIR}"
    )

print("\nDatasets found:", len(h5ad_files))

# ============================================================
# 3. INITIALIZE RESULT STORAGE
# ============================================================

summary_records = []
gene_records = []

selected_genes = {}

# ============================================================
# 4. PROCESS EACH SAMPLE
# ============================================================

for file_path in h5ad_files:

    print("\n------------------------------------------")
    print("Processing:", file_path.name)

    adata = sc.read_h5ad(file_path)

    # --------------------------------------------------------
    # Verify raw count layer
    # --------------------------------------------------------

    if "counts" not in adata.layers:
        raise ValueError(
            f"Raw counts layer missing in {file_path.name}"
        )

    # Restore raw counts into X
    adata.X = adata.layers["counts"].copy()

    sample_name = file_path.stem

    # --------------------------------------------------------
    # Identify species using dataset metadata
    # --------------------------------------------------------

    if "species" not in adata.obs.columns:
        raise ValueError(
            f"Species metadata missing for {sample_name}"
        )

    species_values = (
        adata.obs["species"]
        .dropna()
        .astype(str)
        .str.lower()
        .unique()
    )

    if len(species_values) != 1:
        raise ValueError(
            f"Expected one species in {sample_name}, "
            f"found: {species_values}"
        )

    species_map = {
        "human": "Human",
        "mouse": "Mouse"
    }

    species_key = species_values[0]

    if species_key not in species_map:
        raise ValueError(
            f"Unexpected species: {species_key}"
        )

    species = species_map[species_key]

    # --------------------------------------------------------
    # Basic dataset information
    # --------------------------------------------------------

    n_cells = adata.n_obs
    n_genes = adata.n_vars

    n_top = min(N_TOP_GENES, n_genes)

    print("Species:", species)
    print("Cells:", n_cells)
    print("Genes:", n_genes)

    # ========================================================
    # METHOD 1: SEURAT-STYLE HVG SELECTION
    # ========================================================

    print("\nRunning Seurat-style HVG selection...")

    seurat_data = adata.copy()

    sc.pp.normalize_total(
        seurat_data,
        target_sum=10000
    )

    sc.pp.log1p(seurat_data)

    seurat_result = sc.pp.highly_variable_genes(
        seurat_data,
        flavor="seurat",
        n_top_genes=n_top,
        inplace=False
    )

    seurat_genes = set(
        seurat_result.index[
            seurat_result["highly_variable"]
        ]
    )

    print("Seurat HVGs:", len(seurat_genes))

    # ========================================================
    # METHOD 2: PEARSON RESIDUAL HVG SELECTION
    # ========================================================

    print("\nRunning Pearson residual HVG selection...")

    pearson_result = (
        sc.experimental.pp.highly_variable_genes(
            adata,
            flavor="pearson_residuals",
            layer="counts",
            theta=PEARSON_THETA,
            n_top_genes=n_top,
            inplace=False
        )
    )

    pearson_genes = set(
        pearson_result.index[
            pearson_result["highly_variable"]
        ]
    )

    print("Pearson HVGs:", len(pearson_genes))

    # ========================================================
    # 5. COMPARE SELECTED GENES
    # ========================================================

    overlap = seurat_genes.intersection(
        pearson_genes
    )

    union = seurat_genes.union(
        pearson_genes
    )

    jaccard = (
        len(overlap) / len(union)
        if union else 0
    )

    print("Overlapping genes:", len(overlap))
    print("Jaccard similarity:", round(jaccard, 4))

    # Store selected genes for consistency analysis

    selected_genes[
        (species, sample_name, "Seurat")
    ] = seurat_genes

    selected_genes[
        (species, sample_name, "Pearson")
    ] = pearson_genes

    # ========================================================
    # 6. SAMPLE-LEVEL SUMMARY
    # ========================================================

    summary_records.append({

        "sample": sample_name,
        "species": species,
        "cells": n_cells,
        "total_genes": n_genes,

        "seurat_hvg_count": len(seurat_genes),

        "pearson_hvg_count": len(pearson_genes),

        "overlapping_genes": len(overlap),

        "jaccard_similarity": jaccard

    })

    # ========================================================
    # 7. STORE INDIVIDUAL GENE SELECTIONS
    # ========================================================

    for method, genes in [
        ("Seurat", seurat_genes),
        ("Pearson", pearson_genes)
    ]:

        for gene in sorted(genes):

            gene_records.append({

                "sample": sample_name,
                "species": species,
                "method": method,
                "gene": gene

            })

    del adata
    del seurat_data

# ============================================================
# 8. SAVE SAMPLE-LEVEL RESULTS
# ============================================================

summary_df = pd.DataFrame(summary_records)

summary_path = (
    RESULTS_DIR / "hvg_sample_summary.csv"
)

summary_df.to_csv(
    summary_path,
    index=False
)

# ============================================================
# 9. SAVE SELECTED GENE LISTS
# ============================================================

genes_df = pd.DataFrame(gene_records)

genes_path = (
    RESULTS_DIR / "hvg_gene_selections.csv"
)

genes_df.to_csv(
    genes_path,
    index=False
)

# ============================================================
# 10. CROSS-SAMPLE CONSISTENCY
#
# Human samples compared with human samples.
# Mouse samples compared with mouse samples.
# No direct human-mouse gene comparison.
# ============================================================

pairwise_records = []

for species in ["Human", "Mouse"]:

    species_samples = sorted({

        sample

        for sp, sample, method in selected_genes

        if sp == species

    })

    for method in ["Seurat", "Pearson"]:

        for i in range(len(species_samples)):

            for j in range(i + 1, len(species_samples)):

                sample_a = species_samples[i]
                sample_b = species_samples[j]

                genes_a = selected_genes[
                    (species, sample_a, method)
                ]

                genes_b = selected_genes[
                    (species, sample_b, method)
                ]

                intersection = genes_a.intersection(
                    genes_b
                )

                union = genes_a.union(
                    genes_b
                )

                similarity = (
                    len(intersection) / len(union)
                    if union else 0
                )

                pairwise_records.append({

                    "species": species,
                    "method": method,

                    "sample_1": sample_a,
                    "sample_2": sample_b,

                    "shared_hvgs": len(intersection),

                    "jaccard_similarity": similarity

                })

# ============================================================
# 11. SAVE CONSISTENCY RESULTS
# ============================================================

pairwise_df = pd.DataFrame(
    pairwise_records
)

pairwise_path = (
    RESULTS_DIR / "hvg_cross_sample_consistency.csv"
)

pairwise_df.to_csv(
    pairwise_path,
    index=False
)

# ============================================================
# 12. FINAL REPORT
# ============================================================

print("\n==========================================")
print("HVG BENCHMARK COMPLETED")
print("==========================================")

print("\nSAMPLE-LEVEL SUMMARY:")

print(
    summary_df.to_string(index=False)
)

print("\nCROSS-SAMPLE CONSISTENCY:")

if not pairwise_df.empty:

    print(
        pairwise_df.to_string(index=False)
    )

print("\nFILES GENERATED:")

print(summary_path)
print(genes_path)
print(pairwise_path)

print("\nALL ANALYSES COMPLETED SUCCESSFULLY.")