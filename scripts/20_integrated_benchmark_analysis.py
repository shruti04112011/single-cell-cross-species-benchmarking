from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# SCRIPT 20: INTEGRATED BENCHMARK ANALYSIS
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = PROJECT_DIR / "results"
FIGURES_DIR = PROJECT_DIR / "figures"

FIGURES_DIR.mkdir(exist_ok=True)

print("=" * 70)
print("SCRIPT 20: INTEGRATED BENCHMARK ANALYSIS")
print("=" * 70)


# ============================================================
# 1. LOAD RESULTS
# ============================================================

def load_csv(filename):
    path = RESULTS_DIR / filename

    if not path.exists():
        raise FileNotFoundError(f"Missing file: {filename}")

    df = pd.read_csv(path)

    print(f"Loaded {filename}: {df.shape}")

    return df


qc = load_csv("qc_strategy_comparison.csv")
normalization = load_csv("normalization_benchmark.csv")
hvg = load_csv("hvg_sample_summary.csv")
hvg_consistency = load_csv("hvg_cross_sample_consistency.csv")
clustering = load_csv("clustering_benchmark.csv")
cell_types = load_csv("cell_type_detailed_evaluation.csv")
cell_type_summary = load_csv("cell_type_species_summary.csv")


# ============================================================
# 2. QC ANALYSIS
# ============================================================

print("\nSTEP 1: QC ANALYSIS")

qc_columns = ["strategy", "retention_percent"]

for col in qc_columns:
    if col not in qc.columns:
        raise ValueError(
            f"Column '{col}' missing from qc_strategy_comparison.csv. "
            f"Available columns: {list(qc.columns)}"
        )

qc_group_columns = ["strategy"]

if "species" in qc.columns:
    qc_group_columns.insert(0, "species")

qc_summary = (
    qc.groupby(qc_group_columns)["retention_percent"]
    .agg(["mean", "median", "min", "max"])
    .reset_index()
)

qc_summary.to_csv(
    RESULTS_DIR / "integrated_qc_summary.csv",
    index=False
)

plt.figure(figsize=(9, 6))

for label, group in qc.groupby("strategy"):
    plt.plot(
        group.index,
        group["retention_percent"],
        marker="o",
        linestyle="",
        label=label
    )

plt.xlabel("Sample record")
plt.ylabel("Cell preservation (%)")
plt.title("QC Strategy: Cell Preservation")
plt.legend()
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "integrated_qc_preservation.png",
    dpi=300
)

plt.close()


# ============================================================
# 3. NORMALIZATION ANALYSIS
# ============================================================

print("\nSTEP 2: NORMALIZATION ANALYSIS")

normalization_summary = (
    normalization.groupby("method")
    [
        [
            "mean_expression",
            "expression_variance",
            "zero_fraction",
            "negative_value_fraction"
        ]
    ]
    .mean()
    .reset_index()
)

normalization_summary.to_csv(
    RESULTS_DIR / "integrated_normalization_summary.csv",
    index=False
)

# Descriptive comparison only.
# These matrix statistics do not establish biological superiority.

plt.figure(figsize=(9, 6))

plt.bar(
    normalization_summary["method"].astype(str),
    normalization_summary["negative_value_fraction"]
)

plt.ylabel("Negative value fraction")
plt.xlabel("Normalization method")
plt.title("Negative Values Across Normalization Methods")
plt.xticks(rotation=20)

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "integrated_normalization_comparison.png",
    dpi=300
)

plt.close()


# ============================================================
# 4. HVG ANALYSIS
# ============================================================

print("\nSTEP 3: HIGHLY VARIABLE GENE ANALYSIS")

hvg_summary = (
    hvg.groupby("species")
    [
        [
            "overlapping_genes",
            "jaccard_similarity"
        ]
    ]
    .mean()
    .reset_index()
)

hvg_summary.to_csv(
    RESULTS_DIR / "integrated_hvg_summary.csv",
    index=False
)

consistency_summary = (
    hvg_consistency.groupby(["species", "method"])
    ["jaccard_similarity"]
    .mean()
    .reset_index(name="mean_pairwise_jaccard")
)

consistency_summary.to_csv(
    RESULTS_DIR / "integrated_hvg_consistency_summary.csv",
    index=False
)

plt.figure(figsize=(9, 6))

for method, group in consistency_summary.groupby("method"):
    plt.plot(
        group["species"],
        group["mean_pairwise_jaccard"],
        marker="o",
        label=method
    )

plt.xlabel("Species")
plt.ylabel("Mean pairwise Jaccard similarity")
plt.title("HVG Cross-Sample Consistency")
plt.legend()

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "integrated_hvg_consistency.png",
    dpi=300
)

plt.close()


# ============================================================
# 5. CLUSTERING ANALYSIS
# ============================================================

print("\nSTEP 4: CLUSTERING ANALYSIS")

clustering_summary = (
    clustering.groupby(
        ["species", "hvg_method", "representation"]
    )
    [["ARI", "NMI", "silhouette_score"]]
    .mean()
    .reset_index()
)

clustering_summary.to_csv(
    RESULTS_DIR / "integrated_clustering_summary.csv",
    index=False
)

# ARI comparison

plt.figure(figsize=(12, 6))

labels = (
    clustering_summary["hvg_method"].astype(str)
    + "\n"
    + clustering_summary["representation"].astype(str)
)

x = np.arange(len(clustering_summary))

plt.bar(x, clustering_summary["ARI"])

plt.xticks(x, labels, rotation=35, ha="right")
plt.ylabel("Adjusted Rand Index")
plt.title("Clustering Agreement With Reference Cell Types")

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "integrated_clustering_ARI.png",
    dpi=300
)

plt.close()


# ============================================================
# 6. CELL-TYPE EVALUATION
# ============================================================

print("\nSTEP 5: CELL-TYPE EVALUATION")

cell_type_summary_output = (
    cell_types.groupby(
        ["species", "cell_type"]
    )
    .agg(
        mean_dominant_cluster_fraction=(
            "dominant_cluster_fraction", "mean"
        ),
        mean_normalized_entropy=(
            "normalized_entropy", "mean"
        ),
        total_cells=("cell_count", "sum"),
        rare_records=("rare_cell_type", "sum")
    )
    .reset_index()
)

cell_type_summary_output.to_csv(
    RESULTS_DIR / "integrated_cell_type_summary.csv",
    index=False
)

# Rare cell-type evaluation

rare_cells = cell_types[
    cell_types["rare_cell_type"] == True
].copy()

rare_summary = (
    rare_cells.groupby(["species", "cell_type"])
    .agg(
        samples_evaluated=("sample", "nunique"),
        mean_cluster_fraction=(
            "dominant_cluster_fraction", "mean"
        ),
        mean_entropy=("normalized_entropy", "mean"),
        total_cells=("cell_count", "sum")
    )
    .reset_index()
)

rare_summary.to_csv(
    RESULTS_DIR / "integrated_rare_cell_summary.csv",
    index=False
)


# ============================================================
# 7. INTEGRATED EXPERIMENT SUMMARY
# ============================================================

print("\nSTEP 6: INTEGRATED SUMMARY")

overall_summary = (
    clustering.groupby(["hvg_method", "representation"])
    [["ARI", "NMI", "silhouette_score"]]
    .mean()
    .reset_index()
)

overall_summary.to_csv(
    RESULTS_DIR / "integrated_overall_benchmark_summary.csv",
    index=False
)


# ============================================================
# 8. GENERATE SCIENTIFIC REPORT
# ============================================================

report_path = RESULTS_DIR / "integrated_benchmark_report.txt"

with open(report_path, "w", encoding="utf-8") as report:

    report.write(
        "INTEGRATED SINGLE-CELL RNA-SEQ BENCHMARK REPORT\n"
    )

    report.write("=" * 65 + "\n\n")

    report.write("1. QUALITY CONTROL\n\n")
    report.write(qc_summary.to_string(index=False))

    report.write("\n\n2. NORMALIZATION\n\n")
    report.write(normalization_summary.to_string(index=False))

    report.write("\n\n3. HVG CONSISTENCY\n\n")
    report.write(consistency_summary.to_string(index=False))

    report.write("\n\n4. CLUSTERING PERFORMANCE\n\n")
    report.write(clustering_summary.to_string(index=False))

    report.write("\n\n5. CELL-TYPE EVALUATION\n\n")
    report.write(cell_type_summary_output.to_string(index=False))

    report.write("\n\n6. IMPORTANT SCIENTIFIC LIMITATIONS\n\n")

    report.write(
        "- The dataset contains six samples: four human and two mouse.\n"
        "- Species-level comparisons are descriptive, not inferential.\n"
        "- Reference annotations are not independent biological ground truth.\n"
        "- Mitochondrial QC could not be performed because standard "
        "mitochondrial genes were unavailable in the supplied matrices.\n"
        "- Normalization matrix statistics alone cannot establish "
        "biological superiority.\n"
        "- HVG consistency does not establish biological validity.\n"
        "- Cross-species gene-level comparisons require ortholog mapping.\n"
        "- QC thresholds used in this study are provisional.\n"
    )


# ============================================================
# 9. COMPLETION
# ============================================================

print("\n" + "=" * 70)
print("SCRIPT 20 COMPLETED SUCCESSFULLY")
print("=" * 70)

print("\nIntegrated files saved in:")
print(RESULTS_DIR)

print("\nFigures saved in:")
print(FIGURES_DIR)

print("\nGenerated summary files:")
print("- integrated_qc_summary.csv")
print("- integrated_normalization_summary.csv")
print("- integrated_hvg_summary.csv")
print("- integrated_hvg_consistency_summary.csv")
print("- integrated_clustering_summary.csv")
print("- integrated_cell_type_summary.csv")
print("- integrated_rare_cell_summary.csv")
print("- integrated_overall_benchmark_summary.csv")
print("- integrated_benchmark_report.txt")
