from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================
# SCRIPT 21: STATISTICAL ROBUSTNESS ANALYSIS
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = PROJECT_DIR / "results"
FIGURES_DIR = PROJECT_DIR / "figures"

FIGURES_DIR.mkdir(exist_ok=True)

print("=" * 70)
print("SCRIPT 21: STATISTICAL ROBUSTNESS ANALYSIS")
print("=" * 70)


# ============================================================
# 1. LOAD DATA
# ============================================================

clustering = pd.read_csv(
    RESULTS_DIR / "clustering_benchmark.csv"
)

qc = pd.read_csv(
    RESULTS_DIR / "qc_strategy_comparison.csv"
)

print("\nLoaded clustering records:", len(clustering))
print("Loaded QC records:", len(qc))


# ============================================================
# 2. SAMPLE-LEVEL PERFORMANCE SUMMARY
# ============================================================

print("\nSTEP 1: SAMPLE-LEVEL PERFORMANCE")

sample_summary = (
    clustering.groupby(
        ["sample", "species", "hvg_method", "representation"]
    )
    [["ARI", "NMI", "silhouette_score"]]
    .mean()
    .reset_index()
)

sample_summary.to_csv(
    RESULTS_DIR / "robustness_sample_level_metrics.csv",
    index=False
)


# ============================================================
# 3. VARIABILITY ACROSS SAMPLES
# ============================================================

print("\nSTEP 2: VARIABILITY ANALYSIS")

variability = (
    clustering.groupby(
        ["species", "hvg_method", "representation"]
    )
    .agg(
        mean_ARI=("ARI", "mean"),
        std_ARI=("ARI", "std"),
        median_ARI=("ARI", "median"),
        min_ARI=("ARI", "min"),
        max_ARI=("ARI", "max"),
        mean_NMI=("NMI", "mean"),
        std_NMI=("NMI", "std"),
        mean_silhouette=("silhouette_score", "mean"),
        std_silhouette=("silhouette_score", "std"),
        sample_count=("sample", "nunique")
    )
    .reset_index()
)

variability.to_csv(
    RESULTS_DIR / "robustness_species_variability.csv",
    index=False
)


# ============================================================
# 4. LEAVE-ONE-SAMPLE-OUT ANALYSIS
# ============================================================

print("\nSTEP 3: LEAVE-ONE-SAMPLE-OUT ANALYSIS")

experiments = (
    clustering[
        ["hvg_method", "representation"]
    ]
    .drop_duplicates()
)

loo_records = []

for species in clustering["species"].unique():

    species_data = clustering[
        clustering["species"] == species
    ]

    samples = species_data["sample"].unique()

    for _, experiment in experiments.iterrows():

        method = experiment["hvg_method"]
        representation = experiment["representation"]

        subset = species_data[
            (species_data["hvg_method"] == method)
            & (species_data["representation"] == representation)
        ]

        if subset.empty:
            continue

        full_mean = subset["ARI"].mean()

        for excluded_sample in samples:

            remaining = subset[
                subset["sample"] != excluded_sample
            ]

            if remaining.empty:
                continue

            loo_records.append({
                "species": species,
                "hvg_method": method,
                "representation": representation,
                "excluded_sample": excluded_sample,
                "remaining_samples": remaining["sample"].nunique(),
                "full_mean_ARI": full_mean,
                "loo_mean_ARI": remaining["ARI"].mean(),
                "ARI_change": (
                    remaining["ARI"].mean() - full_mean
                )
            })

loo = pd.DataFrame(loo_records)

loo.to_csv(
    RESULTS_DIR / "robustness_leave_one_sample_out.csv",
    index=False
)


# ============================================================
# 5. OVERALL RANKING STABILITY
# ============================================================

print("\nSTEP 4: RANKING STABILITY")

ranking_records = []

for species in clustering["species"].unique():

    subset = clustering[
        clustering["species"] == species
    ]

    samples = subset["sample"].unique()

    for sample in samples:

        sample_data = subset[
            subset["sample"] != sample
        ]

        ranking = (
            sample_data.groupby(
                ["hvg_method", "representation"]
            )["ARI"]
            .mean()
            .sort_values(ascending=False)
        )

        for rank, (condition, score) in enumerate(
            ranking.items(), start=1
        ):

            ranking_records.append({
                "species": species,
                "excluded_sample": sample,
                "hvg_method": condition[0],
                "representation": condition[1],
                "rank": rank,
                "mean_ARI": score
            })

ranking_df = pd.DataFrame(ranking_records)

ranking_df.to_csv(
    RESULTS_DIR / "robustness_ranking_stability.csv",
    index=False
)


# ============================================================
# 6. QC THRESHOLD ROBUSTNESS
# ============================================================

print("\nSTEP 5: QC THRESHOLD ROBUSTNESS")

qc_summary = (
    qc.groupby(["species", "strategy"])
    .agg(
        mean_retention=("retention_percent", "mean"),
        std_retention=("retention_percent", "std"),
        minimum_retention=("retention_percent", "min"),
        maximum_retention=("retention_percent", "max"),
        sample_count=("sample", "nunique")
    )
    .reset_index()
)

qc_summary.to_csv(
    RESULTS_DIR / "robustness_qc_variability.csv",
    index=False
)


# ============================================================
# 7. VISUALIZATION: ARI VARIABILITY
# ============================================================

print("\nSTEP 6: GENERATING FIGURES")

for species in clustering["species"].unique():

    subset = clustering[
        clustering["species"] == species
    ]

    plt.figure(figsize=(10, 6))

    labels = (
        subset["hvg_method"].astype(str)
        + " | "
        + subset["representation"].astype(str)
    )

    plt.boxplot(
        [
            subset.loc[labels == label, "ARI"].values
            for label in labels.unique()
        ],
        tick_labels=labels.unique()
    )

    plt.ylabel("Adjusted Rand Index")
    plt.title(f"ARI Variability Across {species} Samples")
    plt.xticks(rotation=30, ha="right")
    plt.tight_layout()

    plt.savefig(
        FIGURES_DIR / f"robustness_ARI_{species}.png",
        dpi=300
    )

    plt.close()


# ============================================================
# 8. VISUALIZATION: LEAVE-ONE-OUT EFFECT
# ============================================================

if not loo.empty:

    plt.figure(figsize=(10, 6))

    plt.hist(
        loo["ARI_change"],
        bins=15,
        edgecolor="black"
    )

    plt.xlabel("Change in Mean ARI After Sample Exclusion")
    plt.ylabel("Number of Comparisons")
    plt.title("Leave-One-Sample-Out Robustness")

    plt.tight_layout()

    plt.savefig(
        FIGURES_DIR / "robustness_leave_one_out.png",
        dpi=300
    )

    plt.close()


# ============================================================
# 9. REPORT
# ============================================================

report_path = (
    RESULTS_DIR / "statistical_robustness_report.txt"
)

with open(report_path, "w", encoding="utf-8") as report:

    report.write(
        "STATISTICAL ROBUSTNESS AND REPRODUCIBILITY REPORT\n"
    )

    report.write("=" * 65 + "\n\n")

    report.write("SAMPLE-LEVEL PERFORMANCE\n\n")
    report.write(sample_summary.to_string(index=False))

    report.write("\n\nSPECIES-LEVEL VARIABILITY\n\n")
    report.write(variability.to_string(index=False))

    report.write("\n\nLEAVE-ONE-SAMPLE-OUT ANALYSIS\n\n")
    report.write(loo.to_string(index=False))

    report.write("\n\nRANKING STABILITY\n\n")
    report.write(ranking_df.to_string(index=False))

    report.write("\n\nQC ROBUSTNESS\n\n")
    report.write(qc_summary.to_string(index=False))

    report.write(
        "\n\nSCIENTIFIC LIMITATIONS\n"
        "- Only four human and two mouse samples are available.\n"
        "- Leave-one-sample-out results are descriptive sensitivity "
        "analyses, not independent validation.\n"
        "- The two mouse samples are insufficient for reliable "
        "population-level inference.\n"
        "- No universal preprocessing recommendation can be "
        "established from this dataset alone.\n"
    )


# ============================================================
# 10. COMPLETION
# ============================================================

print("\n" + "=" * 70)
print("SCRIPT 21 COMPLETED SUCCESSFULLY")
print("=" * 70)

print("\nResults saved in:", RESULTS_DIR)
print("Figures saved in:", FIGURES_DIR)

print("\nGenerated:")
print("- robustness_sample_level_metrics.csv")
print("- robustness_species_variability.csv")
print("- robustness_leave_one_sample_out.csv")
print("- robustness_ranking_stability.csv")
print("- robustness_qc_variability.csv")
print("- statistical_robustness_report.txt")