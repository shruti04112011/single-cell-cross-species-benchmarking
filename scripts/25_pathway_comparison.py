from pathlib import Path
import pandas as pd

# Project paths
ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"

INPUT_FILE = RESULTS / "functional_enrichment_all.csv"

# Load enrichment results
print("Loading functional enrichment results...")

df = pd.read_csv(INPUT_FILE, low_memory=False)

print("\nTotal enrichment records:", len(df))

# Standardize significance values
df["significant"] = (
    df["significant"]
    .astype(str)
    .str.lower()
    .map({"true": True, "false": False})
)

# Keep statistically significant terms
significant_df = df[df["significant"] == True].copy()

print("Significant enrichment records:", len(significant_df))

# Summary by species, method and database
summary = (
    significant_df
    .groupby(["species", "method", "source"])
    .agg(
        significant_terms=("native", "nunique"),
        median_p_value=("p_value", "median"),
        median_intersection=("intersection_size", "median"),
        median_term_size=("term_size", "median")
    )
    .reset_index()
)

output_file = RESULTS / "pathway_significance_summary.csv"
summary.to_csv(output_file, index=False)

print("\nSignificant pathway summary:")
print(summary.to_string(index=False))

print("\nSaved:", output_file)

# --------------------------------------------------
# Compare pathway overlap between methods and species
# --------------------------------------------------

# Exploratory filters to reduce very broad or tiny terms
filtered = significant_df[
    (significant_df["term_size"].between(10, 500)) &
    (significant_df["intersection_size"] >= 5)
].copy()

filtered["native"] = filtered["native"].astype(str)

comparison_results = []

# Compare Seurat vs Pearson within each species and database
for species in filtered["species"].unique():
    for source in filtered["source"].unique():

        subset = filtered[
            (filtered["species"] == species) &
            (filtered["source"] == source)
        ]

        pearson = set(
            subset[subset["method"] == "Pearson"]["native"]
        )

        seurat = set(
            subset[subset["method"] == "Seurat"]["native"]
        )

        shared = pearson & seurat
        union = pearson | seurat

        comparison_results.append({
            "comparison": f"{species}_Pearson_vs_Seurat",
            "source": source,
            "pearson_terms": len(pearson),
            "seurat_terms": len(seurat),
            "shared_terms": len(shared),
            "pearson_only": len(pearson - seurat),
            "seurat_only": len(seurat - pearson),
            "jaccard_similarity": (
                len(shared) / len(union) if union else 0
            )
        })

# Compare human vs mouse within each method and database
for method in filtered["method"].unique():
    for source in filtered["source"].unique():

        subset = filtered[
            (filtered["method"] == method) &
            (filtered["source"] == source)
        ]

        human = set(
            subset[subset["species"] == "Human"]["native"]
        )

        mouse = set(
            subset[subset["species"] == "Mouse"]["native"]
        )

        shared = human & mouse
        union = human | mouse

        comparison_results.append({
            "comparison": f"Human_vs_Mouse_{method}",
            "source": source,
            "human_terms": len(human),
"mouse_terms": len(mouse),
"human_only": len(human - mouse),
"mouse_only": len(mouse - human),
            "jaccard_similarity": (
                len(shared) / len(union) if union else 0
            )
        })

comparison_df = pd.DataFrame(comparison_results)

comparison_df.to_csv(
    RESULTS / "pathway_overlap_comparison.csv",
    index=False
)

print("\nPathway overlap comparison:")
print(comparison_df.to_string(index=False))

print("\nSaved pathway overlap comparison.")