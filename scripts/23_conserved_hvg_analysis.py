# ============================================================
# SCRIPT 23: CONSERVED HUMAN-MOUSE HVG ANALYSIS
# ============================================================

import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

print("=" * 70)
print("SCRIPT 23: CONSERVED HVG ANALYSIS")
print("=" * 70)

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

FIGURES.mkdir(exist_ok=True)

# ------------------------------------------------------------
# STEP 1: LOAD DATA
# ------------------------------------------------------------

print("\nSTEP 1: LOADING DATA")

hvg = pd.read_csv(RESULTS / "hvg_gene_selections.csv")
orth = pd.read_csv(
    RESULTS / "human_mouse_ortholog_mapping_hvg.csv"
)

hvg["species"] = hvg["species"].str.lower()
hvg["gene"] = hvg["gene"].astype(str).str.strip()

# ------------------------------------------------------------
# STEP 2: EXTRACT ONE-TO-ONE ORTHOLOGS
# ------------------------------------------------------------

print("\nSTEP 2: EXTRACTING ONE-TO-ONE ORTHOLOGS")

pairs = orth[
    orth["mmusculus_homolog_orthology_type"]
    == "ortholog_one2one"
][[
    "external_gene_name",
    "mmusculus_homolog_associated_gene_name"
]].dropna().drop_duplicates()

pairs = pairs.rename(columns={
    "external_gene_name": "human_gene",
    "mmusculus_homolog_associated_gene_name": "mouse_gene"
})

pairs["pair_id"] = (
    pairs["human_gene"] + "|" + pairs["mouse_gene"]
)

print("One-to-one ortholog pairs:", len(pairs))

# ------------------------------------------------------------
# STEP 3: MAP HVGS TO ORTHOLOG PAIRS
# ------------------------------------------------------------

print("\nSTEP 3: MAPPING SELECTED HVGS")

human_map = pairs[["human_gene", "pair_id"]].rename(
    columns={"human_gene": "gene"}
)

mouse_map = pairs[["mouse_gene", "pair_id"]].rename(
    columns={"mouse_gene": "gene"}
)

human_hvg = hvg[hvg["species"] == "human"].merge(
    human_map, on="gene", how="inner"
)

mouse_hvg = hvg[hvg["species"] == "mouse"].merge(
    mouse_map, on="gene", how="inner"
)

human_hvg["species"] = "human"
mouse_hvg["species"] = "mouse"

mapped = pd.concat(
    [human_hvg, mouse_hvg],
    ignore_index=True
)

print("Mapped human HVG records:", len(human_hvg))
print("Mapped mouse HVG records:", len(mouse_hvg))

# ------------------------------------------------------------
# STEP 4: SAMPLE-LEVEL SELECTION FREQUENCY
# ------------------------------------------------------------

print("\nSTEP 4: CALCULATING SAMPLE-LEVEL FREQUENCIES")

sample_frequency = (
    mapped.groupby(
        ["method", "species", "pair_id"]
    )["sample"]
    .nunique()
    .reset_index(name="samples_selected")
)

sample_counts = (
    hvg.groupby("species")["sample"]
    .nunique()
    .to_dict()
)

sample_frequency["total_samples"] = (
    sample_frequency["species"].map(sample_counts)
)

sample_frequency["selection_frequency"] = (
    sample_frequency["samples_selected"]
    / sample_frequency["total_samples"]
)

sample_frequency.to_csv(
    RESULTS / "conserved_hvg_sample_frequency.csv",
    index=False
)

# ------------------------------------------------------------
# STEP 5: METHOD-WISE CONSERVATION
# ------------------------------------------------------------

print("\nSTEP 5: METHOD-WISE CONSERVATION")

summary = []

for method in ["Seurat", "Pearson"]:

    subset = sample_frequency[
        sample_frequency["method"] == method
    ]

    human = subset[subset["species"] == "human"]
    mouse = subset[subset["species"] == "mouse"]

    human_pairs = set(human["pair_id"])
    mouse_pairs = set(mouse["pair_id"])

    shared = human_pairs.intersection(mouse_pairs)

    summary.append({
        "method": method,
        "human_ortholog_pairs_selected": len(human_pairs),
        "mouse_ortholog_pairs_selected": len(mouse_pairs),
        "shared_ortholog_pairs": len(shared),
        "human_only_pairs": len(human_pairs - mouse_pairs),
        "mouse_only_pairs": len(mouse_pairs - human_pairs)
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    RESULTS / "conserved_hvg_method_summary.csv",
    index=False
)

print(summary_df.to_string(index=False))

# ------------------------------------------------------------
# STEP 6: IDENTIFY CONSERVED PAIRS
# ------------------------------------------------------------

print("\nSTEP 6: IDENTIFYING CONSERVED PAIRS")

conserved_records = []

for method in ["Seurat", "Pearson"]:

    subset = sample_frequency[
        sample_frequency["method"] == method
    ]

    human = subset[subset["species"] == "human"][
        ["pair_id", "samples_selected", "total_samples",
         "selection_frequency"]
    ].rename(columns={
        "samples_selected": "human_samples_selected",
        "total_samples": "human_total_samples",
        "selection_frequency": "human_frequency"
    })

    mouse = subset[subset["species"] == "mouse"][
        ["pair_id", "samples_selected", "total_samples",
         "selection_frequency"]
    ].rename(columns={
        "samples_selected": "mouse_samples_selected",
        "total_samples": "mouse_total_samples",
        "selection_frequency": "mouse_frequency"
    })

    comparison = human.merge(
        mouse, on="pair_id", how="inner"
    )

    comparison["method"] = method

    comparison["minimum_cross_species_frequency"] = (
        comparison[["human_frequency", "mouse_frequency"]]
        .min(axis=1)
    )

    conserved_records.append(comparison)

conserved = pd.concat(
    conserved_records,
    ignore_index=True
)

conserved = conserved.merge(
    pairs,
    on="pair_id",
    how="left"
)

conserved.to_csv(
    RESULTS / "conserved_hvg_pairs_by_method.csv",
    index=False
)

# ------------------------------------------------------------
# STEP 7: HIGH-CONFIDENCE DESCRIPTIVE SUBSET
# ------------------------------------------------------------

print("\nSTEP 7: IDENTIFYING CONSISTENT PAIRS")

consistent = conserved[
    (conserved["human_frequency"] >= 0.5)
    & (conserved["mouse_frequency"] >= 0.5)
].copy()

consistent.to_csv(
    RESULTS / "consistently_selected_ortholog_pairs.csv",
    index=False
)

print("Pairs selected in at least half of samples")
print("in BOTH species, by method:")

print(
    consistent.groupby("method")
    .size()
    .to_string()
)

# ------------------------------------------------------------
# STEP 8: VISUALIZATION
# ------------------------------------------------------------

print("\nSTEP 8: GENERATING FIGURES")

plt.figure(figsize=(8, 5))

plt.bar(
    summary_df["method"],
    summary_df["shared_ortholog_pairs"]
)

plt.ylabel("Shared one-to-one ortholog pairs")
plt.xlabel("HVG selection method")
plt.title("Cross-species conserved HVGs by method")

plt.tight_layout()

plt.savefig(
    FIGURES / "conserved_hvg_method_comparison.png",
    dpi=300
)

plt.close()

# ------------------------------------------------------------
# COMPLETION
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("SCRIPT 23 COMPLETED SUCCESSFULLY")
print("=" * 70)

print("\nGenerated files:")
print("- conserved_hvg_sample_frequency.csv")
print("- conserved_hvg_method_summary.csv")
print("- conserved_hvg_pairs_by_method.csv")
print("- consistently_selected_ortholog_pairs.csv")
print("- conserved_hvg_method_comparison.png")
