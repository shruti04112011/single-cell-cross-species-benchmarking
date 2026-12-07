from pathlib import Path
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = BASE_DIR / "figures"

RESULTS_DIR.mkdir(exist_ok=True)
FIGURES_DIR.mkdir(exist_ok=True)

all_data = []

files = sorted(DATA_DIR.glob("*.h5ad"))

for file in files:

    adata = sc.read_h5ad(file)

    df = adata.obs[
        ["cell_type_reference", "species"]
    ].copy()

    df["sample"] = file.stem

    all_data.append(df)

combined = pd.concat(all_data, ignore_index=True)

# Count cells per sample and cell type
counts = pd.crosstab(
    combined["sample"],
    combined["cell_type_reference"]
)

# Calculate percentages within each sample
percentages = counts.div(
    counts.sum(axis=1),
    axis=0
) * 100

# Save both tables
counts.to_csv(
    RESULTS_DIR / "cell_type_counts_by_sample.csv"
)

percentages.to_csv(
    RESULTS_DIR / "cell_type_percentages_by_sample.csv"
)

# Display results
print("\n========== CELL TYPE COUNTS ==========")
print(counts.to_string())

print("\n========== CELL TYPE PERCENTAGES ==========")
print(percentages.round(2).to_string())

# Generate stacked percentage plot
ax = percentages.plot(
    kind="bar",
    stacked=True,
    figsize=(14, 7),
    width=0.8
)

ax.set_title("Cell-Type Composition Across Six Samples")
ax.set_xlabel("Sample")
ax.set_ylabel("Cells (%)")

ax.legend(
    title="Cell Type",
    bbox_to_anchor=(1.02, 1),
    loc="upper left"
)

plt.xticks(rotation=45, ha="right")
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "cell_type_composition.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nCell-type percentage analysis completed!")
print("Saved percentage table and composition plot.")