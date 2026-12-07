from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent

RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = BASE_DIR / "figures"

# Create figures folder if it does not exist
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Find QC metric files
files = sorted(RESULTS_DIR.glob("*_qc_metrics.csv"))

if len(files) != 6:
    raise ValueError(
        f"Expected 6 QC files, but found {len(files)}. "
        "Please check the results folder."
    )

# Load and combine QC data
all_data = []

for file in files:
    df = pd.read_csv(file, index_col=0)

    df["sample"] = file.stem.replace("_qc_metrics", "")

    all_data.append(df)

qc_data = pd.concat(all_data, ignore_index=True)

# Display basic information
print("========== QC DATA SUMMARY ==========")

print("\nTotal number of cells:", len(qc_data))

print("\nCells per sample:")
print(qc_data["sample"].value_counts())

print("\nAvailable QC columns:")
print(qc_data.columns.tolist())


# -----------------------------------------
# PLOT 1: Total UMI Counts Across Samples
# -----------------------------------------

plt.figure(figsize=(12, 6))

qc_data.boxplot(
    column="total_counts",
    by="sample",
    rot=45
)

plt.title("Total UMI Counts Across Samples")
plt.suptitle("")
plt.xlabel("Sample")
plt.ylabel("Total UMI Counts")

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "qc_total_counts.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# -----------------------------------------
# PLOT 2: Number of Genes Detected
# -----------------------------------------

plt.figure(figsize=(12, 6))

qc_data.boxplot(
    column="n_genes_by_counts",
    by="sample",
    rot=45
)

plt.title("Genes Detected Across Samples")
plt.suptitle("")
plt.xlabel("Sample")
plt.ylabel("Number of Genes Detected")

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "qc_genes_detected.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# -----------------------------------------
# PLOT 3: UMI Counts vs Genes Detected
# -----------------------------------------

plt.figure(figsize=(9, 6))

plt.scatter(
    qc_data["total_counts"],
    qc_data["n_genes_by_counts"],
    alpha=0.25
)

plt.xlabel("Total UMI Counts")
plt.ylabel("Number of Genes Detected")
plt.title("UMI Counts vs Genes Detected")

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "qc_counts_vs_genes.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# -----------------------------------------
# FINAL OUTPUT
# -----------------------------------------

print("\n========== QC PLOTS GENERATED ==========")

print("\nThe following files have been saved:")

print("1. qc_total_counts.png")
print("2. qc_genes_detected.png")
print("3. qc_counts_vs_genes.png")

print("\nFigure directory:", FIGURES_DIR)

print("\nQuality control visualization completed successfully!")