from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


# --------------------------------------------------
# 1. PROJECT DIRECTORIES
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent

RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = BASE_DIR / "figures"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 2. LOAD EXPERIMENTAL RESULTS
# --------------------------------------------------

qc_file = RESULTS_DIR / "qc_strategy_comparison.csv"

preservation_file = (
    RESULTS_DIR / "cell_type_preservation.csv"
)

if not qc_file.exists():
    raise FileNotFoundError(
        "QC results missing. Run Script 12 first."
    )

if not preservation_file.exists():
    raise FileNotFoundError(
        "Cell-type preservation results missing. "
        "Run Script 13 first."
    )

qc = pd.read_csv(qc_file)
preservation = pd.read_csv(preservation_file)

print("QC results loaded:", len(qc))
print("Preservation results loaded:", len(preservation))


# --------------------------------------------------
# 3. FIGURE 1: CELL RETENTION
# --------------------------------------------------

pivot = qc.pivot(
    index="sample",
    columns="strategy",
    values="retention_percent"
)

pivot = pivot[["minimal", "moderate", "stringent"]]

ax = pivot.plot(
    kind="bar",
    figsize=(11, 6),
    width=0.75
)

ax.set_title("Cell Retention Across QC Strategies")
ax.set_xlabel("Sample")
ax.set_ylabel("Cells Retained (%)")
ax.set_ylim(0, 105)

plt.xticks(rotation=45)
plt.legend(title="QC Strategy")
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "qc_cell_retention.png",
    dpi=300
)

plt.close()


# --------------------------------------------------
# 4. FIGURE 2: CELL-TYPE PRESERVATION
# --------------------------------------------------

stringent = preservation[
    preservation["strategy"] == "stringent"
]

heatmap_data = stringent.pivot(
    index="cell_type",
    columns="sample",
    values="preservation_percent"
)

plt.figure(figsize=(11, 8))

plt.imshow(
    heatmap_data,
    aspect="auto",
    vmin=0,
    vmax=100
)

plt.colorbar(label="Cell Preservation (%)")

plt.xticks(
    range(len(heatmap_data.columns)),
    heatmap_data.columns,
    rotation=45
)

plt.yticks(
    range(len(heatmap_data.index)),
    heatmap_data.index
)

plt.title(
    "Cell-Type Preservation Under Stringent QC"
)

plt.xlabel("Sample")
plt.ylabel("Cell Type")

plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "qc_cell_type_heatmap.png",
    dpi=300
)

plt.close()


# --------------------------------------------------
# 5. FIGURE 3: RARE CELL POPULATION PRESERVATION
# --------------------------------------------------

rare = preservation[
    preservation["original_cells"] <= 50
]

if not rare.empty:

    rare_summary = rare[
        rare["strategy"] == "stringent"
    ].copy()

    rare_summary["label"] = (
        rare_summary["sample"]
        + " - "
        + rare_summary["cell_type"].astype(str)
    )

    plt.figure(figsize=(12, 7))

    plt.barh(
        rare_summary["label"],
        rare_summary["preservation_percent"]
    )

    plt.xlabel("Cells Preserved (%)")
    plt.ylabel("Rare Cell Populations")
    plt.title(
        "Rare Cell Population Preservation "
        "Under Stringent QC"
    )

    plt.xlim(0, 105)
    plt.tight_layout()

    plt.savefig(
        FIGURES_DIR / "qc_rare_cell_preservation.png",
        dpi=300
    )

    plt.close()

else:
    print("No rare cell populations found.")


# --------------------------------------------------
# 6. FIGURE 4: HUMAN VS MOUSE QC SENSITIVITY
# --------------------------------------------------

species_summary = (
    qc.groupby(["species", "strategy"])
    ["retention_percent"]
    .mean()
    .unstack()
)

species_summary = species_summary[
    ["minimal", "moderate", "stringent"]
]

ax = species_summary.plot(
    kind="bar",
    figsize=(9, 6)
)

ax.set_title(
    "Human vs Mouse QC Sensitivity"
)

ax.set_xlabel("Species")
ax.set_ylabel("Mean Cell Retention (%)")
ax.set_ylim(0, 105)

plt.xticks(rotation=0)
plt.legend(title="QC Strategy")
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "qc_species_comparison.png",
    dpi=300
)

plt.close()


# --------------------------------------------------
# 7. FINAL SUMMARY
# --------------------------------------------------

print("\n===================================")
print("QC VISUALIZATION COMPLETED")
print("===================================")

print("\nGenerated figures:")

for figure in FIGURES_DIR.glob("qc_*.png"):
    print(figure.name)

print("\nAll figures saved successfully.")