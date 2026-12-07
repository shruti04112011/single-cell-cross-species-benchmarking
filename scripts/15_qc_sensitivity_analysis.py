from pathlib import Path
import pandas as pd


# --------------------------------------------------
# 1. PROJECT DIRECTORIES
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent

RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 2. LOAD RESULTS
# --------------------------------------------------

qc_file = RESULTS_DIR / "qc_strategy_comparison.csv"
preservation_file = RESULTS_DIR / "cell_type_preservation.csv"

if not qc_file.exists() or not preservation_file.exists():
    raise FileNotFoundError(
        "Required result files are missing. "
        "Run Scripts 12 and 13 first."
    )

qc = pd.read_csv(qc_file)
preservation = pd.read_csv(preservation_file)

print("Loaded QC records:", len(qc))
print("Loaded preservation records:", len(preservation))


# --------------------------------------------------
# 3. SPECIES-LEVEL QC SUMMARY
# --------------------------------------------------

species_summary = (
    qc.groupby(["species", "strategy"])
    .agg(
        mean_retention=("retention_percent", "mean"),
        median_retention=("retention_percent", "median"),
        mean_removal=("removal_percent", "mean"),
        samples=("sample", "nunique")
    )
    .reset_index()
)

species_summary.to_csv(
    RESULTS_DIR / "species_qc_sensitivity_summary.csv",
    index=False
)

print("\nSPECIES-LEVEL QC SUMMARY")
print(species_summary.to_string(index=False))


# --------------------------------------------------
# 4. PAIRED CHANGE WITHIN EACH SAMPLE
# --------------------------------------------------

retention_wide = qc.pivot(
    index=["sample", "species"],
    columns="strategy",
    values="retention_percent"
).reset_index()

retention_wide["moderate_vs_minimal_change"] = (
    retention_wide["moderate"]
    - retention_wide["minimal"]
)

retention_wide["stringent_vs_minimal_change"] = (
    retention_wide["stringent"]
    - retention_wide["minimal"]
)

retention_wide["stringent_vs_moderate_change"] = (
    retention_wide["stringent"]
    - retention_wide["moderate"]
)

retention_wide.to_csv(
    RESULTS_DIR / "paired_qc_strategy_changes.csv",
    index=False
)

print("\nPAIRED QC STRATEGY CHANGES")
print(retention_wide.to_string(index=False))


# --------------------------------------------------
# 5. CELL-TYPE VULNERABILITY
# --------------------------------------------------

cell_type_summary = (
    preservation.groupby(["species", "strategy", "cell_type"])
    .agg(
        mean_preservation=("preservation_percent", "mean"),
        minimum_preservation=("preservation_percent", "min"),
        samples=("sample", "nunique"),
        total_original_cells=("original_cells", "sum"),
        total_retained_cells=("retained_cells", "sum")
    )
    .reset_index()
)

cell_type_summary["overall_preservation_percent"] = (
    cell_type_summary["total_retained_cells"]
    / cell_type_summary["total_original_cells"]
    * 100
)

cell_type_summary.to_csv(
    RESULTS_DIR / "cell_type_vulnerability_summary.csv",
    index=False
)

print("\nCELL-TYPE VULNERABILITY SUMMARY")
print(cell_type_summary.to_string(index=False))


# --------------------------------------------------
# 6. RARE CELL POPULATION ANALYSIS
# --------------------------------------------------

rare_cells = preservation[
    preservation["original_cells"] <= 50
].copy()

rare_cells.to_csv(
    RESULTS_DIR / "rare_cell_population_sensitivity.csv",
    index=False
)

print("\nRARE CELL POPULATION RECORDS:", len(rare_cells))

if not rare_cells.empty:
    print(
        rare_cells[
            [
                "sample",
                "strategy",
                "cell_type",
                "original_cells",
                "retained_cells",
                "preservation_percent"
            ]
        ].to_string(index=False)
    )


# --------------------------------------------------
# 7. FINAL SUMMARY
# --------------------------------------------------

print("\n======================================")
print("QC SENSITIVITY ANALYSIS COMPLETED")
print("======================================")

print("\nGenerated result files:")

for filename in [
    "species_qc_sensitivity_summary.csv",
    "paired_qc_strategy_changes.csv",
    "cell_type_vulnerability_summary.csv",
    "rare_cell_population_sensitivity.csv"
]:
    print(filename)
    