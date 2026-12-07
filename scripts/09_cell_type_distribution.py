from pathlib import Path
import scanpy as sc
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

files = sorted(DATA_DIR.glob("*.h5ad"))

all_data = []

for file in files:

    adata = sc.read_h5ad(file)

    df = adata.obs[
        ["species", "sample_id", "cell_type_reference"]
    ].copy()

    df["sample"] = file.stem

    all_data.append(df)

combined = pd.concat(all_data, ignore_index=True)

# Count cells by sample and cell type
distribution = pd.crosstab(
    combined["sample"],
    combined["cell_type_reference"]
)

# Count cells by species and cell type
species_distribution = pd.crosstab(
    combined["species"],
    combined["cell_type_reference"]
)

distribution.to_csv(
    RESULTS_DIR / "cell_type_distribution_by_sample.csv"
)

species_distribution.to_csv(
    RESULTS_DIR / "cell_type_distribution_by_species.csv"
)

print("\n========== CELL TYPE DISTRIBUTION BY SAMPLE ==========")
print(distribution.to_string())

print("\n========== CELL TYPE DISTRIBUTION BY SPECIES ==========")
print(species_distribution.to_string())

print("\nTotal cells:", len(combined))
print("Unique cell types:", combined["cell_type_reference"].nunique())

print("\nCell type distribution analysis completed!")