from pathlib import Path
import scanpy as sc
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"

files = sorted(DATA_DIR.glob("*.h5ad"))

print("Total files found:", len(files))

if len(files) != 6:
    raise ValueError("Expected exactly six processed datasets.")

summary = []

for file in files:

    print("\nValidating:", file.name)

    adata = sc.read_h5ad(file)

    # Check dimensions
    print("Cells:", adata.n_obs)
    print("Genes:", adata.n_vars)

    # Check metadata
    print("Species:", adata.obs["species"].unique().tolist())
    print("Sample:", adata.obs["sample_id"].unique().tolist())

    # Check cell-type annotations
    print("Cell types:", adata.obs["cell_type_reference"].nunique())

    # Check missing values
    missing_obs = adata.obs.isnull().sum().sum()
    missing_var = adata.var.isnull().sum().sum()

    print("Missing observation values:", missing_obs)
    print("Missing gene metadata values:", missing_var)

    # Check preserved raw counts
    print("Counts layer exists:", "counts" in adata.layers)

    if "counts" not in adata.layers:
        raise ValueError(f"Missing counts layer in {file.name}")

    if missing_obs > 0 or missing_var > 0:
        raise ValueError(f"Missing metadata detected in {file.name}")

    summary.append({
        "Sample": file.stem,
        "Cells": adata.n_obs,
        "Genes": adata.n_vars,
        "Species": adata.obs["species"].iloc[0],
        "Cell types": adata.obs["cell_type_reference"].nunique()
    })

print("\n========== VALIDATION SUMMARY ==========")

summary_df = pd.DataFrame(summary)
print(summary_df.to_string(index=False))

print("\nSUCCESS: All six datasets passed basic validation!")