from pathlib import Path
import scanpy as sc
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

strategies = {
    "minimal": {"min_genes": 500, "min_counts": 1000},
    "moderate": {"min_genes": 750, "min_counts": 1500},
    "stringent": {"min_genes": 1000, "min_counts": 2500}
}

files = sorted(DATA_DIR.glob("*.h5ad"))

if len(files) != 6:
    raise ValueError(f"Expected 6 datasets, found {len(files)}")

print("Found datasets:", len(files))

results = []

for file in files:
    print("\nProcessing:", file.name)

    adata = sc.read_h5ad(file)

    if "counts" not in adata.layers:
        raise ValueError(f"Counts layer missing in {file.name}")

    if "cell_type_reference" not in adata.obs.columns:
        raise ValueError(f"Cell-type annotations missing in {file.name}")

    adata.X = adata.layers["counts"].copy()

    sc.pp.calculate_qc_metrics(
        adata,
        percent_top=None,
        inplace=True
    )

    cell_types = adata.obs["cell_type_reference"].dropna().unique()

    for strategy_name, thresholds in strategies.items():
        keep = (
            (adata.obs["n_genes_by_counts"] >= thresholds["min_genes"]) &
            (adata.obs["total_counts"] >= thresholds["min_counts"])
        )

        for cell_type in cell_types:
            original = adata.obs["cell_type_reference"] == cell_type
            original_count = int(original.sum())
            retained_count = int((original & keep).sum())
            removed_count = original_count - retained_count

            preservation = (
                retained_count / original_count * 100
                if original_count else 0
            )

            results.append({
                "sample": file.stem,
                "species": adata.obs["species"].iloc[0],
                "strategy": strategy_name,
                "cell_type": cell_type,
                "original_cells": original_count,
                "retained_cells": retained_count,
                "removed_cells": removed_count,
                "preservation_percent": round(preservation, 2),
                "min_genes": thresholds["min_genes"],
                "min_counts": thresholds["min_counts"]
            })

results_df = pd.DataFrame(results)

output_file = RESULTS_DIR / "cell_type_preservation.csv"
results_df.to_csv(output_file, index=False)

print("\nCELL-TYPE PRESERVATION COMPLETED")
print(results_df.to_string(index=False))
print("\nSaved:", output_file)
