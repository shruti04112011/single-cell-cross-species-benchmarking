from pathlib import Path
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = BASE_DIR / "results"

files = sorted(RESULTS_DIR.glob("*_qc_metrics.csv"))

if len(files) != 6:
    raise ValueError(f"Expected 6 files, found {len(files)}")

data = []

for file in files:

    df = pd.read_csv(file, index_col=0)

    sample = file.stem.replace("_qc_metrics", "")

    row = {
        "Sample": sample,
        "Cells": len(df),

        "UMI_min": df["total_counts"].min(),
        "UMI_median": df["total_counts"].median(),
        "UMI_99th": df["total_counts"].quantile(0.99),

        "Genes_min": df["n_genes_by_counts"].min(),
        "Genes_median": df["n_genes_by_counts"].median(),
        "Genes_99th": df["n_genes_by_counts"].quantile(0.99),

        "Zero_count_cells": (df["total_counts"] == 0).sum(),

        "Cells_below_200_genes": (
            df["n_genes_by_counts"] < 200
        ).sum()
    }

    data.append(row)

summary = pd.DataFrame(data)

output_file = RESULTS_DIR / "qc_comparison_summary.csv"

summary.to_csv(output_file, index=False)

print("\n========== SIX-SAMPLE QC COMPARISON ==========\n")

print(summary.to_string(index=False))

print("\nSummary saved to:", output_file)
