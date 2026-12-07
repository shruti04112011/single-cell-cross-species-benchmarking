from pathlib import Path
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = BASE_DIR / "results"

files = sorted(RESULTS_DIR.glob("*_qc_metrics.csv"))

if len(files) != 6:
    raise ValueError(f"Expected 6 QC files, found {len(files)}")

all_data = []

for file in files:

    df = pd.read_csv(file, index_col=0)

    df["sample"] = file.stem.replace("_qc_metrics", "")

    all_data.append(df)

qc_data = pd.concat(all_data, ignore_index=True)

print("\n========== QC DISTRIBUTION ANALYSIS ==========")

metrics = ["total_counts", "n_genes_by_counts"]

for sample in sorted(qc_data["sample"].unique()):

    sample_data = qc_data[qc_data["sample"] == sample]

    print(f"\n\nSAMPLE: {sample}")
    print("Number of cells:", len(sample_data))

    for metric in metrics:

        print(f"\n{metric.upper()}")

        print(
            sample_data[metric].describe(
                percentiles=[0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99]
            )
        )

    zero_counts = (sample_data["total_counts"] == 0).sum()

    low_gene_cells = (
        sample_data["n_genes_by_counts"] < 200
    ).sum()

    print("\nCells with zero total counts:", zero_counts)
    print("Cells with fewer than 200 genes:", low_gene_cells)


# Save combined distribution data
output_file = RESULTS_DIR / "qc_distribution_analysis.csv"

qc_data.groupby("sample")[metrics].describe().to_csv(output_file)

print("\n\n========== ANALYSIS COMPLETED ==========")
print("Saved:", output_file)
