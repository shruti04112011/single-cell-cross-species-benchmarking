from pathlib import Path
import scanpy as sc
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"

# Common mitochondrial protein-coding genes
mitochondrial_genes = {
    "MTATP6", "MTATP8",
    "MTCO1", "MTCO2", "MTCO3",
    "MTCYB",
    "MTND1", "MTND2", "MTND3",
    "MTND4", "MTND4L", "MTND5", "MTND6",
    "MTRNR1", "MTRNR2"
}

results = []

files = sorted(DATA_DIR.glob("*.h5ad"))

print("========== MITOCHONDRIAL GENE INSPECTION ==========")

for file in files:

    adata = sc.read_h5ad(file)

    genes = adata.var_names.astype(str)

    # Normalize names for matching
    normalized_genes = {
        gene.upper().replace("-", "").replace(".", ""): gene
        for gene in genes
    }

    found = [
        normalized_genes[g]
        for g in mitochondrial_genes
        if g in normalized_genes
    ]

    prefix_matches = [
        gene for gene in genes
        if gene.upper().startswith(("MT-", "MT."))
    ]

    results.append({
        "Sample": file.stem,
        "Total genes": len(genes),
        "Mitochondrial genes found": len(found),
        "Mitochondrial gene names": ", ".join(sorted(found))
    })

    print(f"\nSample: {file.stem}")
    print("Total genes:", len(genes))
    print("Mitochondrial genes found:", len(found))
    print("Matching genes:", found)
    print("Genes with MT prefix:", prefix_matches[:20])

summary = pd.DataFrame(results)

output_file = BASE_DIR / "results" / "mitochondrial_gene_summary.csv"

summary.to_csv(output_file, index=False)

print("\n========== FINAL SUMMARY ==========")
print(summary.to_string(index=False))

print("\nSummary saved to:", output_file)