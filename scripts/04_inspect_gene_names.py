
from pathlib import Path
import scanpy as sc

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"

files = sorted(DATA_DIR.glob("*.h5ad"))

for file in files:

    adata = sc.read_h5ad(file)

    species = adata.obs["species"].iloc[0]
    genes = adata.var_names.tolist()

    print("\n================================")
    print("Sample:", file.stem)
    print("Species:", species)

    print("\nLast 50 gene names:")
    print(genes[-50:])

    if species == "human":
        candidates = [
            gene for gene in genes
            if gene.startswith("MT-")
        ]
    else:
        candidates = [
            gene for gene in genes
            if gene.startswith("mt-") or gene.startswith("Mt-")
        ]

    print("\nPotential mitochondrial genes:")
    print(candidates)
    print("Total:", len(candidates))