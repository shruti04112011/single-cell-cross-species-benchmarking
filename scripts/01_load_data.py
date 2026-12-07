from pathlib import Path
import pandas as pd
import numpy as np
import scanpy as sc
from scipy.sparse import csr_matrix

BASE_DIR = Path(__file__).resolve().parent.parent

RAW_DIR = BASE_DIR / "data" / "raw" / "GSE84133"
OUTPUT_DIR = BASE_DIR / "data" / "processed"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

files = sorted(RAW_DIR.glob("*_umifm_counts.csv.gz"))

print("Files found:", len(files))

if len(files) != 6:
    raise ValueError("Expected six dataset files.")

for file in files:

    print("\nProcessing:", file.name)

    df = pd.read_csv(file)

    obs = df.iloc[:, :3].copy()

    obs.columns = [
        "original_cell_id",
        "barcode",
        "cell_type_reference"
    ]

    gene_names = df.columns[3:].astype(str)

    counts = df.iloc[:, 3:].to_numpy(dtype=np.int32)

    if (counts < 0).any():
        raise ValueError("Negative counts detected.")

    matrix = csr_matrix(counts)

    species = "human" if "human" in file.name else "mouse"

    sample_id = file.name.split("_")[0]

    obs.index = [
        f"{sample_id}_{cell}"
        for cell in obs["original_cell_id"]
    ]

    obs["species"] = species
    obs["sample_id"] = sample_id

    adata = sc.AnnData(
        X=matrix,
        obs=obs,
        var=pd.DataFrame(index=gene_names)
    )

    adata.var_names_make_unique()

    # Preserve the original, unprocessed counts.
    adata.layers["counts"] = adata.X.copy()

    adata.uns["source"] = "GSE84133"

    output_file = OUTPUT_DIR / f"{sample_id}.h5ad"

    adata.write_h5ad(output_file)

    print("Species:", species)
    print("Cells:", adata.n_obs)
    print("Genes:", adata.n_vars)
    print("Cell types:", adata.obs["cell_type_reference"].nunique())
    print("Saved:", output_file)

print("\nSUCCESS: All six datasets processed!")