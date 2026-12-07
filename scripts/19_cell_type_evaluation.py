# ============================================================
# SCRIPT 19: CELL-TYPE-LEVEL CLUSTERING EVALUATION
# ============================================================
#
# Objective:
# Evaluate how well the four clustering strategies preserve
# individual reference cell types.
#
# Conditions:
# 1. Seurat HVGs + Log-normalized expression
# 2. Pearson HVGs + Log-normalized expression
# 3. Seurat HVGs + Pearson residuals
# 4. Pearson HVGs + Pearson residuals
#
# Evaluation:
# - Cluster purity
# - Cell-type-specific cluster distribution
# - Dominant cluster fraction
# - Normalized entropy
# - Confusion matrices
#
# Reference annotations are dataset-provided annotations,
# not independent biological ground truth.
# ============================================================

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

from scipy.stats import entropy
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics import normalized_mutual_info_score
from sklearn.metrics import silhouette_score

warnings.filterwarnings("ignore", category=UserWarning)


# ============================================================
# 1. FIND PROJECT DIRECTORY AUTOMATICALLY
# ============================================================

current = Path(__file__).resolve()

PROJECT_DIR = None

for parent in current.parents:
    if (
        (parent / "data" / "processed").exists()
        and (parent / "results").exists()
    ):
        PROJECT_DIR = parent
        break

if PROJECT_DIR is None:
    raise FileNotFoundError(
        "Could not locate project directory containing "
        "'data/processed' and 'results'."
    )

DATA_DIR = PROJECT_DIR / "data" / "processed"
RESULTS_DIR = PROJECT_DIR / "results"
FIGURES_DIR = PROJECT_DIR / "figures"

RESULTS_DIR.mkdir(exist_ok=True)
FIGURES_DIR.mkdir(exist_ok=True)

HVG_FILE = RESULTS_DIR / "hvg_gene_selections.csv"

if not HVG_FILE.exists():
    raise FileNotFoundError(
        f"HVG selection file not found: {HVG_FILE}"
    )

print("=" * 70)
print("SCRIPT 19: CELL-TYPE-LEVEL CLUSTERING EVALUATION")
print("=" * 70)

print(f"Project directory: {PROJECT_DIR}")


# ============================================================
# 2. LOAD HVG SELECTIONS
# ============================================================

hvg_df = pd.read_csv(HVG_FILE)

print("\nHVG FILE COLUMNS:")
print(hvg_df.columns.tolist())


# Identify columns in the HVG selection file.

def find_column(dataframe, possible_names):

    for column in dataframe.columns:

        if column.lower().strip() in possible_names:
            return column

    return None


sample_col = find_column(
    hvg_df,
    {"sample", "sample_id", "gsm", "sample_name"}
)

method_col = find_column(
    hvg_df,
    {"method", "hvg_method", "selection_method"}
)

gene_col = find_column(
    hvg_df,
    {"gene", "gene_name", "gene_symbol", "feature"}
)

if sample_col is None or method_col is None or gene_col is None:

    raise ValueError(
        "\nCould not identify the sample, method and gene columns "
        "in hvg_gene_selections.csv.\n"
        f"Available columns: {hvg_df.columns.tolist()}\n"
        "Please share these column names so the script can be adapted."
    )


hvg_df[sample_col] = hvg_df[sample_col].astype(str)

hvg_df[method_col] = (
    hvg_df[method_col]
    .astype(str)
    .str.lower()
    .str.strip()
)

print("\nHVG selection records:", len(hvg_df))


# ============================================================
# 3. IDENTIFY HVGs FOR EACH SAMPLE AND METHOD
# ============================================================

def get_hvgs(sample_id, method):

    subset = hvg_df[
        (hvg_df[sample_col] == sample_id)
        &
        (hvg_df[method_col].str.contains(method, regex=False))
    ]

    genes = subset[gene_col].dropna().astype(str).tolist()

    if len(genes) == 0:

        raise ValueError(
            f"No {method} HVGs found for sample {sample_id}."
        )

    return list(dict.fromkeys(genes))


# ============================================================
# 4. DEFINE EXPERIMENTAL CONDITIONS
# ============================================================

conditions = [
    ("Seurat", "Log-normalized"),
    ("Pearson", "Log-normalized"),
    ("Seurat", "Pearson-residuals"),
    ("Pearson", "Pearson-residuals"),
]


# ============================================================
# 5. NORMALIZATION AND CLUSTERING
# ============================================================

def prepare_data(adata, genes, representation):

    adata = adata.copy()

    # Retain only genes selected by the HVG method.

    genes = [
        gene for gene in genes
        if gene in adata.var_names
    ]

    if len(genes) < 2:

        raise ValueError(
            "Insufficient overlapping HVGs."
        )

    adata = adata[:, genes].copy()

    # Restore raw counts before normalization.

    adata.X = adata.layers["counts"].copy()

    if representation == "Log-normalized":

        sc.pp.normalize_total(
            adata,
            target_sum=10000
        )

        sc.pp.log1p(adata)

    elif representation == "Pearson-residuals":

        sc.experimental.pp.normalize_pearson_residuals(
            adata,
            theta=100,
            inplace=True
        )

    return adata


def perform_clustering(adata):

    n_pcs = min(
        30,
        adata.n_vars - 1,
        adata.n_obs - 1
    )

    if n_pcs < 2:

        raise ValueError(
            "Not enough cells or genes for PCA."
        )

    sc.pp.scale(
        adata,
        max_value=10
    )

    sc.tl.pca(
        adata,
        n_comps=n_pcs,
        svd_solver="arpack",
        random_state=42
    )

    sc.pp.neighbors(
        adata,
        n_neighbors=15,
        n_pcs=n_pcs,
        random_state=42
    )

    sc.tl.leiden(
        adata,
        resolution=0.5,
        random_state=42,
        flavor="leidenalg"
    )

    return adata


# ============================================================
# 6. CELL-TYPE EVALUATION
# ============================================================

def evaluate_cell_types(
    reference,
    predicted,
    sample_id,
    species,
    hvg_method,
    representation
):

    reference = pd.Series(reference).astype(str)
    predicted = pd.Series(predicted).astype(str)

    table = pd.crosstab(
        reference,
        predicted
    )

    total_cells = len(reference)

    records = []

    for cell_type in table.index:

        row = table.loc[cell_type]

        cell_count = int(row.sum())

        cluster_count = int((row > 0).sum())

        dominant_cluster = int(row.max())

        dominant_fraction = (
            dominant_cluster / cell_count
            if cell_count > 0 else np.nan
        )

        dominant_purity = (
            dominant_cluster / table[row.idxmax()].sum()
            if cell_count > 0 else np.nan
        )

        proportions = (
            row[row > 0].values / cell_count
        )

        if cluster_count > 1:

            normalized_entropy = (
                entropy(proportions)
                / np.log(cluster_count)
            )

        else:

            normalized_entropy = 0.0

        records.append({

            "sample": sample_id,
            "species": species,

            "hvg_method": hvg_method,
            "representation": representation,

            "cell_type": cell_type,

            "cell_count": cell_count,

            "clusters_containing_cell_type": cluster_count,

            "dominant_cluster_fraction": dominant_fraction,

            "dominant_cluster_purity": dominant_purity,

            "normalized_entropy": normalized_entropy,

            "rare_cell_type": cell_count <= 50

        })

    return pd.DataFrame(records), table


# ============================================================
# 7. CLUSTER PURITY
# ============================================================

def calculate_cluster_purity(
    reference,
    predicted,
    sample_id,
    species,
    hvg_method,
    representation
):

    dataframe = pd.DataFrame({

        "reference": reference,
        "cluster": predicted

    })

    records = []

    for cluster in sorted(
        dataframe["cluster"].unique()
    ):

        subset = dataframe[
            dataframe["cluster"] == cluster
        ]

        counts = subset["reference"].value_counts()

        dominant_type = counts.index[0]

        purity = counts.iloc[0] / len(subset)

        records.append({

            "sample": sample_id,
            "species": species,

            "hvg_method": hvg_method,
            "representation": representation,

            "cluster": cluster,

            "cluster_size": len(subset),

            "dominant_reference_cell_type": dominant_type,

            "cluster_purity": purity

        })

    return pd.DataFrame(records)


# ============================================================
# 8. PROCESS ALL SIX SAMPLES
# ============================================================

cell_type_results = []
cluster_purity_results = []
confusion_matrices = []
overall_results = []

processed_files = sorted(
    DATA_DIR.glob("*.h5ad")
)

if len(processed_files) == 0:

    raise FileNotFoundError(
        f"No .h5ad files found in {DATA_DIR}"
    )


for file in processed_files:

    print("\n" + "=" * 65)
    print("PROCESSING:", file.name)
    print("=" * 65)

    sample_id = file.stem

    adata_original = sc.read_h5ad(file)

    species = str(
        adata_original.obs["species"].iloc[0]
    )

    reference = (
        adata_original.obs["cell_type_reference"]
        .astype(str)
        .values
    )

    print("Species:", species)
    print("Cells:", adata_original.n_obs)

    for hvg_method, representation in conditions:

        print("\n------------------------------------------")

        print(
            f"Condition: {hvg_method} HVGs + "
            f"{representation}"
        )

        genes = get_hvgs(
            sample_id,
            hvg_method.lower()
        )

        print("Selected HVGs:", len(genes))

        adata = prepare_data(
            adata_original,
            genes,
            representation
        )

        adata = perform_clustering(adata)

        predicted = (
            adata.obs["leiden"]
            .astype(str)
            .values
        )

        # Overall evaluation.

        ari = adjusted_rand_score(
            reference,
            predicted
        )

        nmi = normalized_mutual_info_score(
            reference,
            predicted
        )

        silhouette = silhouette_score(
            adata.obsm["X_pca"],
            predicted
        )

        print("Number of clusters:", len(np.unique(predicted)))
        print(f"ARI: {ari:.4f}")
        print(f"NMI: {nmi:.4f}")
        print(f"Silhouette: {silhouette:.4f}")

        overall_results.append({

            "sample": sample_id,
            "species": species,

            "hvg_method": hvg_method,
            "representation": representation,

            "n_clusters": len(np.unique(predicted)),

            "ARI": ari,
            "NMI": nmi,
            "silhouette_score": silhouette

        })

        # Cell-type-specific evaluation.

        cell_results, confusion = evaluate_cell_types(
            reference,
            predicted,
            sample_id,
            species,
            hvg_method,
            representation
        )

        cell_type_results.append(cell_results)

        confusion_matrices.append({

            "sample": sample_id,
            "species": species,

            "hvg_method": hvg_method,
            "representation": representation,

            "matrix": confusion

        })

        # Cluster purity.

        purity_results = calculate_cluster_purity(
            reference,
            predicted,
            sample_id,
            species,
            hvg_method,
            representation
        )

        cluster_purity_results.append(purity_results)


        # Save confusion matrix.

        condition_name = (
            f"{sample_id}_{hvg_method}_"
            f"{representation}"
        ).replace("-", "_").replace(" ", "_")

        confusion.to_csv(
            RESULTS_DIR /
            f"confusion_matrix_{condition_name}.csv"
        )


        # Save confusion matrix heatmap.

        fig, ax = plt.subplots(
            figsize=(12, 8)
        )

        image = ax.imshow(
            confusion.values,
            aspect="auto",
            cmap="Blues"
        )

        ax.set_xticks(
            range(len(confusion.columns))
        )

        ax.set_xticklabels(
            confusion.columns,
            rotation=45
        )

        ax.set_yticks(
            range(len(confusion.index))
        )

        ax.set_yticklabels(
            confusion.index
        )

        ax.set_xlabel("Predicted cluster")

        ax.set_ylabel("Reference cell type")

        ax.set_title(
            f"{sample_id}: {hvg_method} HVGs + "
            f"{representation}"
        )

        fig.colorbar(
            image,
            ax=ax,
            label="Number of cells"
        )

        plt.tight_layout()

        plt.savefig(
            FIGURES_DIR /
            f"confusion_heatmap_{condition_name}.png",
            dpi=300
        )

        plt.close(fig)

        del adata


# ============================================================
# 9. COMBINE RESULTS
# ============================================================

overall_df = pd.DataFrame(
    overall_results
)

cell_type_df = pd.concat(
    cell_type_results,
    ignore_index=True
)

cluster_purity_df = pd.concat(
    cluster_purity_results,
    ignore_index=True
)


# ============================================================
# 10. SAVE RESULTS
# ============================================================

overall_df.to_csv(
    RESULTS_DIR / "cell_type_overall_metrics.csv",
    index=False
)

cell_type_df.to_csv(
    RESULTS_DIR / "cell_type_detailed_evaluation.csv",
    index=False
)

cluster_purity_df.to_csv(
    RESULTS_DIR / "cluster_purity_evaluation.csv",
    index=False
)


# ============================================================
# 11. SPECIES-LEVEL DESCRIPTIVE SUMMARY
# ============================================================

species_summary = (
    overall_df
    .groupby(
        ["species", "hvg_method", "representation"]
    )[
        ["ARI", "NMI", "silhouette_score"]
    ]
    .mean()
    .reset_index()
)

species_summary.to_csv(
    RESULTS_DIR / "cell_type_species_summary.csv",
    index=False
)


# ============================================================
# 12. FINAL REPORT
# ============================================================

print("\n")
print("=" * 70)
print("SCRIPT 19 COMPLETED")
print("=" * 70)

print("\nOVERALL RESULTS:")

print(
    overall_df.to_string(index=False)
)

print("\nSPECIES-LEVEL DESCRIPTIVE SUMMARY:")

print(
    species_summary.to_string(index=False)
)

print("\nCELL-TYPE EVALUATION RECORDS:")
print(len(cell_type_df))

print("\nCLUSTER PURITY RECORDS:")
print(len(cluster_purity_df))

print("\nOUTPUT FILES SAVED IN:")
print(RESULTS_DIR)

print("\nEXPECTED EXPERIMENTAL CONDITIONS:")
print(len(overall_df))

print("\n" + "=" * 70)
print("CELL-TYPE EVALUATION FINISHED SUCCESSFULLY")
print("=" * 70)