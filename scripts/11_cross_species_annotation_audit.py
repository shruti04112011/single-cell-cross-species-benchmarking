from pathlib import Path
import scanpy as sc
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

all_data = []

files = sorted(DATA_DIR.glob("*.h5ad"))

for file in files:

    adata = sc.read_h5ad(file)

    df = adata.obs[
        ["species", "cell_type_reference"]
    ].copy()

    df["sample"] = file.stem

    all_data.append(df)

combined = pd.concat(all_data, ignore_index=True)

# Identify cell types in each species
human_types = set(
    combined.loc[
        combined["species"] == "human",
        "cell_type_reference"
    ].unique()
)

mouse_types = set(
    combined.loc[
        combined["species"] == "mouse",
        "cell_type_reference"
    ].unique()
)

# Exact matches
shared_exact = sorted(human_types & mouse_types)

human_only = sorted(human_types - mouse_types)
mouse_only = sorted(mouse_types - human_types)

# Identify possible matches ignoring capitalization
human_lower = {x.lower(): x for x in human_types}
mouse_lower = {x.lower(): x for x in mouse_types}

case_insensitive_matches = []

for key in sorted(set(human_lower) & set(mouse_lower)):

    if human_lower[key] != mouse_lower[key]:

        case_insensitive_matches.append(
            (human_lower[key], mouse_lower[key])
        )

print("\n========== CROSS-SPECIES ANNOTATION AUDIT ==========")

print("\nHuman cell types:")
print(sorted(human_types))

print("\nMouse cell types:")
print(sorted(mouse_types))

print("\nExactly shared cell types:")
print(shared_exact)

print("\nHuman-specific annotations:")
print(human_only)

print("\nMouse-specific annotations:")
print(mouse_only)

print("\nPossible capitalization differences:")
print(case_insensitive_matches)

# Save audit results
audit = pd.DataFrame({
    "exact_shared_cell_types": pd.Series(shared_exact),
    "human_specific_cell_types": pd.Series(human_only),
    "mouse_specific_cell_types": pd.Series(mouse_only)
})

audit.to_csv(
    RESULTS_DIR / "cross_species_annotation_audit.csv",
    index=False
)

print("\nAudit saved successfully!")
