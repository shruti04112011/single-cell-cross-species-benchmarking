# ============================================================
# SCRIPT 22: HUMAN-MOUSE ORTHOLOG MAPPING
# ============================================================

import pandas as pd
from pathlib import Path
from pybiomart import Server
from datetime import datetime, timezone

print("=" * 70)
print("SCRIPT 22: HUMAN-MOUSE ORTHOLOG MAPPING")
print("=" * 70)

# ------------------------------------------------------------
# STEP 1: PATHS
# ------------------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent

INPUT_FILE = ROOT / "results" / "hvg_gene_selections.csv"

RESULTS_DIR = ROOT / "results"

RESULTS_DIR.mkdir(exist_ok=True)

# ------------------------------------------------------------
# STEP 2: LOAD HVG DATA
# ------------------------------------------------------------

print("\nSTEP 1: LOADING HVG DATA")

hvg = pd.read_csv(INPUT_FILE)

hvg["species"] = hvg["species"].str.strip().str.lower()
hvg["gene"] = hvg["gene"].astype(str).str.strip()

human_genes = set(
    hvg.loc[hvg["species"] == "human", "gene"].dropna()
)

mouse_genes = set(
    hvg.loc[hvg["species"] == "mouse", "gene"].dropna()
)

print("Human unique HVGs:", len(human_genes))
print("Mouse unique HVGs:", len(mouse_genes))

# ------------------------------------------------------------
# STEP 3: CONNECT TO ENSEMBL BIOMART
# ------------------------------------------------------------

print("\nSTEP 2: CONNECTING TO ENSEMBL BIOMART")

server = Server(host="http://www.ensembl.org")

mart = server.marts["ENSEMBL_MART_ENSEMBL"]

dataset = mart.datasets["hsapiens_gene_ensembl"]

print("Connected to human Ensembl gene dataset.")

# ------------------------------------------------------------
# STEP 4: RETRIEVE HUMAN-MOUSE ORTHOLOGS
# ------------------------------------------------------------

print("\nSTEP 3: DOWNLOADING HUMAN-MOUSE ORTHOLOGS")

attributes = [
    "ensembl_gene_id",
    "external_gene_name",
    "mmusculus_homolog_ensembl_gene",
    "mmusculus_homolog_associated_gene_name",
    "mmusculus_homolog_orthology_type",
    "mmusculus_homolog_orthology_confidence",
    "mmusculus_homolog_perc_id"
]

orthologs = dataset.query(
    attributes=attributes,
    use_attr_names=True
)

print("Retrieved orthology records:", len(orthologs))

print("\nAvailable columns:")
print(orthologs.columns.tolist())

# ------------------------------------------------------------
# STEP 5: CLEAN ORTHOLOG TABLE
# ------------------------------------------------------------

print("\nSTEP 4: CLEANING ORTHOLOG RECORDS")

orthologs = orthologs.dropna(
    subset=[
        "ensembl_gene_id",
        "mmusculus_homolog_ensembl_gene"
    ]
).copy()

orthologs["external_gene_name"] = (
    orthologs["external_gene_name"].fillna("").str.strip()
)

orthologs["mmusculus_homolog_associated_gene_name"] = (
    orthologs[
        "mmusculus_homolog_associated_gene_name"
    ].fillna("").str.strip()
)

orthologs = orthologs.drop_duplicates()

print("Valid ortholog relationships:", len(orthologs))

# ------------------------------------------------------------
# STEP 6: IDENTIFY HVG-RELATED ORTHOLOGS
# ------------------------------------------------------------

print("\nSTEP 5: MATCHING ORTHOLOGS WITH HVG SELECTIONS")

human_hvg_matches = orthologs[
    orthologs["external_gene_name"].isin(human_genes)
].copy()

mouse_hvg_matches = orthologs[
    orthologs[
        "mmusculus_homolog_associated_gene_name"
    ].isin(mouse_genes)
].copy()

hvg_related = pd.concat(
    [human_hvg_matches, mouse_hvg_matches],
    ignore_index=True
).drop_duplicates()

print("Human HVG-related relationships:", len(human_hvg_matches))
print("Mouse HVG-related relationships:", len(mouse_hvg_matches))
print("Combined unique relationships:", len(hvg_related))

# ------------------------------------------------------------
# STEP 7: SAVE TABLES
# ------------------------------------------------------------

print("\nSTEP 6: SAVING RESULTS")

all_file = RESULTS_DIR / "human_mouse_ortholog_mapping_all.csv"

hvg_file = RESULTS_DIR / "human_mouse_ortholog_mapping_hvg.csv"

orthologs.to_csv(all_file, index=False)

hvg_related.to_csv(hvg_file, index=False)

# ------------------------------------------------------------
# STEP 8: ORTHOLOGY TYPE SUMMARY
# ------------------------------------------------------------

print("\nSTEP 7: ORTHOLOGY TYPE SUMMARY")

type_summary = (
    hvg_related["mmusculus_homolog_orthology_type"]
    .value_counts(dropna=False)
    .reset_index()
)

type_summary.columns = [
    "orthology_type",
    "relationship_count"
]

type_summary.to_csv(
    RESULTS_DIR / "ortholog_type_summary.csv",
    index=False
)

print(type_summary.to_string(index=False))

# ------------------------------------------------------------
# STEP 9: MAPPING COVERAGE
# ------------------------------------------------------------

print("\nSTEP 8: MAPPING COVERAGE")

mapped_human = set(
    hvg_related.loc[
        hvg_related["external_gene_name"].isin(human_genes),
        "external_gene_name"
    ]
)

mapped_mouse = set(
    hvg_related.loc[
        hvg_related[
            "mmusculus_homolog_associated_gene_name"
        ].isin(mouse_genes),
        "mmusculus_homolog_associated_gene_name"
    ]
)

unmapped_human = human_genes - mapped_human
unmapped_mouse = mouse_genes - mapped_mouse

coverage = pd.DataFrame([
    {
        "species": "Human",
        "total_unique_HVGs": len(human_genes),
        "mapped_HVGs": len(mapped_human),
        "unmapped_HVGs": len(unmapped_human),
        "mapping_coverage_percent":
            100 * len(mapped_human) / max(len(human_genes), 1)
    },
    {
        "species": "Mouse",
        "total_unique_HVGs": len(mouse_genes),
        "mapped_HVGs": len(mapped_mouse),
        "unmapped_HVGs": len(unmapped_mouse),
        "mapping_coverage_percent":
            100 * len(mapped_mouse) / max(len(mouse_genes), 1)
    }
])

coverage.to_csv(
    RESULTS_DIR / "ortholog_mapping_coverage.csv",
    index=False
)

print(coverage.to_string(index=False))

# ------------------------------------------------------------
# STEP 10: SAVE UNMAPPED GENES
# ------------------------------------------------------------

pd.DataFrame({
    "unmapped_human_gene": sorted(unmapped_human)
}).to_csv(
    RESULTS_DIR / "unmapped_human_HVGs.csv",
    index=False
)

pd.DataFrame({
    "unmapped_mouse_gene": sorted(unmapped_mouse)
}).to_csv(
    RESULTS_DIR / "unmapped_mouse_HVGs.csv",
    index=False
)

# ------------------------------------------------------------
# STEP 11: RECORD MAPPING METADATA
# ------------------------------------------------------------

metadata = f"""
Human-Mouse Ortholog Mapping
=================================

Resource: Ensembl BioMart
Host: http://www.ensembl.org
Query dataset: hsapiens_gene_ensembl
Retrieval date (UTC): {datetime.now(timezone.utc).isoformat()}

Human unique HVGs: {len(human_genes)}
Mouse unique HVGs: {len(mouse_genes)}

Retrieved orthology records: {len(orthologs)}
HVG-related relationships: {len(hvg_related)}

Human mapped HVGs: {len(mapped_human)}
Mouse mapped HVGs: {len(mapped_mouse)}

Human unmapped HVGs: {len(unmapped_human)}
Mouse unmapped HVGs: {len(unmapped_mouse)}

Note:
Mapping coverage is based on gene symbols in the HVG
selection file and the current Ensembl BioMart annotation.
It is not a measure of biological conservation.
"""

with open(
    RESULTS_DIR / "ortholog_mapping_metadata.txt",
    "w",
    encoding="utf-8"
) as f:
    f.write(metadata)

# ------------------------------------------------------------
# COMPLETION
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("SCRIPT 22 COMPLETED")
print("=" * 70)

print("\nGenerated files:")

print("- human_mouse_ortholog_mapping_all.csv")
print("- human_mouse_ortholog_mapping_hvg.csv")
print("- ortholog_type_summary.csv")
print("- ortholog_mapping_coverage.csv")
print("- unmapped_human_HVGs.csv")
print("- unmapped_mouse_HVGs.csv")
print("- ortholog_mapping_metadata.txt")

print("\nResults directory:", RESULTS_DIR)