"""
Script 24: Functional Enrichment Analysis with Gene-Level Metadata

Purpose
-------
Identify biological processes and pathways associated with consistently
selected human-mouse one-to-one ortholog pairs, while preserving the
g:Profiler metadata needed to map pathway intersections back to query genes.

Outputs
-------
1. results/functional_enrichment_all_with_gene_metadata.csv
   Enrichment terms returned by g:Profiler.

2. results/functional_enrichment_gene_metadata.json
   For each species/method request, stores:
   - the exact ordered query Ensembl IDs sent to g:Profiler
   - the genes_metadata section returned by g:Profiler
   - the full g:Profiler meta object for traceability

3. results/functional_enrichment_metadata_with_gene_metadata.csv
   Request-level analysis metadata.

IMPORTANT
---------
This script makes four g:Profiler API requests. It does NOT overwrite the
previous functional_enrichment_all.csv or functional_enrichment_metadata.csv.
"""

from pathlib import Path
from datetime import datetime, timezone
import json

import pandas as pd
import scanpy as sc
import requests


# ============================================================
# 1. PROJECT PATHS
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = PROJECT_DIR / "data" / "processed"
RESULTS_DIR = PROJECT_DIR / "results"
FIGURES_DIR = PROJECT_DIR / "figures"

ORTHOLOG_FILE = RESULTS_DIR / "human_mouse_ortholog_mapping_all.csv"
CONSERVED_FILE = RESULTS_DIR / "consistently_selected_ortholog_pairs.csv"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. ANALYSIS CONFIGURATION
# ============================================================

GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"

ORGANISMS = {
    "Human": "hsapiens",
    "Mouse": "mmusculus",
}

METHODS = ["Seurat", "Pearson"]

ENRICHMENT_SOURCES = [
    "GO:BP",
    "GO:MF",
    "GO:CC",
    "KEGG",
    "REAC",
]

FDR_THRESHOLD = 0.05

# Exploratory selection threshold used in Script 23.
MINIMUM_FREQUENCY = 0.50

# New output names deliberately preserve the older Script 24 outputs.
ENRICHMENT_OUTPUT = RESULTS_DIR / "functional_enrichment_all_with_gene_metadata.csv"
GENE_METADATA_OUTPUT = RESULTS_DIR / "functional_enrichment_gene_metadata.json"
ANALYSIS_METADATA_OUTPUT = RESULTS_DIR / "functional_enrichment_metadata_with_gene_metadata.csv"


print("=" * 70)
print("SCRIPT 24: FUNCTIONAL ENRICHMENT WITH GENE-LEVEL METADATA")
print("=" * 70)

print("\nProject directory:", PROJECT_DIR)
print("Processed data directory:", DATA_DIR)
print("Results directory:", RESULTS_DIR)


# ============================================================
# 3. LOAD INPUT FILES
# ============================================================

if not ORTHOLOG_FILE.exists():
    raise FileNotFoundError(f"Ortholog mapping file not found: {ORTHOLOG_FILE}")

if not CONSERVED_FILE.exists():
    raise FileNotFoundError(f"Conserved ortholog pairs file not found: {CONSERVED_FILE}")

print("\nLoading ortholog mapping data...")
orthologs = pd.read_csv(ORTHOLOG_FILE)
print("Ortholog mapping records:", len(orthologs))

print("\nLoading consistently selected ortholog pairs...")
conserved = pd.read_csv(CONSERVED_FILE)
print("Conserved ortholog records:", len(conserved))


# ============================================================
# 4. FILTER ONE-TO-ONE ORTHOLOGS
# ============================================================

required_ortholog_columns = [
    "mmusculus_homolog_orthology_type",
    "ensembl_gene_id",
    "external_gene_name",
    "mmusculus_homolog_ensembl_gene",
    "mmusculus_homolog_associated_gene_name",
]

missing_columns = [c for c in required_ortholog_columns if c not in orthologs.columns]
if missing_columns:
    raise KeyError(f"Missing required columns in ortholog mapping file: {missing_columns}")

one_to_one = orthologs[
    orthologs["mmusculus_homolog_orthology_type"] == "ortholog_one2one"
].copy()

one_to_one = one_to_one.dropna(
    subset=[
        "ensembl_gene_id",
        "external_gene_name",
        "mmusculus_homolog_ensembl_gene",
        "mmusculus_homolog_associated_gene_name",
    ]
)

print("\nOne-to-one ortholog relationships:", len(one_to_one))


# ============================================================
# 5. CHECK CONSERVED GENE PAIRS
# ============================================================

required_conserved_columns = ["method", "pair_id", "human_gene", "mouse_gene"]
missing_columns = [c for c in required_conserved_columns if c not in conserved.columns]
if missing_columns:
    raise KeyError(f"Missing required columns in conserved pairs file: {missing_columns}")

print("\nConserved ortholog pairs by method:")
print(conserved.groupby("method")["pair_id"].nunique())


# ============================================================
# 6. BUILD SPECIES-SPECIFIC BACKGROUND GENE SETS
# ============================================================

print("\nBuilding species-specific background gene sets...")

if not DATA_DIR.exists():
    raise FileNotFoundError(f"Processed data directory not found: {DATA_DIR}")

h5ad_files = sorted(DATA_DIR.glob("*.h5ad"))
if not h5ad_files:
    raise FileNotFoundError(f"No .h5ad files found in {DATA_DIR}")

human_genes = set()
mouse_genes = set()

for file_path in h5ad_files:
    print("\nReading:", file_path.name)
    adata = sc.read_h5ad(file_path)

    if "species" not in adata.obs.columns:
        raise KeyError(f"'species' column not found in adata.obs for {file_path.name}")

    species_values = adata.obs["species"].unique().tolist()

    if len(species_values) != 1:
        raise ValueError(
            f"Unexpected species values in {file_path.name}: {species_values}"
        )

    species = str(species_values[0]).lower()
    genes = set(adata.var_names.astype(str))

    if species == "human":
        human_genes.update(genes)
    elif species == "mouse":
        mouse_genes.update(genes)
    else:
        raise ValueError(f"Unknown species '{species}' in {file_path.name}")

    print("Species:", species)
    print("Genes:", len(genes))

print("\nTotal unique human genes:", len(human_genes))
print("Total unique mouse genes:", len(mouse_genes))


# ============================================================
# 7. RESTRICT BACKGROUNDS TO UNAMBIGUOUS ONE-TO-ONE ORTHOLOGS
# ============================================================

def create_gene_id_map(dataframe, symbol_column, ensembl_column):
    """
    Create a symbol-to-Ensembl-ID mapping.

    Symbols mapping to more than one Ensembl ID are excluded to avoid
    ambiguous symbol-to-ID conversion.
    """
    mapping = dataframe[[symbol_column, ensembl_column]].dropna().drop_duplicates()

    counts = mapping.groupby(symbol_column)[ensembl_column].nunique()
    unambiguous_symbols = counts[counts == 1].index

    mapping = mapping[mapping[symbol_column].isin(unambiguous_symbols)]

    return dict(zip(mapping[symbol_column], mapping[ensembl_column]))


human_id_map = create_gene_id_map(
    one_to_one,
    "external_gene_name",
    "ensembl_gene_id",
)

mouse_id_map = create_gene_id_map(
    one_to_one,
    "mmusculus_homolog_associated_gene_name",
    "mmusculus_homolog_ensembl_gene",
)

human_background = {
    human_id_map[gene]
    for gene in human_genes
    if gene in human_id_map
}

mouse_background = {
    mouse_id_map[gene]
    for gene in mouse_genes
    if gene in mouse_id_map
}

print("\nBackground gene sets constructed.")
print("Human background Ensembl IDs:", len(human_background))
print("Mouse background Ensembl IDs:", len(mouse_background))


# ============================================================
# 8. PREPARE SPECIES- AND METHOD-SPECIFIC QUERY SETS
# ============================================================

print("\nPreparing enrichment query gene sets...")

query_sets = {}

for method in METHODS:
    method_data = conserved[conserved["method"] == method].copy()

    human_query_symbols = set(method_data["human_gene"].dropna().astype(str))
    mouse_query_symbols = set(method_data["mouse_gene"].dropna().astype(str))

    human_query = {
        human_id_map[gene]
        for gene in human_query_symbols
        if gene in human_id_map and human_id_map[gene] in human_background
    }

    mouse_query = {
        mouse_id_map[gene]
        for gene in mouse_query_symbols
        if gene in mouse_id_map and mouse_id_map[gene] in mouse_background
    }

    # Sorting is important: this exact order is stored and later used to
    # map the positional g:Profiler intersections metadata back to genes.
    query_sets[("Human", method)] = sorted(human_query)
    query_sets[("Mouse", method)] = sorted(mouse_query)

    print(f"\n{method}:")
    print("Human query genes:", len(human_query))
    print("Mouse query genes:", len(mouse_query))


# ============================================================
# 9. VALIDATE QUERY AND BACKGROUND SETS
# ============================================================

for (species, method), query in query_sets.items():
    background = human_background if species == "Human" else mouse_background

    if not query:
        raise ValueError(f"{species} {method}: query gene set is empty.")

    if not set(query).issubset(background):
        raise ValueError(
            f"{species} {method}: query contains genes outside its background."
        )

    print(
        f"{species} | {method}: "
        f"{len(query)} query genes / {len(background)} background genes"
    )

print("\nAll four query sets passed validation.")


# ============================================================
# 10. RUN FUNCTIONAL ENRICHMENT AND PRESERVE GENE METADATA
# ============================================================

print("\n" + "=" * 70)
print("STARTING FUNCTIONAL ENRICHMENT ANALYSIS")
print("=" * 70)

all_enrichment_results = []
analysis_metadata = []
gene_metadata_records = []

session = requests.Session()
session.headers.update({"Content-Type": "application/json"})

for species in ["Human", "Mouse"]:
    organism = ORGANISMS[species]

    background = (
        sorted(human_background)
        if species == "Human"
        else sorted(mouse_background)
    )

    for method in METHODS:
        query = query_sets[(species, method)]

        print("\n" + "-" * 60)
        print(f"Species: {species}")
        print(f"Method: {method}")
        print(f"Query genes: {len(query)}")
        print(f"Background genes: {len(background)}")

        payload = {
            "organism": organism,
            "query": query,
            "sources": ENRICHMENT_SOURCES,
            "user_threshold": FDR_THRESHOLD,
            "significance_threshold_method": "fdr",
            "domain_scope": "custom",
            "background": background,
            "all_results": True,
        }

        try:
            response = session.post(
                GPROFILER_URL,
                json=payload,
                timeout=120,
            )
            response.raise_for_status()

            result_json = response.json()

            if not isinstance(result_json, dict):
                raise ValueError("Unexpected g:Profiler response: expected a JSON object.")

            enrichment_data = result_json.get("result", [])
            api_meta = result_json.get("meta", {})

            if not isinstance(api_meta, dict):
                api_meta = {}

            # Store the exact query order and the complete genes_metadata
            # object. This is essential because the intersections field
            # contains positional evidence-code lists, not gene symbols.
            genes_metadata = api_meta.get("genes_metadata", {})

            gene_metadata_records.append(
                {
                    "species": species,
                    "organism": organism,
                    "method": method,
                    "query_name": "query_1",
                    "query_gene_ids_in_order": query,
                    "genes_metadata": genes_metadata,
                    "full_api_meta": api_meta,
                }
            )

            if not genes_metadata:
                print(
                    "WARNING: genes_metadata was not present in the API "
                    "response metadata for this request."
                )
            else:
                print("Gene metadata preserved.")

            if enrichment_data:
                enrichment_df = pd.DataFrame(enrichment_data)
                enrichment_df["species"] = species
                enrichment_df["method"] = method
                all_enrichment_results.append(enrichment_df)

                significant_count = (
                    int(enrichment_df["significant"].fillna(False).astype(bool).sum())
                    if "significant" in enrichment_df.columns
                    else "Not available"
                )

                print("Returned enrichment terms:", len(enrichment_df))
                print("Significant terms:", significant_count)
            else:
                print("No enrichment terms returned.")

            analysis_metadata.append(
                {
                    "species": species,
                    "organism": organism,
                    "method": method,
                    "query_size": len(query),
                    "background_size": len(background),
                    "returned_terms": len(enrichment_data),
                    "api_status": response.status_code,
                    "genes_metadata_present": bool(genes_metadata),
                    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                }
            )

            print("API request completed successfully.")

        except (requests.exceptions.RequestException, ValueError) as error:
            print("API request or response processing failed:", error)

            analysis_metadata.append(
                {
                    "species": species,
                    "organism": organism,
                    "method": method,
                    "query_size": len(query),
                    "background_size": len(background),
                    "returned_terms": 0,
                    "api_status": "FAILED",
                    "genes_metadata_present": False,
                    "error": str(error),
                    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                }
            )


# ============================================================
# 11. SAVE ENRICHMENT RESULTS
# ============================================================

if all_enrichment_results:
    final_results = pd.concat(all_enrichment_results, ignore_index=True)
    final_results.to_csv(ENRICHMENT_OUTPUT, index=False)

    print("\nCombined enrichment results saved:")
    print(ENRICHMENT_OUTPUT)
    print("Total enrichment records:", len(final_results))
else:
    print("\nNo enrichment results were returned. No enrichment CSV was written.")


# ============================================================
# 12. SAVE GENE METADATA AND EXACT QUERY ORDER
# ============================================================

metadata_payload = {
    "script": "24_functional_enrichment_with_gene_metadata.py",
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "gprofiler_url": GPROFILER_URL,
    "organisms": ORGANISMS,
    "methods": METHODS,
    "sources": ENRICHMENT_SOURCES,
    "fdr_threshold": FDR_THRESHOLD,
    "selection_frequency_threshold_from_script_23": MINIMUM_FREQUENCY,
    "records": gene_metadata_records,
}

with open(GENE_METADATA_OUTPUT, "w", encoding="utf-8") as json_file:
    json.dump(metadata_payload, json_file, indent=2)

print("\nGene metadata and query order saved:")
print(GENE_METADATA_OUTPUT)

analysis_metadata_df = pd.DataFrame(analysis_metadata)
analysis_metadata_df.to_csv(ANALYSIS_METADATA_OUTPUT, index=False)

print("\nAnalysis metadata saved:")
print(ANALYSIS_METADATA_OUTPUT)


# ============================================================
# 13. FINAL VALIDATION
# ============================================================

print("\n" + "=" * 70)
print("FINAL VALIDATION")
print("=" * 70)

print("Successful API requests:", sum(
    1 for item in analysis_metadata if item.get("api_status") == 200
))
print("Gene metadata records saved:", len(gene_metadata_records))

for item in gene_metadata_records:
    print(
        item["species"],
        item["method"],
        "| query IDs:", len(item["query_gene_ids_in_order"]),
        "| genes_metadata present:", bool(item["genes_metadata"]),
    )

print("\nPrevious files were not overwritten:")
print(RESULTS_DIR / "functional_enrichment_all.csv")
print(RESULTS_DIR / "functional_enrichment_metadata.csv")

print("\nSCRIPT 24 FINISHED.")
