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

