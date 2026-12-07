"""
SCRIPT 26: PATHWAY-GENE MAPPING

Extracts the Ensembl genes contributing to significant
g:Profiler enrichment results using positional intersections.

Analyses:
    Human - Seurat
    Human - Pearson
    Mouse - Seurat
    Mouse - Pearson

Outputs:
    pathway_gene_associations.csv
    pathway_gene_mapping_validation.csv
"""

import ast
import json
from pathlib import Path

import pandas as pd


# --------------------------------------------------
# 1. PATHS
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE_DIR / "results" /
    "functional_enrichment_all_with_gene_metadata.csv"
)

METADATA_FILE = (
    BASE_DIR / "results" /
    "functional_enrichment_gene_metadata.json"
)

OUTPUT_FILE = (
    BASE_DIR / "results" /
    "pathway_gene_associations.csv"
)

VALIDATION_FILE = (
    BASE_DIR / "results" /
    "pathway_gene_mapping_validation.csv"
)

CHUNK_SIZE = 2000


# --------------------------------------------------
# 2. LOAD QUERY GENE METADATA
# --------------------------------------------------

print("\nSCRIPT 26: PATHWAY-GENE MAPPING")
print("=" * 60)

with open(METADATA_FILE, "r", encoding="utf-8") as file:
    metadata = json.load(file)

query_gene_sets = {}

for record in metadata["records"]:

    key = (record["species"], record["method"])

    mapping = (
        record["genes_metadata"]
        ["query"]["query_1"]["mapping"]
    )

    query_gene_sets[key] = list(mapping.keys())

    print(
        f"{record['species']} - {record['method']}: "
        f"{len(query_gene_sets[key])} accepted query genes"
    )


# --------------------------------------------------
# 3. PROCESS ENRICHMENT RESULTS
# --------------------------------------------------

if OUTPUT_FILE.exists():
    OUTPUT_FILE.unlink()

validation_records = []

total_pathways = 0
total_significant_pathways = 0
total_gene_associations = 0

first_chunk = True

reader = pd.read_csv(
    INPUT_FILE,
    chunksize=CHUNK_SIZE,
    low_memory=False
)

for chunk_number, chunk in enumerate(reader, start=1):

    associations = []

    for _, row in chunk.iterrows():

        total_pathways += 1

        if not row["significant"]:
            continue

        total_significant_pathways += 1

        key = (row["species"], row["method"])

        if key not in query_gene_sets:
            raise ValueError(
                f"Missing query metadata for {key}"
            )

        query_genes = query_gene_sets[key]

        try:
            intersections = ast.literal_eval(
                row["intersections"]
            )
        except (ValueError, SyntaxError):
            raise ValueError(
                f"Could not parse intersections: {row['native']}"
            )

        # Validate positional correspondence
        if len(query_genes) != len(intersections):
            raise ValueError(
                f"Position mismatch in {key}, "
                f"pathway {row['native']}"
            )

        contributing_genes = [
            (query_genes[i], evidence)
            for i, evidence in enumerate(intersections)
            if evidence
        ]

        # Validate against g:Profiler
        if len(contributing_genes) != int(
            row["intersection_size"]
        ):
            raise ValueError(
                f"Intersection size mismatch: "
                f"{row['native']} ({key})"
            )

        validation_records.append({
            "species": row["species"],
            "method": row["method"],
            "pathway_id": row["native"],
            "pathway_name": row["name"],
            "reported_intersection_size": int(
                row["intersection_size"]
            ),
            "extracted_gene_count": len(
                contributing_genes
            ),
            "validation_passed": True
        })

        # Create one record per pathway-gene association
        for gene_id, evidence_codes in contributing_genes:

            associations.append({
                "species": row["species"],
                "method": row["method"],
                "source": row["source"],
                "pathway_id": row["native"],
                "pathway_name": row["name"],
                "p_value": row["p_value"],
                "term_size": row["term_size"],
                "intersection_size": row["intersection_size"],
                "gene_ensembl_id": gene_id,
                "evidence_codes": ";".join(evidence_codes)
            })

    if associations:

        output_chunk = pd.DataFrame(associations)

        output_chunk.to_csv(
            OUTPUT_FILE,
            mode="w" if first_chunk else "a",
            header=first_chunk,
            index=False
        )

        first_chunk = False

        total_gene_associations += len(associations)

    print(
        f"Processed chunk {chunk_number} | "
        f"Pathways processed: {total_pathways} | "
        f"Gene associations: {total_gene_associations}"
    )


# --------------------------------------------------
# 4. SAVE VALIDATION SUMMARY
# --------------------------------------------------

validation_df = pd.DataFrame(validation_records)

validation_df.to_csv(
    VALIDATION_FILE,
    index=False
)


# --------------------------------------------------
# 5. FINAL SUMMARY
# --------------------------------------------------

print("\n" + "=" * 60)
print("SCRIPT 26 COMPLETED")
print("=" * 60)

print(f"Total pathways processed: {total_pathways}")

print(
    f"Significant pathways processed: "
    f"{total_significant_pathways}"
)

print(
    f"Total pathway-gene associations: "
    f"{total_gene_associations}"
)

print(
    f"Validated pathway records: "
    f"{len(validation_df)}"
)

print(
    f"All validations passed: "
    f"{validation_df['validation_passed'].all()}"
)

print("\nOutput files:")
print(OUTPUT_FILE)
print(VALIDATION_FILE)

print("\nNext step: inspect pathway-gene associations.")