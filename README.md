# Benchmarking Single-Cell RNA-seq Preprocessing Strategies for Robust Cell-Type Identification Across Species

## Project Overview

This independent computational biology project investigates how different preprocessing and feature-selection strategies influence single-cell RNA sequencing (scRNA-seq) analysis, clustering performance, and cross-species cell population comparisons.

Using publicly available human and mouse scRNA-seq datasets, the project implements a reproducible computational pipeline to evaluate preprocessing choices, identify highly variable genes, assess clustering consistency, and investigate functional relationships across species.

The project is inspired by the research objectives of ELIXIR BioHackathon Europe 2026, Project 23.

**This is an independent research initiative and is not an official ELIXIR contribution.**

## Research Objectives

- Process publicly available human and mouse scRNA-seq datasets.
- Perform quality control and preprocessing.
- Investigate highly variable gene (HVG) selection strategies.
- Compare Seurat-based and Pearson residual-based HVG selection.
- Evaluate clustering performance using quantitative metrics.
- Investigate cross-species gene correspondence and ortholog mapping.
- Perform functional enrichment and pathway-level analysis.
- Assess the robustness of cell population identification across analytical strategies.

## Dataset

The project uses publicly available single-cell RNA-seq data from:

- **GEO accession:** GSE84133
- **Species:** Human and Mouse
- **Data type:** Single-cell RNA sequencing

Raw and processed datasets are not included in this repository because of their size. Refer to `data/README.md` for dataset access and download instructions.

## Computational Methodology

The analysis pipeline includes:

1. Data loading and AnnData preparation.
2. Quality control and filtering.
3. Normalisation and preprocessing.
4. Highly variable gene selection.
5. Dimensionality reduction using PCA.
6. Neighbourhood graph construction.
7. Leiden clustering.
8. Clustering performance evaluation.
9. Cross-species ortholog mapping.
10. Functional enrichment and pathway analysis.

### Benchmarking Metrics

Clustering and analytical consistency are evaluated using:

- Adjusted Rand Index (ARI)
- Normalised Mutual Information (NMI)
- Silhouette Score

### HVG Selection

The project investigates alternative highly variable gene selection approaches, including:

- Seurat-based selection.
- Pearson residual-based selection.

## Technology Stack

| Category | Tools |
|---|---|
| Programming | Python |
| Single-cell analysis | Scanpy, AnnData |
| Data processing | Pandas, NumPy |
| Machine learning | Scikit-learn |
| Visualisation | Matplotlib |
| Functional analysis | g:Profiler |
| Development | VS Code, Jupyter Notebook |
| Version control | Git, GitHub |

## Repository Structure

```text
single-cell-cross-species-benchmarking/
│
├── data/
│   └── README.md
│
├── figures/
│
├── literature/
│
├── notebooks/
│
├── results/
│
├── scripts/
│
├── README.md
├── LICENSE
├── requirements.txt
├── requirements_freeze.txt
└── .gitignore
```

## Reproducibility

The analysis is organised into reusable Python scripts and supporting notebooks.

To reproduce the computational workflow:

1. Clone the repository.
2. Create a Python virtual environment.
3. Install the required dependencies.
4. Download the datasets using the instructions in `data/README.md`.
5. Execute the analysis scripts in their intended numerical order.

```bash
git clone https://github.com/shruti04112011/single-cell-cross-species-benchmarking.git

cd single-cell-cross-species-benchmarking

pip install -r requirements.txt
```

Note: Dataset files and large intermediate outputs are excluded from GitHub. Some analysis scripts may require additional configuration or dependencies depending on the dataset and execution environment.

## Research Significance

Reliable cell-type identification is important for interpreting cellular heterogeneity and comparing biological systems across species.

Differences in preprocessing, feature selection, and clustering can influence downstream biological interpretation. This project investigates these computational factors through a structured benchmarking workflow.

## Current Project Status

- Computational pipeline implemented.
- Human and mouse datasets incorporated into the analysis workflow.
- Alternative HVG selection strategies investigated.
- Clustering evaluation implemented.
- Cross-species gene mapping and functional enrichment analysis implemented.
- Results and visualisations organised in the repository.

Further validation, biological interpretation, and independent reproducibility assessment remain important next steps.

## Acknowledgement

Inspired by ELIXIR BioHackathon Europe 2026, Project 23.

This project is an independent computational research initiative.