# Scientific Literature Review

## Research Theme
Single-cell RNA-seq preprocessing and cross-species benchmarking.

## Paper 1
Title: Benchmarking cross-species single-cell RNA-seq
data integration methods: towards a cell type tree of life.

Year: 2025

Research focus:
Cross-species integration and biological conservation.

## Paper 2
Title: The current landscape and emerging challenges
of benchmarking single-cell methods.

Year: 2025

Research focus:
Existing benchmarking approaches and challenges.

## Paper 3
Title: A practical handbook on single-cell RNA sequencing
data quality control and downstream analysis.

Research focus:
Quality control and preprocessing.

## Paper 4
Title: Single-cell RNA-seq data normalization:
A benchmarking study.

Year: 2025

Research focus:
Comparison of normalization methods.

## Paper 5
Title: Applications and techniques of single-cell
RNA sequencing across diverse species.

Year: 2025

Research focus:
Cross-species applications.

### Major Challenges Identified

1. Batch effects across laboratories and sequencing platforms.
2. Differences in dataset size across species.
3. Evolutionary changes and gene duplication.
4. Difficulty distinguishing technical variation from biological variation.
5. Preservation of meaningful cell types and cellular states.

### Methods Compared

fastMNN, Scanorama, BBKNN, Seurat CCA,
Harmony, scVI, scGen, SAMap and SATURN.

### Evaluation Criteria

The authors used 13 metrics covering:

- Batch effect removal
- Biological variance conservation

### Research Gap to Investigate

Investigate whether different scRNA-seq preprocessing
and quality-control choices influence downstream
cross-species cell-type identification and biological
signal preservation.
### Data Preprocessing and Quality Control

The study analysed 23 published datasets.

Quality control:
- Minimum 200 genes per cell.
- Minimum 10 cells per gene.

Normalization:
- Scanpy normalize_total.
- Scanpy log1p.

Gene selection:
- One-to-one orthologous gene filtering using OrthoFinder 2.5.5.
- Several methods selected the top 2000 highly variable genes.

### Important Observation

The researchers used a standardized preprocessing protocol
across datasets.

Some integration methods additionally selected highly
variable genes.

### Potential Research Direction

Investigate how different preprocessing and quality-control
choices influence cross-species cell-type identification
and biological signal preservation.
### Cross-family Integration Results

1. Species compared:
2. Best-performing method:
3. Important observations:
4. Limitations or challenges:

### Results and Major Findings

1. SATURN showed robust performance across different
cross-species integration scenarios.

2. SAMap, SATURN and BBKNN showed strengths in
biological information conservation.

3. scGen, scVI, Seurat CCA and Scanorama showed
strengths in batch correction.

4. No single integration method performed best
across every scenario.

5. Dataset characteristics and phylogenetic distance
influenced integration performance.

### Important Research Observation

A trade-off exists between removing batch effects
and preserving meaningful biological information.

### Future Research Directions Identified by Authors

- scATAC-seq integration benchmarking.
- One-to-many and many-to-many gene homology.
- Self-supervised learning.
- Generative pretraining.
- Contrastive learning.
- Cell ontology-based cell-type relationships.
## Paper 2: The Current Landscape and Emerging Challenges
of Benchmarking Single-Cell Methods

Year: 2025

Journal: Briefings in Bioinformatics

Authors: Yue Cao, Lijia Yu et al.

DOI: 10.1093/bib/bbaf380

### Research Objective

To systematically evaluate existing benchmarking practices
in single-cell research and identify emerging challenges.

### Literature Reviewed

- 282 papers in total.
- 130 benchmarking-only papers.
- 152 method-development papers containing benchmarking.

### Nine Evaluation Categories

1. Datasets
2. Methods
3. Accuracy criteria
4. Scalability
5. Stability
6. Downstream analysis
7. Context-specific discovery
8. Communication
9. Software

### Major Findings

1. Dataset diversity is important for comprehensive benchmarking.
2. Experimental and simulated datasets provide complementary
   evaluation opportunities.
3. The number of methods compared has increased over time.
4. Benchmarking fatigue is an emerging challenge.
5. Reproducibility and transparent software availability
   are important.

### Important Research Observations

- A large number of methods does not automatically produce
  a scientifically meaningful benchmark.
- Performance should be evaluated across diverse datasets.
- Downstream biological usefulness should be considered.
- Computational experiments should be reproducible.

### Relevance to My Project

This paper provides a framework for designing a rigorous
single-cell benchmarking study.

It motivates evaluating preprocessing strategies across
different datasets and examining their effects on downstream
cell-type identification and biological conservation.

### Questions for Further Investigation

1. How many datasets are sufficient for our experiments?
2. Which metrics are suitable for evaluating cell-type
   identification?
3. How can we measure preprocessing robustness?
4. How can we ensure reproducibility?
## Paper 6: Systematic Benchmarking and Optimal
Strategy Selection of Cross-Species Integration Methods

Year: 2026

### Research Objective

To systematically benchmark cross-species single-cell
integration strategies across different species and
evolutionary relationships.

### Experimental Design

- 27 cross-species integration tasks.
- 7 species.
- 13 integration methods.
- Different gene-selection strategies.

### Evaluation Focus

1. Technical consistency.
2. Biological conservation.
3. Evolutionary relationships.
4. Gene-selection strategies.

### Relevance to My Project

This study demonstrates that cross-species integration
and gene-selection benchmarking have already been
investigated extensively.

It highlights the importance of identifying a more
specific research question before designing experiments.

### Research Consideration

Investigate whether differences in quality-control
and preprocessing decisions influence downstream
cell-type identification and annotation reliability.

This remains a potential direction requiring
further literature verification.