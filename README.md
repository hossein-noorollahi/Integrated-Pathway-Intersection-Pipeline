
```markdown
# Integrated Pathway Intersection Pipeline

## Overview
This repository contains the R analysis pipeline developed for the study investigating. The pipeline implements a systematic integrative approach to identify robust molecular mechanisms by intersecting data from:

1.  **Topological Network Analysis:** High-density protein clusters identified via the **MCODE** algorithm.
2.  **Transcriptomic Profiling:** Global Differentially Expressed Genes (**DEGs**) analysis.

By filtering biological pathways through this multi-tiered framework, the pipeline isolates high-confidence signaling cascades essential for metastatic progression.

## Methodology
The core of this pipeline utilizes the `ComplexHeatmap` R package to generate advanced **UpSet plots**. This methodology offers significant advantages over traditional Venn diagrams:
*   **Scalability:** Efficiently visualizes intersections across multiple datasets (MCODE Clusters vs. DEGs).
*   **Precision:** Uses "Distinct Mode" intersection to strictly categorize pathways into unique or shared modules.
*   **Annotation:** Integrates detailed pathway listings directly into the visualization.

## Prerequisites
To run this pipeline, you need **R (version 4.0.0 or higher)** and the following packages:

*   `ComplexHeatmap` (Bioconductor)
*   `grid` (Base R)

### Installation
You can install the required package using the following command in R:

```R
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("ComplexHeatmap")
```

## Input Data Structure
The script `UpSet_Pipeline.R` contains pre-loaded data vectors representing statistically significant KEGG pathways ($P < 0.05$):

*   `mcode_c1`: Pathways enriched in MCODE Cluster 1 (e.g., Cell cycle, p53 signaling).
*   `mcode_c2`: Pathways enriched in MCODE Cluster 2 (e.g., ECM-receptor interaction).
*   `degs`: Global differentially expressed pathways.

*Note: Users can replace these vectors with their own gene ontology or pathway lists to adapt the pipeline for other datasets.*

## Usage
1.  **Clone the repository:**
    ```bash
    git clone https://github.com/hossein-noorollahi/Integrated-Pathway-Intersection-Pipeline.git
    ```
2.  Open `UpSet_Pipeline.R` in RStudio.
3.  Run the script.
4.  The output will be a high-resolution UpSet plot visualizing the intersection of the input lists.

## Output Interpretation
The resulting plot displays:
*   **Vertical Bars:** The number of shared pathways in each intersection subset.
*   **Matrix Dots:** Indicates which datasets share the pathways.
*   **Text Annotation:** A detailed list of pathway names corresponding to each intersection column (e.g., identifying "PI3K-Akt signaling" as a shared mechanism between Clusters and DEGs).

## License
This project is licensed under the MIT License - see the LICENSE file for details.
```