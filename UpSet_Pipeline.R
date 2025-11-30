# ==============================================================================
# Project: Integrative Network & Transcriptomic Analysis
# Script: UpSet Intersection Visualization Pipeline
# Date: November 2025
# Description: This script visualizes the intersection of enriched pathways 
#              identified by MCODE clustering and Differential Expression Analysis.
# Output: High-resolution UpSet plot with detailed pathway annotations.
# ==============================================================================

# 1. Load Required Libraries ---------------------------------------------------
# Ensure BiocManager is installed: install.packages("BiocManager")
# Ensure ComplexHeatmap is installed: BiocManager::install("ComplexHeatmap")
library(ComplexHeatmap)
library(grid)

# 2. Data Input ----------------------------------------------------------------
# Input data: Significant KEGG pathways (P < 0.05) from three analysis modules.

# Module 1: MCODE Cluster 1 (Dense PPI Network Cluster)
mcode_c1 <- c(
  "Cell cycle", 
  "Oocyte meiosis", 
  "Progesterone-mediated oocyte maturation", 
  "p53 signaling pathway"
)

# Module 2: MCODE Cluster 2 (Dense PPI Network Cluster)
mcode_c2 <- c(
  "ECM-receptor interaction", 
  "Focal adhesion", 
  "Cytoskeleton in muscle cells", 
  "Human papillomavirus infection", 
  "PI3K-Akt signaling pathway", 
  "Small cell lung cancer", 
  "Hematopoietic cell lineage", 
  "Amoebiasis", 
  "Protein digestion and absorption", 
  "Toxoplasmosis", 
  "Cell adhesion molecules"
)

# Module 3: DEGs (Global Differentially Expressed Genes)
degs <- c(
  "ECM-receptor interaction", "Cell cycle", "Oocyte meiosis", 
  "Mucin type O-glycan biosynthesis", "Progesterone-mediated oocyte maturation", 
  "Protein digestion and absorption", "p53 signaling pathway", "Focal adhesion", 
  "Other types of O-glycan biosynthesis", "Phosphatidylinositol signaling system", 
  "Cell adhesion molecules", "Hematopoietic cell lineage", 
  "AGE-RAGE signaling pathway in diabetic complications", 
  "Human immunodeficiency virus 1 infection", "Cellular senescence", 
  "Mineral absorption", "Toxoplasmosis", "GnRH secretion", 
  "PI3K-Akt signaling pathway", "Leukocyte transendothelial migration", 
  "MicroRNAs in cancer", "Inositol phosphate metabolism", 
  "Arrhythmogenic right ventricular cardiomyopathy", 
  "Transcriptional misregulation in cancer", "Human papillomavirus infection"
)

# Create a named list for the combination matrix
input_list <- list(
  "MCODE Cluster 1" = mcode_c1,
  "MCODE Cluster 2" = mcode_c2,
  "DEGs KEGG" = degs
)

# 3. Matrix Generation ---------------------------------------------------------
# Generate the combination matrix using 'distinct' mode to isolate intersections
m <- make_comb_mat(input_list, mode = "distinct")

# Filter: Retain only intersections with at least one pathway
m <- m[comb_size(m) > 0]

# 4. Annotation Preparation ----------------------------------------------------
# Extract pathway names for each intersection to display on the plot
comb_names_list <- lapply(comb_name(m), function(nm) {
  pathways <- extract_comb(m, nm)
  paste(pathways, collapse = "\n") 
})

# Define color palette for set distinction
col_sets <- c("MCODE Cluster 1" = "#E41A1C",  # Red
              "MCODE Cluster 2" = "#377EB8",  # Blue
              "DEGs KEGG" = "#4DAF4A")        # Green

# 5. Plotting ------------------------------------------------------------------
# Generate the UpSet plot with customized annotations

ht <- UpSet(m,
            # Set Order: DEGs first, followed by Clusters
            set_order = c("DEGs KEGG", "MCODE Cluster 1", "MCODE Cluster 2"),
            
            # Visual Aesthetics
            comb_col = "black",
            pt_size = unit(4, "mm"),
            lwd = 3,
            
            # Right Annotation: Total size of each set (Barplot)
            right_annotation = upset_right_annotation(m, 
                                                      gp = gpar(fill = col_sets),
                                                      axis_param = list(side = "top"),
                                                      width = unit(4, "cm")),
            
            # Top Annotation: Intersection size (Barplot with numbers)
            top_annotation = upset_top_annotation(m, 
                                                  add_numbers = TRUE, 
                                                  numbers_rot = 0,
                                                  height = unit(4, "cm")),
            
            # Bottom Annotation: Detailed text listing the pathways in each intersection
            bottom_annotation = HeatmapAnnotation(
              "Pathways" = anno_text(unlist(comb_names_list), 
                                     rot = 90, 
                                     just = "right", 
                                     gp = gpar(fontsize = 8))
            )
)

# 6. Save/Draw Plot ------------------------------------------------------------
# Draw the final plot with adjusted padding to accommodate text
draw(ht, padding = unit(c(5, 5, 20, 5), "mm"))

# Optional: Uncomment to save as PDF
# pdf("UpSet_Intersection_Plot.pdf", width = 10, height = 8)
# draw(ht, padding = unit(c(5, 5, 20, 5), "mm"))
# dev.off()