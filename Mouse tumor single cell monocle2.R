############################################################
# Monocle2 Pseudotime Trajectory Analysis of TAM Subsets
#
# Description:
# This script performs pseudotime trajectory analysis using
# Monocle2 based on Seurat-derived single-cell RNA-seq data.
#
# Cell populations analyzed:
# Monocytes, M1-like TAMs, and M2-like TAMs
#
# Author:
# 
# Date:
############################################################


############################################################
# 1. Clear environment and load packages
############################################################

rm(list = ls())  # Clear the R environment

# Remove previous object if exists
if (exists("Mac")) {
  rm(Mac)
}


# Load required packages
library(Seurat)
library(tidyverse)
library(magrittr)
library(RColorBrewer)
library(reshape2)
library(Biobase)
library(ggsci)
library(ggpubr)
library(data.table)
library(monocle)
library(dplyr)
library(rlang)


############################################################
# 2. Set working directory and load Seurat object
############################################################

setwd(
  "E:/Acer2/02.singlecell/BULK/BULK6.2"
)


# Load annotated Seurat object
load("7.MacM1M2.Rdata")


# Rename Seurat object
seurat <- Mac


# Check metadata structure
head(seurat@meta.data)


############################################################
# 3. Select samples for downstream analysis
############################################################

# Select cells from Vector and MAGI3 groups
target_cells <- rownames(seurat@meta.data)[
  seurat@meta.data$group2 %in% c("Vector", "MAGI3")
]


# Extract selected cells
seurat_subset <- subset(
  seurat,
  cells = target_cells
)


seurat <- seurat_subset

rm(seurat_subset)



############################################################
# 4. Prepare data for Monocle2 trajectory analysis
############################################################

set.seed(12345)


setwd(
  "E:/Acer2/02.singlecell/BULK/BULK6.2/散装哥版/Monocle2"
)


# Check available cell annotations
unique(seurat$celltype2)


# Assign cell identity based on annotation
Idents(seurat) <- seurat@meta.data$celltype2



# Select myeloid populations for trajectory construction
seurat <- subset(
  seurat,
  idents = c(
    "M2-like TAMs",
    "M1-like TAMs",
    "Monocytes"
  )
)


# Check selected populations
unique(seurat$celltype2)

table(seurat$celltype2)



############################################################
# 5. Construct Monocle2 CellDataSet object
############################################################


# Extract raw count matrix
expr_matrix <- GetAssayData(
  object = seurat,
  assay = "RNA",
  layer = "counts"
)


# Extract cell metadata
sample_sheet <- seurat@meta.data


# Construct gene annotation table
gene_annotation <- data.frame(
  gene_short_name = rownames(seurat)
)

rownames(gene_annotation) <- rownames(seurat)



# Convert metadata into Monocle-compatible format
pd <- new(
  "AnnotatedDataFrame",
  data = sample_sheet
)


# Convert gene annotation into Monocle-compatible format
fd <- new(
  "AnnotatedDataFrame",
  data = gene_annotation
)



# Create Monocle2 CellDataSet object
cds <- newCellDataSet(
  expr_matrix,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size()
)


# Display CellDataSet object
cds



############################################################
# 6. Monocle2 compatibility patch for newer dplyr versions
############################################################

# Monocle2 uses deprecated dplyr functions.
# The following patch restores compatibility with newer dplyr versions.


fix_monocle_dplyr <- function() {
  
  ns <- asNamespace("dplyr")
  
  
  patch_fun <- function(fname, f) {
    
    if (exists(fname, envir = ns, inherits = FALSE)) {
      
      if (bindingIsLocked(fname, ns)) {
        unlockBinding(fname, ns)
      }
      
      assign(
        fname,
        f,
        envir = ns
      )
      
      lockBinding(fname, ns)
      
    } else {
      
      assign(
        fname,
        f,
        envir = ns
      )
    }
  }
  
  
  
  # Compatibility replacement for group_by_
  group_by_compat <- function(
    .data,
    ...,
    .dots = list(),
    add = FALSE
  ) {
    
    vars <- c(
      unlist(list(...)),
      unlist(.dots)
    )
    
    vars <- vars[
      !is.na(vars) &
        vars != ""
    ]
    
    
    if (length(vars) == 0) {
      return(
        dplyr::group_by(
          .data,
          .add = add
        )
      )
    }
    
    
    dplyr::group_by(
      .data,
      !!!rlang::syms(vars),
      .add = add
    )
  }
  
  
  
  
  # Compatibility replacement for select_
  select_compat <- function(
    .data,
    ...,
    .dots = list()
  ) {
    
    vars <- c(
      unlist(list(...)),
      unlist(.dots)
    )
    
    vars <- vars[
      !is.na(vars) &
        vars != ""
    ]
    
    
    dplyr::select(
      .data,
      dplyr::all_of(vars)
    )
  }
  
  
  
  patch_fun(
    "group_by_",
    group_by_compat
  )
  
  
  patch_fun(
    "select_",
    select_compat
  )
  
  
  message(
    "Monocle2-dplyr compatibility patch applied."
  )
}



fix_monocle_dplyr()



############################################################
# 7. Normalize Monocle2 dataset
############################################################
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

############################################################
# 8. Identify genes for trajectory reconstruction
############################################################


# Detect genes with significant expression variation
disp_table <- dispersionTable(cds)


# Select highly variable genes for ordering
ordering_genes <- subset(
  disp_table,
  mean_expression >= 0.1 &
    dispersion_empirical >=
    1 * dispersion_fit
)$gene_id


# Set ordering genes
cds <- setOrderingFilter(
  cds,
  ordering_genes
)



############################################################
# 9. Dimensionality reduction and trajectory learning
############################################################


# Reduce dimensions using DDRTree algorithm
cds <- reduceDimension(
  cds,
  max_components = 2,
  method = "DDRTree"
)


# Learn cell trajectory graph
cds <- orderCells(
  cds
)



############################################################
# 10. Visualize trajectory structure
############################################################


# Plot trajectory colored by pseudotime
plot_cell_trajectory(
  cds,
  color_by = "Pseudotime"
)


# Plot trajectory colored by cell type
plot_cell_trajectory(
  cds,
  color_by = "celltype2"
)



# Plot trajectory colored by experimental group
plot_cell_trajectory(
  cds,
  color_by = "group2"
)



############################################################
# 11. Extract pseudotime information
############################################################


# Obtain pseudotime values
pseudotime_data <- data.frame(
  pseudotime = pData(cds)$Pseudotime,
  cell = rownames(pData(cds)),
  celltype = pData(cds)$celltype2,
  group = pData(cds)$group2
)


# Save pseudotime information
write.csv(
  pseudotime_data,
  file = "Monocle2_pseudotime_information.csv",
  row.names = FALSE
)



############################################################
# 12. Visualize trajectory manually
############################################################


# Extract reduced dimension coordinates
trajectory_coords <- data.frame(
  Component_1 = reducedDimS(cds)[1, ],
  Component_2 = reducedDimS(cds)[2, ],
  Pseudotime = pData(cds)$Pseudotime,
  Celltype = pData(cds)$celltype2,
  Group = pData(cds)$group2
)


rownames(trajectory_coords) <- colnames(cds)



# Manual pseudotime trajectory plot
ggplot(
  trajectory_coords,
  aes(
    x = Component_1,
    y = Component_2,
    color = Pseudotime
  )
) +
  geom_point(
    size = 0.5
  ) +
  scale_color_gradient(
    low = "blue",
    high = "red"
  ) +
  theme_classic()



# Manual cell type trajectory plot
ggplot(
  trajectory_coords,
  aes(
    x = Component_1,
    y = Component_2,
    color = Celltype
  )
) +
  geom_point(
    size = 0.5
  ) +
  theme_classic()



############################################################
# 13. Plot trajectory with branch states
############################################################


# Visualize trajectory states
plot_cell_trajectory(
  cds,
  color_by = "State"
)



# Display state distribution
table(
  pData(cds)$State
)



############################################################
# 14. Define trajectory root state
############################################################


# Identify initial state based on monocyte population
# Monocytes are considered the starting population
# for TAM differentiation trajectory


table(
  pData(cds)$celltype2,
  pData(cds)$State
)



# Set root state manually according to trajectory structure
cds <- orderCells(
  cds,
  root_state = 1
)



############################################################
# 15. Recalculate and visualize ordered trajectory
############################################################


# Plot updated pseudotime trajectory
plot_cell_trajectory(
  cds,
  color_by = "Pseudotime"
)


# Plot updated cell type trajectory
plot_cell_trajectory(
  cds,
  color_by = "celltype2"
)



############################################################
# 16. Pseudotime distribution among cell populations
############################################################


# Extract pseudotime information
pseudo_df <- data.frame(
  pseudotime = pData(cds)$Pseudotime,
  celltype = pData(cds)$celltype2,
  group = pData(cds)$group2
)



# Violin plot of pseudotime distribution
ggplot(
  pseudo_df,
  aes(
    x = celltype,
    y = pseudotime,
    fill = celltype
  )
) +
  geom_violin(
    scale = "width"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )



############################################################
# 17. Save Monocle2 object
############################################################


saveRDS(
  cds,
  file = "Monocle2_TAM_trajectory_object.rds"
)

############################################################
# 18. Differential gene expression analysis along pseudotime
############################################################


# Identify genes associated with pseudotime progression
diff_test_res <- differentialGeneTest(
  cds[ordering_genes, ],
  fullModelFormulaStr = "~sm.ns(Pseudotime)"
)


# Sort genes by significance
diff_test_res <- diff_test_res[
  order(diff_test_res$qval),
]


# Select significant pseudotime-associated genes
sig_genes <- subset(
  diff_test_res,
  qval < 0.01
)


# Save differential genes
write.csv(
  sig_genes,
  file = "Pseudotime_associated_genes.csv",
  row.names = TRUE
)



############################################################
# 19. Visualize gene expression dynamics along pseudotime
############################################################


# Select top variable genes
top_genes <- rownames(
  sig_genes[
    1:min(50, nrow(sig_genes)),
  ]
)



# Plot expression trends of selected genes
plot_pseudotime_heatmap(
  cds[top_genes, ],
  num_clusters = 4,
  cores = 1,
  show_rownames = TRUE
)



############################################################
# 20. Branch-dependent gene expression analysis (BEAM)
############################################################


# Identify genes that are differentially expressed between
# trajectory branches

beam_res <- BEAM(
  cds,
  branch_point = 1,
  cores = 1
)


# Sort BEAM results
beam_res <- beam_res[
  order(beam_res$qval),
]


# Filter significant branch-dependent genes
beam_sig <- subset(
  beam_res,
  qval < 0.01
)


# Save BEAM results
write.csv(
  beam_sig,
  file = "BEAM_branch_dependent_genes.csv",
  row.names = TRUE
)



############################################################
# 21. Branch expression heatmap
############################################################


# Select top branch-dependent genes
beam_genes <- rownames(
  beam_sig[
    1:min(100, nrow(beam_sig)),
  ]
)


# Generate branch heatmap
plot_genes_branched_heatmap(
  cds[beam_genes, ],
  branch_point = 1,
  num_clusters = 4,
  cores = 1,
  show_rownames = TRUE
)



############################################################
# 22. Expression pattern of selected marker genes
############################################################


# Define genes of interest
target_genes <- c(
  "Arg1",
  "Mrc1",
  "Cd206",
  "Nos2",
  "Il10",
  "Tnf"
)



# Remove genes not present in dataset
target_genes <- target_genes[
  target_genes %in% rownames(fData(cds))
]



# Plot selected gene expression along pseudotime
for (gene in target_genes) {
  
  print(
    plot_genes_in_pseudotime(
      cds[gene, ],
      color_by = "celltype2"
    )
  )
  
}



############################################################
# 23. Compare gene expression between trajectory groups
############################################################


# Extract expression values
gene_expression <- as.data.frame(
  exprs(cds[target_genes, ])
)



# Add metadata
gene_expression$cell <- rownames(gene_expression)

gene_expression <- merge(
  gene_expression,
  pData(cds),
  by.x = "cell",
  by.y = "row.names"
)



# Save selected gene expression matrix
write.csv(
  gene_expression,
  file = "Selected_gene_expression_along_trajectory.csv",
  row.names = FALSE
)



############################################################
# 24. Cell distribution along pseudotime
############################################################


# Calculate pseudotime distribution
pseudo_distribution <- ggplot(
  pseudo_df,
  aes(
    x = pseudotime,
    fill = celltype
  )
) +
  geom_density(
    alpha = 0.5
  ) +
  theme_classic()



pseudo_distribution



############################################################
# 25. Export final analysis objects
############################################################


# Save Monocle2 trajectory object
saveRDS(
  cds,
  file = "Final_Monocle2_TAM_pseudotime_analysis.rds"
)



# Save session information for reproducibility
writeLines(
  capture.output(
    sessionInfo()
  ),
  "sessionInfo.txt"
)


############################################################
# End of script
############################################################