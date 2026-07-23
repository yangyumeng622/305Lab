rm(list = ls())  # Clear all existing objects


############################################################
# Extract myeloid cells and perform annotation
############################################################


############################################################
# Load required packages
############################################################

library(dplyr)
library(Seurat)
library(patchwork)
library(harmony)
library(pheatmap)
library(ggplot2)
library(gplots)
library(ComplexHeatmap)
library(monocle)


############################################################
# Set working directory and load Seurat object
############################################################

setwd(
  'E:/Acer2/02.singlecell/BULK/BULK6.2/散装哥版'
)


# Load previously processed Seurat object
load("6.Mac_subset.Rdata")



############################################################
# Check cell type distribution
############################################################

table(
  scRNA_harmony@meta.data$celltype
)



# Set cell identities according to annotation
Idents(scRNA_harmony) <- 
  scRNA_harmony@meta.data$celltype


levels(
  Idents(scRNA_harmony)
)



############################################################
# Extract myeloid cells
############################################################

# Select myeloid cell population
Mac <- subset(
  scRNA_harmony,
  idents = "Myeloid cells"
)


dim(Mac)



# Calculate cell numbers in each sample and group
cell_count_sample <- as.data.frame(
  table(
    Mac$orig.ident,
    Mac$group2
  )
)


colnames(cell_count_sample) <- c(
  "sample",
  "group2",
  "cell_number"
)


cell_count_sample



############################################################
# Seurat preprocessing and dimensional reduction
############################################################


# Normalize expression matrix
Mac <- NormalizeData(
  Mac,
  normalization.method = "LogNormalize"
)



# Identify highly variable genes
Mac <- FindVariableFeatures(
  Mac
)



# Scale expression data
Mac <- ScaleData(
  Mac
)



# Perform PCA
Mac <- RunPCA(
  Mac
)



# Remove batch effects using Harmony
Mac <- RunHarmony(
  Mac,
  "orig.ident"
)



# Construct nearest-neighbor graph
Mac <- FindNeighbors(
  Mac,
  reduction = "harmony",
  dims = 1:20
)



# Cluster cells at multiple resolutions
Mac <- FindClusters(
  Mac,
  resolution = c(
    0.2,
    0.3,
    0.4,
    0.5,
    0.6,
    0.7,
    0.8,
    0.9,
    1.0
  )
)



# Perform UMAP dimensional reduction
Mac <- RunUMAP(
  Mac,
  reduction = "harmony",
  dims = 1:20
)



head(
  Mac@meta.data
)



############################################################
# Visualization of clustering results
############################################################


DimPlot(
  Mac,
  group.by = "RNA_snn_res.0.6",
  label = TRUE
)



# Define custom color palette
custom_colors <- c(
  "#76b7b2",
  "#e15759",
  "#ff9da7",
  "#59a14f",
  "#edc949",
  "#af7aa1",
  "#ff9f40",
  "#4e79a7",
  "#9c755f",
  "#bab0ac",
  "#d37295",
  "#b07aa1",
  "#f28e2b",
  "#e15759",
  "#76b7b2",
  "#59a14f",
  "#edc948",
  "#b07aa1",
  "#ff9da7",
  "#9c755f",
  "#bab0ac"
)



DimPlot(
  Mac,
  reduction = "tsne",
  group.by = "RNA_snn_res.0.4",
  label = TRUE,
  cols = custom_colors
)



# Set cluster identity
Idents(Mac) <- 
  Mac@meta.data$RNA_snn_res.0.4

############################################################
# Identify marker genes for myeloid clusters
############################################################


# Identify differentially expressed marker genes
markers <- FindAllMarkers(
  Mac,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)



# Select significant marker genes
markers_sig <- subset(
  markers,
  p_val_adj < 0.05
)



# Export marker genes
write.csv(
  markers_sig,
  file = "Myeloid_cluster_markers.csv",
  row.names = FALSE
)



############################################################
# Visualize top marker genes
############################################################


# Select top markers for each cluster
top_markers <- markers %>%
  group_by(cluster) %>%
  top_n(
    n = 10,
    wt = avg_log2FC
  )



DoHeatmap(
  Mac,
  features = top_markers$gene
) +
  NoLegend()



############################################################
# DotPlot for myeloid subtype annotation
############################################################


# Define representative marker genes
myeloid_markers <- list(
  
  "C1q+ TAMs" = c(
    "C1qa",
    "C1qb",
    "C1qc"
  ),
  
  "Cd74+ TAMs" = c(
    "Cd74",
    "H2-Ab1",
    "H2-Aa"
  ),
  
  "DCs" = c(
    "Flt3",
    "Clec10a",
    "Itgae"
  ),
  
  "Ly6c2+ Monocytes" = c(
    "Ly6c2",
    "Lyz2",
    "S100a8",
    "S100a9"
  ),
  
  "Mmp12+ TAMs" = c(
    "Mmp12",
    "Lgals3",
    "Ctss"
  ),
  
  "Mrc1+ TAMs" = c(
    "Mrc1",
    "Cd163",
    "Retnla"
  ),
  
  "Proliferating TAMs" = c(
    "Stmn1",
    "Mki67",
    "Top2a"
  )
  
)



DotPlot(
  Mac,
  features = myeloid_markers
) +
  RotatedAxis()



############################################################
# Manual annotation of myeloid subpopulations
############################################################


# Rename clusters according to marker expression
cluster_annotation <- c(
  
  "C1q+ TAMs",
  "Cd74+ TAMs",
  "DCs",
  "Ly6c2+ Monocytes",
  "Mmp12+ TAMs",
  "Mrc1+ TAMs",
  "Proliferating TAMs"
)



names(cluster_annotation) <- levels(Mac)



Mac <- RenameIdents(
  Mac,
  cluster_annotation
)



Mac$celltype2 <- Idents(Mac)



############################################################
# Visualize annotated myeloid populations
############################################################


DimPlot(
  Mac,
  reduction = "umap",
  group.by = "celltype2",
  label = TRUE
)



DimPlot(
  Mac,
  reduction = "tsne",
  group.by = "celltype2",
  label = TRUE
)



############################################################
# Calculate cell proportion of myeloid subsets
############################################################


# Calculate cell number by group and subtype
celltype_count <- as.data.frame(
  table(
    Mac$group2,
    Mac$celltype2
  )
)



colnames(celltype_count) <- c(
  "Group",
  "Cell_type",
  "Count"
)



# Calculate relative proportion
celltype_count <- celltype_count %>%
  group_by(Group) %>%
  mutate(
    Percentage = Count / sum(Count) * 100
  )



celltype_count



############################################################
# Visualize myeloid cell composition
############################################################


ggplot(
  celltype_count,
  aes(
    x = Group,
    y = Percentage,
    fill = Cell_type
  )
) +
  geom_bar(
    stat = "identity",
    position = "fill"
  ) +
  theme_classic() +
  ylab(
    "Cell proportion"
  ) +
  xlab(NULL)



############################################################
# Absolute cell number visualization
############################################################


ggplot(
  celltype_count,
  aes(
    x = Group,
    y = Count,
    fill = Cell_type
  )
) +
  geom_bar(
    stat = "identity",
    position = "stack"
  ) +
  theme_classic() +
  ylab(
    "Cell number"
  ) +
  xlab(NULL)

############################################################
# M1 macrophage signature scoring
############################################################


# Define M1 macrophage marker genes
M1_genes <- list(
  
  M1_signature = c(
    "Nos2",
    "Il1b",
    "Tnf",
    "Cxcl9",
    "Cxcl10",
    "Cd86",
    "H2-Ab1"
  )
  
)



# Retain genes detected in dataset
M1_genes$M1_signature <- intersect(
  M1_genes$M1_signature,
  rownames(Mac)
)



# Calculate M1 signature score
Mac <- AddModuleScore(
  object = Mac,
  features = M1_genes,
  name = "M1_score"
)



############################################################
# M2 macrophage signature scoring
############################################################


# Define M2 macrophage marker genes
M2_genes <- list(
  
  M2_signature = c(
    "Mrc1",
    "Cd163",
    "Arg1",
    "Retnla",
    "Chil3",
    "Ccl17",
    "Ccl22"
  )
  
)



# Retain genes detected in dataset
M2_genes$M2_signature <- intersect(
  M2_genes$M2_signature,
  rownames(Mac)
)



# Calculate M2 signature score
Mac <- AddModuleScore(
  object = Mac,
  features = M2_genes,
  name = "M2_score"
)



############################################################
# Visualize macrophage polarization scores
############################################################


FeaturePlot(
  Mac,
  features = "M1_score1",
  reduction = "umap",
  split.by = "group2"
)



FeaturePlot(
  Mac,
  features = "M2_score1",
  reduction = "umap",
  split.by = "group2"
)



VlnPlot(
  Mac,
  features = c(
    "M1_score1",
    "M2_score1"
  ),
  group.by = "celltype2",
  pt.size = 0.1
)



############################################################
# Compare M2 signature score between experimental groups
############################################################


# Extract M2 score information
M2_score_data <- FetchData(
  Mac,
  vars = c(
    "M2_score1",
    "group2"
  )
)



colnames(M2_score_data) <- c(
  "M2_score",
  "Group"
)



# Define group order
M2_score_data$Group <- factor(
  M2_score_data$Group,
  levels = c(
    "Vector",
    "MAGI3"
  )
)



# Statistical analysis
wilcox.test(
  M2_score ~ Group,
  data = M2_score_data
)



# Visualization
ggplot(
  M2_score_data,
  aes(
    x = Group,
    y = M2_score,
    fill = Group
  )
) +
  geom_violin(
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format"
  ) +
  theme_classic()



############################################################
# M1/M2 marker gene expression visualization
############################################################


polarization_markers <- c(
  "Nos2",
  "Tnf",
  "Il1b",
  "Mrc1",
  "Cd163",
  "Arg1",
  "Retnla",
  "Chil3"
)



polarization_markers <- polarization_markers[
  polarization_markers %in% rownames(Mac)
]



DotPlot(
  Mac,
  features = polarization_markers,
  group.by = "celltype2"
) +
  RotatedAxis()



############################################################
# CCL2 and TAM-related gene expression
############################################################


TAM_markers <- c(
  "Ccl2",
  "Ccr2",
  "Lgals3",
  "Mmp12",
  "Mrc1",
  "Cd163",
  "Arg1"
)



TAM_markers <- TAM_markers[
  TAM_markers %in% rownames(Mac)
]



FeaturePlot(
  Mac,
  features = TAM_markers,
  reduction = "umap",
  split.by = "group2"
)



DotPlot(
  Mac,
  features = TAM_markers,
  group.by = "celltype2"
) +
  RotatedAxis()



############################################################
# Save final myeloid analysis object
############################################################


save(
  Mac,
  file = "Myeloid_cell_annotation_and_signature_analysis.Rdata"
)



saveRDS(
  Mac,
  file = "Myeloid_cell_annotation_and_signature_analysis.rds"
)



############################################################
# End of script
############################################################