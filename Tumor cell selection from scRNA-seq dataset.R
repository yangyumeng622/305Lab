rm(list = ls()) # Clear all existing objects


############################################################
# 1. Extract epithelial cells and perform annotation
############################################################


library(harmony)
library(pheatmap)
library(ggplot2)
library(gplots)
library(ComplexHeatmap)
library(dplyr)
library(monocle)
library(Seurat)


setwd('E:/Acer2/02.singlecell/BULK/BULK6.2/散装哥版')


load("4.scRNA_harmony_res0.6dim30注释后.Rdata")


save(
  Epi,
  file = "5.Tumor cell.Rdata"
)


# Use cell annotation to select tumor cells
Epi <- subset(
  scRNA_harmony,
  subset = celltype %in% c("Tumor cell")
)


Epi <- JoinLayers(Epi)


setwd('E:/Acer2/02.singlecell/BULK/BULK6.2/STAT3 pathway genelist gmt')


# Check the number and distribution of selected cells
table(Epi$celltype)

dim(Epi)



############################################################
# 2. Load packages for pathway scoring
############################################################


library(msigdbr)
library(dplyr)
library(clusterProfiler)
library(msigdbr)
library(dplyr)
library(Seurat)
library(clusterProfiler)
library(msigdbr)
library(dplyr)
library(Seurat)



############################################################
# 3. Define STAT3 pathway gene signature
############################################################


STAT3_pathway_mouse <- c(
  
  # Core components of the STAT3/JAK/IL6 signaling axis
  "Stat3",
  "Jak1",
  "Jak2",
  "Tyk2",
  "Il6",
  "Il6ra",
  "Il6st",
  "Lif",
  "Lifr",
  "Osm",
  "Osmr",
  
  
  # Classical STAT3 negative feedback regulators and target genes
  "Socs3",
  "Cish",
  "Irf1",
  "Bcl3",
  
  
  # Proliferation and survival-related genes
  "Myc",
  "Ccnd1",
  "Ccnd2",
  "Mcl1",
  "Bcl2l1",
  
  
  # Inflammatory and chemokine-related genes
  "Ccl2",
  "Cxcl1",
  "Cxcl2",
  "Cxcl10",
  "Icam1",
  
  
  # EMT, extracellular matrix and invasion-related genes
  "Fn1",
  "Vim",
  "Mmp3",
  "Mmp9",
  "Serpine1",
  "Vegfa",
  
  
  # Immediate early response genes
  "Fos",
  "Jun",
  "Junb"
)



############################################################
# 4. Define strict STAT3-downregulated signature
############################################################


STAT3_down_in_MAGI3_strict <- c(
  
  # Core genes suppressed by MAGI3 restoration
  "Osmr",
  "Cish",
  "Bcl2l1"
  
)



# Retain genes detected in the dataset
STAT3_down_in_MAGI3_strict <-
  intersect(
    STAT3_down_in_MAGI3_strict,
    rownames(Epi)
  )


length(STAT3_down_in_MAGI3_strict)


STAT3_down_in_MAGI3_strict



############################################################
# 5. Calculate STAT3 signature score
############################################################


GeneSets <- list(
  STAT3_down_in_MAGI3_strict =
    STAT3_down_in_MAGI3_strict
)



Epi <- AddModuleScore(
  object = Epi,
  features = GeneSets,
  name = "STAT3_down_in_MAGI3_strict",
  nbin = 10
)



colnames(Epi@meta.data)[
  grep(
    "STAT3_down_in_MAGI3_strict",
    colnames(Epi@meta.data)
  )
]



############################################################
# 6. Visualize STAT3 signature distribution
############################################################


FeaturePlot(
  Epi,
  features = "STAT3_down_in_MAGI3_strict1",
  reduction = "tsne",
  split.by = "group2"
)



FeaturePlot(
  Epi,
  features = "STAT3_down_in_MAGI3_strict1",
  reduction = "tsne",
  split.by = "group2",
  cols = c(
    "lightgrey",
    "blue",
    "red"
  ),
  pt.size = 1,
  min.cutoff = "q5",
  max.cutoff = "q95"
)



VlnPlot(
  Epi,
  features = "STAT3_down_in_MAGI3_strict1",
  pt.size = 0.1,
  adjust = 1,
  group.by = "group2"
)

############################################################
# 7. Statistical comparison of STAT3 signature score
############################################################


library(ggpubr)


# Extract STAT3 signature score and experimental group information
stat3_score <- FetchData(
  Epi,
  vars = c(
    "STAT3_down_in_MAGI3_strict1",
    "group2"
  )
)



# Rename columns for visualization
colnames(stat3_score) <- c(
  "STAT3_score",
  "Group"
)



# Define group order
stat3_score$Group <- factor(
  stat3_score$Group,
  levels = c(
    "Vector",
    "MAGI3"
  )
)



# Wilcoxon rank-sum test
wilcox.test(
  STAT3_score ~ Group,
  data = stat3_score
)



# Visualize STAT3 signature score between groups
ggplot(
  stat3_score,
  aes(
    x = Group,
    y = STAT3_score,
    fill = Group
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.7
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
# 8. Define CCL2-related gene signature
############################################################


# CCL2-associated chemokine and inflammatory gene set
CCL2_signature <- c(
  
  "Ccl2",
  "Ccr2",
  "Cxcl1",
  "Cxcl2",
  "Cxcl10",
  "Il6",
  "Tnf",
  "Il1b",
  "Icam1",
  "Vcam1"
  
)



# Keep genes detected in dataset
CCL2_signature <- intersect(
  CCL2_signature,
  rownames(Epi)
)



length(CCL2_signature)



############################################################
# 9. Calculate CCL2 signature score
############################################################


CCL2_GeneSets <- list(
  CCL2_signature = CCL2_signature
)



Epi <- AddModuleScore(
  object = Epi,
  features = CCL2_GeneSets,
  name = "CCL2_signature",
  nbin = 10
)



colnames(Epi@meta.data)[
  grep(
    "CCL2_signature",
    colnames(Epi@meta.data)
  )
]



############################################################
# 10. Visualize CCL2 signature score
############################################################


FeaturePlot(
  Epi,
  features = "CCL2_signature1",
  reduction = "tsne",
  split.by = "group2"
)



VlnPlot(
  Epi,
  features = "CCL2_signature1",
  group.by = "group2",
  pt.size = 0.1
)



############################################################
# 11. Statistical analysis of CCL2 signature score
############################################################


# Extract CCL2 score and group information
ccl2_score <- FetchData(
  Epi,
  vars = c(
    "CCL2_signature1",
    "group2"
  )
)



colnames(ccl2_score) <- c(
  "CCL2_score",
  "Group"
)



# Define group order
ccl2_score$Group <- factor(
  ccl2_score$Group,
  levels = c(
    "Vector",
    "MAGI3"
  )
)



# Wilcoxon test
wilcox.test(
  CCL2_score ~ Group,
  data = ccl2_score
)



# Visualize CCL2 signature score
ggplot(
  ccl2_score,
  aes(
    x = Group,
    y = CCL2_score,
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
# 12. MAGI3 expression analysis
############################################################


# Extract MAGI3 expression values
Magi3_expression <- FetchData(
  Epi,
  vars = c(
    "Magi3",
    "group2"
  )
)



colnames(Magi3_expression) <- c(
  "MAGI3",
  "Group"
)



# Define group order
Magi3_expression$Group <- factor(
  Magi3_expression$Group,
  levels = c(
    "Vector",
    "MAGI3"
  )
)



# Wilcoxon test for MAGI3 expression
wilcox.test(
  MAGI3 ~ Group,
  data = Magi3_expression
)



# Plot MAGI3 expression distribution
ggplot(
  Magi3_expression,
  aes(
    x = Group,
    y = MAGI3,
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
# 13. Correlation analysis between MAGI3 expression
#     and STAT3/CCL2 signature scores
############################################################


# Combine MAGI3 expression with pathway scores
correlation_data <- FetchData(
  Epi,
  vars = c(
    "Magi3",
    "STAT3_down_in_MAGI3_strict1",
    "CCL2_signature1",
    "group2"
  )
)



colnames(correlation_data) <- c(
  "MAGI3",
  "STAT3_score",
  "CCL2_score",
  "Group"
)



############################################################
# 14. Correlation between MAGI3 and STAT3 signature
############################################################


cor.test(
  correlation_data$MAGI3,
  correlation_data$STAT3_score,
  method = "spearman"
)



ggplot(
  correlation_data,
  aes(
    x = MAGI3,
    y = STAT3_score
  )
) +
  geom_point(
    size = 1
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE
  ) +
  stat_cor(
    method = "spearman"
  ) +
  theme_classic()



############################################################
# 15. Correlation between MAGI3 and CCL2 signature
############################################################


cor.test(
  correlation_data$MAGI3,
  correlation_data$CCL2_score,
  method = "spearman"
)



ggplot(
  correlation_data,
  aes(
    x = MAGI3,
    y = CCL2_score
  )
) +
  geom_point(
    size = 1
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE
  ) +
  stat_cor(
    method = "spearman"
  ) +
  theme_classic()



############################################################
# 16. Expression visualization of representative genes
############################################################


# Define genes of interest
marker_genes <- c(
  "Stat3",
  "Ccl2",
  "Osmr",
  "Cish",
  "Bcl2l1",
  "Myc"
)



# Retain genes detected in the dataset
marker_genes <- marker_genes[
  marker_genes %in% rownames(Epi)
]



############################################################
# 17. FeaturePlot visualization
############################################################


FeaturePlot(
  Epi,
  features = marker_genes,
  reduction = "tsne",
  split.by = "group2"
)



############################################################
# 18. DotPlot visualization
############################################################


DotPlot(
  Epi,
  features = marker_genes,
  group.by = "group2"
) +
  RotatedAxis()



############################################################
# 19. Average expression heatmap
############################################################


# Calculate average expression by group
avg_expression <- AverageExpression(
  Epi,
  features = marker_genes,
  group.by = "group2"
)



avg_expression <- avg_expression$RNA



pheatmap(
  avg_expression,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE
)



############################################################
# 20. Export processed metadata and scores
############################################################


# Export cell-level metadata
metadata_export <- Epi@meta.data


write.csv(
  metadata_export,
  file = "Tumor_cell_metadata_with_scores.csv",
  row.names = TRUE
)



# Export pathway score information
score_export <- FetchData(
  Epi,
  vars = c(
    "Magi3",
    "STAT3_down_in_MAGI3_strict1",
    "CCL2_signature1",
    "group2"
  )
)



write.csv(
  score_export,
  file = "MAGI3_STAT3_CCL2_signature_scores.csv",
  row.names = TRUE
)



############################################################
# 21. Save final Seurat object
############################################################


save(
  Epi,
  file = "Tumor_cell_MAGI3_STAT3_CCL2_analysis.Rdata"
)



############################################################
# End of analysis
############################################################