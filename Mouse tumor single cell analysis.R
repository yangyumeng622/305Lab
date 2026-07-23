rm(list = ls()) # Remove all existing objects from the workspace
# Analysis step description
# Set working directory manually before running
#Load required packages
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(devtools)
# install_github("immunogenomics/harmony")
library(harmony)
# remove.packages("Seurat")
# Analysis step description
dir_name <- list.files("Data/")
dir_name
# Analysis step description
dir_name=list.files("Data/")
scRNAlist <- list()
for(i in 1:length(dir_name)){
  counts <- Read10X(data.dir = paste("E:/Acer2/02.singlecell/BULK/BULK6.2/Data/", dir_name[i], sep = ""))
  scRNAlist[[i]] <- CreateSeuratObject(counts, project = dir_name[i],min.cells = 3, min.features = 300)
}
# Analysis step description

# for (i in seq_along(dir_name)){
# Analysis step description
# }
# 
# ### create seurat objects from cellranger files
# for (i in seq_along(dir_name)){
#   assign(paste0("seu_obj", i), CreateSeuratObject(counts = eval(parse(text = paste0("scs_data", i))), project = dir_name[i], min.cells = 3))
# }
# Analysis step description

# Analysis step description
for(i in 1:length(scRNAlist)){
  sc <- scRNAlist[[i]]
  # 🟢 mitochondrial genes (mouse)
  sc[["mt_percent"]] <- PercentageFeatureSet(sc, pattern = "^mt-")
  # 🔴 hemoglobin genes (mouse)
  HB_genes <- c(
    "Hba-a1", "Hba-a2",
    "Hbb-bs", "Hbb-bt", "Hbb-bh1", "Hbb-y"
  )
  HB_genes <- HB_genes[HB_genes %in% rownames(sc)]
  sc[["HB_percent"]] <- PercentageFeatureSet(sc, features = HB_genes)
  scRNAlist[[i]] <- sc
  rm(sc)
}
# Analysis step description

# Analysis step description
violin_before <- list()
for(i in 1:length(scRNAlist)){
  violin_before[[i]] <- VlnPlot(scRNAlist[[i]],
                                features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), 
                                pt.size = 0.01, 
                                ncol = 4) 
}
# Analysis step description
violin_before_merge <- CombinePlots(plots = violin_before,nrow=length(scRNAlist),legend='none')
# Analysis step description
violin_before_merge
# Analysis step description
ggsave("violin_before_merge.pdf", plot = violin_before_merge, width = 49, height =49)

violin_before

# Analysis step description
scRNAlist <- lapply(X = scRNAlist, FUN = function(x){
  x <- subset(x, 
              subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & 
                mt_percent < 10 & 
                HB_percent < 3 & 
                nCount_RNA < quantile(nCount_RNA,0.97) & 
                nCount_RNA > 1000)})
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description
View(scRNAlist[[1]]@meta.data)
# Analysis step description


# Analysis step description
scRNAlist <- merge(x=scRNAlist[[1]],y=scRNAlist[-1])
# Analysis step description
table(scRNAlist[[]]$orig.ident)
# HC1  HC2   T1   T2 
# 5872 7143 1681 1904 
# Analysis step description
# Analysis step description
violin_after <- VlnPlot(scRNAlist,
                        features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), 
                        pt.size = 0.01,
                        ncol = 4)
# Analysis step description
violin_after
# Analysis step description
ggsave("vlnplot_after_qc.pdf", plot = violin_after, width = 15, height =7) 

# Analysis step description
# Analysis step description
scRNAlist <- NormalizeData(scRNAlist) %>% # Data 归一化处理
  FindVariableFeatures(selection.method = "vst",nfeatures = 3000) %>% #筛选高变基因
  ScaleData() %>% #Data 标准化
  RunPCA(npcs = 30, verbose = T)#npcs：计算和存储的PC数（默认为 50）
a=DimPlot(scRNAlist,reduction = "pca",group.by = "orig.ident")
# Analysis step description
a

# Analysis step description
# Analysis step description
top15 <- head(VariableFeatures(scRNAlist), 15) 
plot1 <- VariableFeaturePlot(scRNAlist) 
plot2 <- LabelPoints(plot = plot1, points = top15, repel = TRUE, size=3) 
# Analysis step description
feat_15 <- CombinePlots(plots = list(plot1,plot2),legend = "bottom")
feat_15
# Analysis step description
ggsave(file = "feat_15.pdf",plot = feat_15,he = 10,wi = 15 )


# Analysis step description
scRNAlist <- JoinLayers(scRNAlist)#连接layers层的countData 

# Analysis step description
# Analysis step description
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = rownames(scRNAlist))
# Analysis step description
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = rownames(scRNAlist))
# Analysis step description
scRNAlist <- CellCycleScoring(object=scRNAlist,  g2m.features=g2m_genes,  s.features=s_genes)
scRNAlist=CellCycleScoring(object = scRNAlist, 
                           s.features = s_genes, 
                           g2m.features = g2m_genes, 
                           set.ident = TRUE)#set.ident 是否给每个Cell 标注一个Cell 周期标签
scRNAlist <- CellCycleScoring(object=scRNAlist,  g2m.features=g2m_genes,  s.features=s_genes)
p4=VlnPlot(scRNAlist, features = c("S.Score", "G2M.Score"), group.by = "orig.ident", 
          ncol = 2, pt.size = 0.1)
p4
scRNAlist@meta.data  %>% ggplot(aes(S.Score,G2M.Score))+geom_point(aes(color=Phase))+
  theme_minimal()

####Harmony batch correction####
# Analysis step description
scRNA_harmony <- RunHarmony(scRNAlist, group.by.vars = "orig.ident")
scRNA_harmony@reductions[["harmony"]][[1:5,1:5]]
b=DimPlot(scRNA_harmony,reduction = "harmony",group.by = "orig.ident")
# Analysis step description
b
# Analysis step description
pca_harmony_integrated <- CombinePlots(list(a,b),ncol=1)
pca_harmony_integrated
# Analysis step description


# Analysis step description
# Analysis step description
# Analysis step description
ElbowPlot(scRNA_harmony, ndims=50, reduction="harmony")
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:15) %>% FindClusters(resolution = 0.05)#分辨率可以自己调
# Analysis step description
scRNA_harmony <- RunTSNE(scRNA_harmony, reduction = "harmony", dims = 1:15)
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:15)

# Analysis step description
umap_integrated1 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")
umap_integrated2 <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE)
tsne_integrated1 <- DimPlot(scRNA_harmony, reduction = "tsne", group.by = "orig.ident") 
tsne_integrated2 <- DimPlot(scRNA_harmony, reduction = "tsne", label = TRUE)
# Analysis step description
umap_tsne_integrated <- CombinePlots(list(tsne_integrated1,tsne_integrated2,umap_integrated1,umap_integrated2),ncol=2)
# Analysis step description
umap_tsne_integrated
# Analysis step description
ggsave("umap_tsne_integrated.pdf",umap_tsne_integrated,wi=25,he=15)
# Analysis step description
save(scRNA_harmony,scRNAlist,file = "scdata2.Rdata")

table(scRNA_harmony@meta.data$seurat_clusters)
# Analysis step description
# Analysis step description
for (i in c(10, 15, 20, 25, 30)) {
  scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:i) %>% FindClusters(resolution = 0.2)
  scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:i)
  plot_i <- print(DimPlot(scRNA_harmony, reduction = "umap", label = TRUE, pt.size = 1, repel = TRUE, label.size = 5) + labs(title = paste0("dims: ", i)))
  plotname <- paste("plot_", i, sep = "")
  assign(plotname, plot_i)#assign() 函数将 plot_i 赋值给 plotname
  print(plot_i)
}
p = plot_10 + plot_15 + plot_20 + plot_25 + plot_30 + plot_layout( ncol = 3 )
ggsave( p, filename = "dims.15-40.pdf", width = 15, height = 8 )
print(plot_40)

# Analysis step description
# Analysis step description
# BiocManager::install("rlang")
# install.packages("ggplot2")
library(clustree)
set.seed(123)
# Analysis step description
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:30)
scRNA_harmony <- FindClusters(
  object = scRNA_harmony,
  resolution = c( seq( 0.1, 1, 0.1) ) # 分辨率从 0.1,-1，间隔 0.1 一档
)
# Analysis step description
# scRNA_harmony@meta.data <- scRNA_harmony@meta.data[, -which(colnames(scRNA_harmony@meta.data) == "RNA_snn_res.1.5")]

# Visualization 
clustree(scRNA_harmony@meta.data, prefix = "RNA_snn_res.")
ggsave( filename = "分群clustree.pdf", width = 12, height = 9 )

# Analysis step description
colnames(scRNA_harmony@meta.data)
table( scRNA_harmony$RNA_snn_res.0.4 )

p1 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.1", 
              label = T, repel = F, shuffle = T )
#
p2 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.2", 
              label = T, repel = F, shuffle = T )
#
p3 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.3", 
              label = T, repel = F, shuffle = T )
#
p4 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.4", 
              label = T, repel = F, shuffle = T )
#
p5 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.5", 
              label = T, repel = F, shuffle = T )
#
p6 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.6", 
              label = T, repel = F, shuffle = T )
#
p7 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.7", 
              label = T, repel = F, shuffle = T )
#
p8 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.8", 
              label = T, repel = F, shuffle = T )
#
p9 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.9", 
              label = T, repel = F, shuffle = T )
#
p10 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.1", 
               label = T, repel = F, shuffle = T )
#
p = p1 + p2 + p3 + p4 + p5 + p6 + p7+ p8+ p9+ p10 +plot_layout( ncol = 5 )
ggsave( p, filename = "RNA_snn_res.0.1-1.pdf", width = 25, height = 10 )
p
p3 = DimPlot( scRNA_harmony, reduction = "umap", group.by = "RNA_snn_res.0.5", 
              label = T, repel = F, shuffle = T ,pt.size = 1,label.size = 5)  
p3
# plot1 =DimPlot(scRNA_harmony, group.by = "RNA_snn_res.0.2",reduction = "umap",label = T,pt.size = 1,repel = F,label.size = 5) 

# Analysis step description
# Analysis step description
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.5)
table(scRNA_harmony@meta.data$seurat_clusters)
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:30)#dims是之前选定的PC数

#UMAP
plot1 =DimPlot(scRNA_harmony, reduction = "umap",label = T, repel = F, shuffle = T ,pt.size = 1,label.size = 4.5) 
theme(text = element_text(size = 9))  # 调整字体大小为12
plot1
ggsave( filename = "Umap_dim30-reso0.5.pdf", width = 12, height = 9 )
save(scRNA_harmony,file = "scRNA_harmony_res0.6dim30.Rdata")

#### Cell Annotation ####
# Differential expression analysis
# Set working directory manually before running
load("3.scRNA_harmony_res0.6dim30Annotation 前.Rdata")
markers <- FindAllMarkers(object = scRNA_harmony, test.use="wilcox" ,
                          only.pos = TRUE,
                          logfc.threshold = 0.25)

# Analysis step description
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val_adj<0.05)
#Select significant marker genes
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC) #将每个cluster lgFC排在前10的marker基因挑选出来
# top15 = all.markers %>% group_by(cluster) %>% top_n(n = 15, wt = avg_log2FC)
View(top10)
write.csv(top10,"12cluster_top10.csv",row.names = T)
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description
# Analysis step description

# Visualization maker
DoHeatmap(scRNA_harmony, features = top10$gene, slot="data") + NoLegend()#slot默认使用scaledata里边只有2k个高变gene表达 这里要使用dataData ，不然有些gene会找不到表达量
VlnPlot(scRNA_harmony,features = top10$gene[1:10])#选前10个makergene看看,这里选的都是cluster0的差异基因

# Analysis step description
VlnPlot(scRNA_harmony,features = c("PTPRC","MS4A1"))

# ggsave(filename="plot.pdf",width = 210,height = 297,units = "mm")

# Analysis step description
View(scRNA_harmony@meta.data)#seurat_clusters这一列存放了每个Cell 对应的cluster
table(scRNA_harmony@meta.data$seurat_clusters)#可以查看每个cluster有多少个Cell 

# http://bio-bigdata.hrbmu.edu.cn/CellMarker/
# Analysis step description
library(ggplot2) 
# Analysis step description
p <- DotPlot(scRNA_harmony, features = top10$gene[1:10],
             assay='RNA' ,group.by = 'seurat_clusters' ) + coord_flip()+ggtitle("")

#Annotation marker
markers <- c("Cd19","Ms4a1","Cd79a", # B cells
             "Csf1r","Cd68","Aif1",#Myeloid cells
             "Cd3d","Cd3e","Cd3g","Klrd1","Nkg7", # T/NK cells
             "Ehd3","Igfbp7",'Dnase1I3', # Endothelial cells
             "Antxr1","Daam2","Col3a1", # Fibroblasts
             "S100a9","Retnlg","Stfa2l1",#G-MDSCs
             "Top2a","Birc5",'Cldn6','Mki67',
             "Ccnb1","Cenpf","Kif20a","Ube2c"
             #"Dscc1","Gins2","Mcm2","Chek1",
             #"Aspn","Mt4","Dmp1","Pthlh","Cpn1",
             )# Tumor cells

# Analysis step description
library(ggplot2)
DotPlot(scRNA_harmony,features = markers)+coord_flip()+scale_color_gradientn(colours = c('#EEE5DE','#FFE7BA','#FF3030'))+ theme(text = element_text(size = 10))+ theme(axis.text.x = element_text(angle = 45, hjust = 1))  # 设置Y轴文本角度为45度并调整对齐方式  # 调整文本大小为14
library(ggplot2)
library(Seurat)

DotPlot(scRNA_harmony, features = markers) + 
  coord_flip() + 
  # Analysis step description
  scale_color_gradientn(colours = c('#E8DCC4', '#FF4500', '#8B0000'))+ 
  # Analysis step description
  theme(
    # Analysis step description
    text = element_text(size = 14), 
    
    # Analysis step description
    axis.text.x = element_text(size = 11,  face = "bold"), 
    
    # Analysis step description
    axis.text.y = element_text(size = 11, face = "bold"),
    
    # Analysis step description
    legend.title = element_text(size = 10, face = "bold"),
    
    # Analysis step description
    legend.text = element_text(size = 10, face = "bold")
  )

# 0 1 2 5 6 8 3 7   # Tumor cell
# 9 11 15          # T/NK cells
#17 4 10          # Myeloid cells
#16              # Endothelial cells
#12             # Fibroblasts
#14            # B cells
#13           # G-MDSCs
#18          # Normal intestinal epithelial

head(scRNA_harmony@active.ident)
DimPlot(scRNA_harmony,
        reduction = "umap",
        group.by = NULL,
        label = TRUE)

Idents(scRNA_harmony)<-scRNA_harmony$active_cluster
scRNA_harmony <- subset(scRNA_harmony, subset = seurat_clusters != 18)
scRNA_harmony$active_cluster <- Idents(scRNA_harmony)

DimPlot(scRNA_harmony, label = TRUE)
Idents(scRNA_harmony)
# 0 1 2 5 6 8 3 7   # Tumor cell
# 9 11 15          # T/NK cells
#17 4 10          # Myeloid cells
#16              # Endothelial cells
#12             # Fibroblasts
#14            # B cells
#13           # G-MDSCs
#18          # Normal intestinal epithelial
new.cluster.ids <- c("Tumor cell",              #0
                     "Tumor cell",              #1
                     "Tumor cell",              #2
                     "Tumor cell",              #3
                     "Myeloid cells",           #4
                     "Tumor cell",              #5
                     "Tumor cell",              #6
                     "Tumor cell",              #7
                     "Tumor cell",              #8
                     "T/NK cells",              #9
                     "Myeloid cells",           #10
                     "T/NK cells",              #11
                     "Fibroblasts",             #12
                     "G-MDSCs",                 #13
                     "B cells",                 #14
                     "T/NK cells",              #15
                     "Endothelial cells",       #16
                     "Myeloid cells"            #17
                     )#Annotation 需要一一对应，顺序就是0-17（末端分型）
names(new.cluster.ids) <- levels(scRNA_harmony)
scRNA_harmony<- RenameIdents(scRNA_harmony, new.cluster.ids)
scRNA_harmony$celltype<- scRNA_harmony@active.ident
# Analysis step description
# Analysis step description
Idents(scRNA_harmony) <- scRNA_harmony@meta.data$active_cluster
DimPlot(scRNA_harmony,reduction = "umap", label = TRUE, pt.size = 0.6) + NoLegend()+ theme(text = element_text(size = 10)) 
saveRDS(myeloid_cells, file = "myeloid_cells_annotated.rds")
Idents(seurat_merge_v5) <- seurat_merge_v5@meta.data$seurat_clusters
DimPlot(seurat_merge_v5,reduction = "umap", label = TRUE, pt.size = 0.6) + NoLegend()+ theme(text = element_text(size = 10)) 
# Analysis step description
seurat_merge_v5<- AddMetaData(seurat_merge_v5, cluster.label, col.name = "cellType_1")
seurat_merge_v5$cellType_1 <- factor(seurat_merge_v5$cellType_1, levels = unique(data.merge.harmony$cellType_1))
Idents(seurat_merge_v5)
#p <- DimPlot(data.merge.harmony,group.by = "type",raster=FALSE,label = T,cols = c("#F88D51",'#A31D1D',"#2F8AC4",'#7700FF', '#a6bddb',"#E73F74"))+NoLegend()
seurat_merge_v5$cellType_1 <- factor(seurat_merge_v5$cellType_1, levels = unique(seurat_merge_v5$cellType_1))

# Analysis step description
DimPlot(scRNA_harmony,reduction = "umap",raster = FALSE, label = TRUE,split.by ="type" ) + 
  NoLegend() + theme(text = element_text(size = 10), legend.position = "right")

FeaturePlot(scRNA_harmony,features = c("Magi3"),cols=c("gray","red"),min.cutoff = "q10")

####Extract metadata and update sample information####
meta46 <- scRNA_harmony@meta.data
write.csv(meta46,'原始样本信息.csv',row.names = T)
mydf <- read.csv(file = '样本信息修改1.csv' ,  check.names = F) 
colnames(mydf)[1] <-"barcodes"
#row.names(mydf)=mydf$barcodes
#mydf=mydf[,-1]
# Analysis step description
scRNA_harmony <- scRNA_harmony %>%
  AddMetaData(mydf)
scRNA_harmony <- JoinLayers(scRNA_harmony)
save(scRNA_harmony,file = "4.scRNA_harmony_res0.6dim30Annotation 后.Rdata")

# Analysis step description
library(Seurat)
library(dplyr)
library(ggplot2)
# Set working directory manually before running
load("4.scRNA_harmony_res0.6dim30Annotation 后.Rdata")
p <- FeaturePlot(
  scRNA_harmony,
  features = "Magi3",
  reduction = "tsne",
  cols = c("gray", "#0000FF"),
  pt.size = 0.7,
  #split.by = "group2",
  keep.scale = "feature"
  #order = TRUE
)
p & theme(
  legend.position = "right",
  legend.title = element_text(size = 12),
  legend.text = element_text(size = 10)
)

# Analysis step description
Magi3_exp <- FetchData(
  scRNA_harmony,
  vars = c("Magi3", "celltype")
)
# Analysis step description
colnames(Magi3_exp) <- c("Magi3_expr", "celltype")
# Analysis step description
head(Magi3_exp)
# Analysis step description
write.csv(
  Magi3_exp,
  file = "Magi3_expression_by_celltype.csv",
  row.names = TRUE
)
library(Seurat)
library(dplyr)
library(ggplot2)
Magi3_exp <- FetchData(
  scRNA_harmony,
  vars = c("Magi3", "celltype")
)
colnames(Magi3_exp) <- c("Magi3_expr", "celltype")
write.csv(
  Magi3_exp,
  file = "Magi3_expression_by_celltype2_all_cells.csv",
  row.names = TRUE
)
p <- ggplot(Magi3_exp, aes(x = celltype, y = Magi3_expr, fill = celltype)) +
  geom_boxplot(outlier.size = 0.2, width = 0.65) +
  theme_classic() +
  labs(
    x = "Cell type",
    y = "Magi3 expression",
    title = "Magi3 expression in different cell types"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(size = 13),
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.position = "none"
  )
p
ggsave("Magi3_boxplot_celltype2_all_cells.pdf", p, width = 8, height = 5)
ggsave("Magi3_boxplot_celltype2_all_cells.png", p, width = 8, height = 5, dpi = 300)