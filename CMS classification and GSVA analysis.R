rm(list = ls()) # 删除已存在的所有变量
#TCGA-GSVA基因集变异分析
setwd('E:/Acer2/◆STAT3文章/Add/')
setwd('E:/Acer2/◆STAT3文章/Add/GSVA/Inflammation')
setwd('C:/Users/Fancy/Desktop/GY分析')
setwd('G:/0804数据分析/GSE40967矩阵')
setwd('G:/0804数据分析/GSE40967矩阵')
setwd('E:/Acer2/◆STAT3文章/Add')
setwd('E:/Acer2/◆STAT3文章/Add/03.通路分析/gmt')
#BiocManager::install("GSVA")
library(ggplot2)
library(ComplexHeatmap) 
library(clusterProfiler) 
library(GSVA) 
library(GSEABase)
library(dplyr) 
library(data.table) 
library(tidyverse)
COAD <- read.csv("TCGA-COADREAD-Tag匹配.csv", check.names = FALSE, header = TRUE, row.names = 1)
COAD <- log2(COAD+1)
# https://www.gsea-msigdb.org/gsea/login.jsp下载经典的基因集
# MSigDB数据库提供的基因集，自己可以根据情况选择，比如去下载免疫相关基因集
gene_set <- getGmt("C.gmt")

# 添加样本注释（tumor 和 normal 分组）：
group <- factor(rep(c("CAC", "CRC"), c(ncol(COAD)-62, 62)))
table(group)  # 查看每组的样本数量
# CAC  CRC 
# 16   62 
annotation <- data.frame(group)
rownames(annotation) <- colnames(COAD)
head(annotation)

#将COAD转化为矩阵
COAD <- as.matrix(COAD)
#执行GSVA#
ssGSEA_param <- ssgseaParam(
  exprData = COAD,  # 输入矩阵格式的表达谱数据
  geneSets = gene_set,    # 输入准备好的基因集
  minSize = 1,             # 纳入分析的最小基因集包含的基因数目
  maxSize = Inf,           # 超过此值，该基因集则不会被纳入分析，Inf为无上限
  alpha = 0.25,            # ssGSEA的权重，如果不理解此参数，可查看原理篇中的ssGSEA
  normalize = TRUE       # 是否对输入的表达谱矩阵进行归一化：最小值和最大值之间的绝对差值对分数进行归一
)

# 将设置好的参数传给gsva函数进行ssGSEA分析
ssGSEA_mat <- gsva(
  ssGSEA_param,            # 设置好的分析参数
  verbose = TRUE           # 将给出分析过程的信息
)

# 得到数据框格式的ssGSEA分析
ssGSEA_result <- as.data.frame(ssGSEA_mat)

write.csv(ssGSEA_result, file = "TCGA_HALLMARK_IL6_JAK_STAT3_SIGNALING.v2025.1.Hs.gmt.csv")
# GSVA分析结果：
# 行名就是富集的通路，列名为样本名，值就是对应通路的GSVA得分。


# 我们做完GSVA之后，结果要怎么进行下一步分析呢：
# 聚类：通过GSVA得到的样本富集得分，可以用于对样本进行聚类分析，可以对样本进行分型。
# 差异分析：GSVA结果还可以使用limma包进行差异分析，获得差异通路。
# 机器学习/深度学习模型的输入：GSVA结果可以用于构建分类器，对样本进行预测，例如将肿瘤样本与正常样本进行区分，或预测不同临床亚型。
# 与表型关联：将GSVA得分与临床特征或表型数据相关联，可以发现基因集富集与特定生物学表型之间的关联。


## 结果绘制热图
library(dendextend)
library(circlize)
library(RColorBrewer)
colors = colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")))(100)
values <- seq(-0.8, 0.8, length.out = 101)[-101]
col_fun = colorRamp2(values, colors)

# 创建注释对象
# top_annotation <- HeatmapAnnotation(df = annotation, col = list(Type = c("normal" = "blue", "tumor" = "red")))
Heatmap(ssGSEA_result, name = "GSVA", col = col_fun,cluster_rows = T,cluster_columns = F,show_row_names = F,
        show_column_names = F,column_split = annotation$group_list)

# 按照第二列 'group' 进行排序
annotation <- annotation[order(annotation$group_list == "CRC", decreasing = TRUE), , drop = FALSE]
####WRITE####
write.csv(ssGSEA_result,'ssGSEA_result_大肠炎.csv',row.names = T)



# 我们使用 limma 分析差异通路
#差异分析
head(annotation)
library(TCGAbiolinks)
# 选择 annotation$group_list 中为 "tumor" 的样本
tumor_samples <- rownames(annotation)[annotation$group_list == "tumor"]
# 选择 annotation$group_list 中为 "normal" 的样本
normal_samples <- rownames(annotation)[annotation$group_list == "normal"]
# 使用选择的样本进行差异表达分析
DEA.gs <- TCGAanalyze_DEA(
  mat1 = gsva_result[, tumor_samples],
  mat2 = gsva_result[, normal_samples],
  metadata = FALSE,
  pipeline = "limma",
  Cond1type = "Tumor",
  Cond2type = "Normal",
  fdr.cut = 0.05,
  logFC.cut = 0.5
)


####可能跑不通####
###############绘制热图##############
dfSample <- data.frame(Group =c(rep("ST11-K47",5),rep("ST11-K64",5),rep("ST23-K1",5),rep("ST65-K2",5),rep("CR-c",5),rep("CS-c",5)))
rownames(dfSample) <- colnames(ssGSEA_result)
pdf("heatmap.pdf",height = 6,width=7)
pheatmap(gsva_result, 
         annotation_col=dfSample,
         fontsize=10, # 字体大小
         show_colnames = F, # 是否显示列名
         show_rownames=F,
         gaps_col  = c(5,10,15,20,25),
         color = colorRampPalette(c("#8075ad", "#f5edf0","#f5da73", "#ffb800"))(200),  # 指定热图的颜色
         annotation_legend=T , # 是否显示图例
         border_color=NA,  # 边框颜色 NA表示没有
         scale="row",  # 指定归一化的方式。"row"按行归一化，"column"按列归一化，"none"不处理
         cluster_rows = T, # 是否对行聚类
         cluster_cols = F,# 是否对列聚类
         annotation_names_col = TRUE, # 显示列注释名称
         annotation_names_row = F, 
         annotation_colors = list(
           Group = c("ST11-K47" = "#FFD47F","ST11-K64" = "#F7C1CF","ST23-K1" = "#F7C","ST65-K2" = "#1CF","CR-c" = "#7B92C7","CS-c"="#ADD9EE")))
dev.off()





