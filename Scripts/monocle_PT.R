library(monocle)
library(dplyr)
library(Seurat)
library(patchwork)
library(harmony)
library(RColorBrewer)
library(colorRamps)
library(pheatmap)

setwd('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_spatial_transcriptome/')

sample_list=c("s3")
sample_dir=c("./Report_Data/Pinus_tabuliformis/YSH4/manually_filtered/subdata/L7_mf")

#laod samples
for (i in 1:length(sample_list)) {
  sample=sample_list[i]
  folder=sample_dir[i]
  data <- Read10X(data.dir = folder)
  
  TenX_data <- CreateSeuratObject(counts = data, project = sample)
  TenX_data$stim <- sample
  
  assign(sample,TenX_data)
}

mnc = as(as.matrix(YSH4@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = YSH4@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc),row.names = row.names(mnc))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds = newCellDataSet(mnc,
                     featureData = fdata,
                     phenoData = pdata,
                     lowerDetectionLimit = 0.5,
                     expressionFamily = negbinomial.size())
##估计size factors 和 dispersion
cds = estimateSizeFactors(cds)#标准化细胞之间的mRNA差异
cds = estimateDispersions(cds)#计算基因方差用于后续的差异分析
##过滤低质量细胞
cds = detectGenes(cds, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds), num_cells_expressed >= 10))
##降维
cds = reduceDimension(
  cds, max_components = 3, num_dim = 20, reduction_method = 'DDRTree', verbose = TRUE)
cds = orderCells(cds)
cds = orderCells(cds, root_state = 7)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势
p1 = plot_cell_trajectory(cds, color_by = "State")
p2 = plot_cell_trajectory(cds, color_by = "Pseudotime")
p3 = plot_cell_trajectory(cds, color_by = "clusters") 
p4 = plot_cell_trajectory(cds, color_by = "orig.sample")
plot_cell_trajectory(cds, color_by = "clusters") + facet_wrap(~clusters, nrow=3)
p5 = plot_cell_trajectory(cds, color_by = "clusters") + scale_color_manual(values = c(
  '#84bf96', 
  '#279e68', 
  '#decb00', 
  '#4e72b8', 
  '#f47920', 
  '#94d6da', 
  '#279e68', 
  '#84bf96', 
  '#1f77b4', 
  '#ff7f0e', 
  '#279e68', 
  '#e377c2', 
  '#aa40fc', 
  '#8c564b', 
  '#d62728', 
  '#b5bd61', 
  '#17becf', 
  '#aec7e8'
))
p1 + p2 + p3 + p4
