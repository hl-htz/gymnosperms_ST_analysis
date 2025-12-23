library(monocle)
library(dplyr)
library(Seurat)
library(patchwork)
library(harmony)
library(RColorBrewer)
library(colorRamps)
library(pheatmap)

setwd('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_spatial_transcriptome/')
source("./plot_pseudotime_heatmap1.R")

sample_list=c("s1","s2","s3")
sample_dir=c("./Report_Data/Gnetum_montanum/GMB3/manually_filtered/subdata/L7_mf",
             "./Report_Data/Gnetum_montanum/GMD26/manually_filtered/subdata/L7_mf",
             "./Report_Data/Gnetum_montanum/GME37/manually_filtered/subdata/L7_s11")

#laod samples
for (i in 1:length(sample_list)) {
  sample=sample_list[i]
  folder=sample_dir[i]
  data <- Read10X(data.dir = folder)
  
  TenX_data <- CreateSeuratObject(counts = data, project = sample)
  TenX_data$stim <- sample
  
  assign(sample,TenX_data)
}

s1.cell.annotation <- read.csv('./scanpy_output_v2/GMB3_annotation.csv', row.names=1)
s1.cell.annotation <- unlist(s1.cell.annotation$clusters)
s2.cell.annotation <- read.csv('./scanpy_output_v2/GMD26_annotation.csv', row.names=1)
s2.cell.annotation <- unlist(s2.cell.annotation$merged_clusters)
s3.cell.annotation <- read.csv('./scanpy_output_v2/GME37_annotation_L7.csv', row.names=1)
s3.cell.annotation <- unlist(s3.cell.annotation$clusters)

# 导入细胞分类结果
s1$clusters <- paste("GMB3", as.character(s1.cell.annotation), sep = "_")
s1$orig.sample <- "GMB3"
s2$clusters <- paste("GMD26", as.character(s2.cell.annotation), sep = "_")
s2$orig.sample <- "GMD26"
s3$clusters <- paste("GME37", as.character(s3.cell.annotation), sep = "_")
s3$orig.sample <- "GME37"

# Merge the 3 Seurat objects (sample type tags are kept in object@meta.data$orig.ident)
GM.merged <- merge(s1, s2, project = "GM_merged")

# Temporarily join the layers for preprocessing
GM.merged[["RNA"]] <- JoinLayers(GM.merged[["RNA"]])

### Dimensionality reduction and clustering ###
# Normalization
GM.merged <- NormalizeData(GM.merged, normalization.method = "LogNormalize", scale.factor = 10000)

# Find variable features
GM.merged <- FindVariableFeatures(GM.merged, selection.method = "vst", nfeatures = 2000)

# Scale the data
all.genes <- rownames(GM.merged)
GM.merged <- ScaleData(GM.merged, features = all.genes)
# Run PCA
GM.merged <- RunPCA(GM.merged, features = VariableFeatures(object = GM.merged))


GB.merged <- RunUMAP(GB.merged, dims = 1:10)
DimPlot(GB.merged, reduction = "umap") #显示聚类标签

# # re-split the layers for intergration
# GB.merged[["RNA"]] <- split(GB.merged[["RNA"]], f = GB.merged$orig.sample)
# # Integration
# GB.merged <- IntegrateLayers(
#   object = GB.merged,
#   method = CCAIntegration, 
#   orig.reduction = "pca",
#   new.reduction = "integrated.cca",
#   verbose = TRUE)
# # re-join layers after integration
# GB.merged[["RNA"]] <- JoinLayers(GB.merged[["RNA"]])
# 
# GB.merged = RunUMAP(GB.merged, dims = 1:10, reduction ='integrated.cca')
# DimPlot(GB.merged, reduction = "umap", group.by = c('orig.sample', 'clusters')) #显示聚类标签

# # 保存RDS文件，为后续monocle读取
# saveRDS(GME37, file='./Seurat_output/GME37.rds')
# 
# 
# GME37_mnc.data <- readRDS('./Seurat_output/GME37.rds')

# expr_matrix <- as(as.matrix(GME37@assays$RNA@layers$counts), 'sparseMatrix')
# p_data <- GME37@meta.data
# f_data <- data.frame(gene_short_name = row.names(GME37),row.names = row.names(GME37))
# cds <- new_cell_data_set(expr_matrix, gene_metadata = f_data, cell_metadata = p_data)
# cds <- preprocess_cds(cds, num_dim=50)
# plot_pc_variance_explained(cds)
# cds <- reduce_dimension(cds)
# cds <- cluster_cells(cds, reduction_method='UMAP')
# cds <- learn_graph(cds)
# plot_cells(cds, color_cells_by='clusters', label_groups_by_cluster=FALSE, label_leaves=TRUE, label_branch_points=TRUE)
# cds <- order_cells(cds)
# fig1 <- plot_cells(cds, color_cells_by='pseudotime')
# fig2 <- plot_cells(cds, color_cells_by='clusters', label_groups_by_cluster=FALSE, label_leaves=FALSE, label_branch_points=FALSE, group_label_size=5)
# fig1 + fig2



saveRDS(GM.merged, file = './R_output/GM_B3D26_merged_for_monocle')
GM.merged <- readRDS(file = './R_output/GM_B3D26_merged_for_monocle')

#monocle2构建细胞发育轨迹
mnc1 = as(as.matrix(GM.merged@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = GM.merged@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc1),row.names = row.names(mnc1))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds0 = newCellDataSet(mnc1,
                     featureData = fdata,
                     phenoData = pdata,
                     lowerDetectionLimit = 0.5,
                     expressionFamily = negbinomial.size())
##估计size factors 和 dispersion
cds0 = estimateSizeFactors(cds0)#标准化细胞之间的mRNA差异
cds0 = estimateDispersions(cds0)#计算基因方差用于后续的差异分析
##过滤低质量细胞
cds0 = detectGenes(cds0, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds0), num_cells_expressed >= 10))
##降维
cds0 = reduceDimension(
  cds0, max_components = 3, num_dim = 20, reduction_method = 'DDRTree',residualModelFormulaStr = "~orig.sample + num_genes_expressed", verbose = TRUE)
cds0 = orderCells(cds0)
cds0 = orderCells(cds0, root_state = 7)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势
p1 = plot_cell_trajectory(cds0, color_by = "State")
p2 = plot_cell_trajectory(cds0, color_by = "Pseudotime")
p3 = plot_cell_trajectory(cds0, color_by = "clusters") 
p4 = plot_cell_trajectory(cds0, color_by = "orig.sample")
plot_cell_trajectory(cds0, color_by = "new_clusters") + facet_wrap(~new_clusters, nrow=3)
p1 + p2 + p3 + p4

saveRDS(cds0, file = './R_output/GM__monocled_cds')

#find differentially expressed genes
diff_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, qval < 0.01)
sig_genes = sig_genes[order(sig_genes$qval,decreasing=F),]
nrow(sig_genes)

temp=cds[head(row.names(sig_genes),10)[1:5],]

plot_genes_in_pseudotime(temp, color_by = "Pseudotime")
plot_genes_jitter(temp, grouping = "MySample", color_by = "MySample")
plot_genes_violin(temp, grouping = "MySample", color_by = "MySample")

#find time related genes
time_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~sm.ns(Pseudotime)")
time_genes <- subset(time_test_res, qval < 0.01)

exp_matrix=plot_pseudotime_heatmap1(cds[row.names(time_genes),], num_clusters=5, show_rownames=F, return_heatmap=T)
exp_matrix=plot_pseudotime_heatmap1(cds[row.names(sig_genes),], num_clusters=5, show_rownames=F, return_heatmap=T)

site_vec=rep(1,nrow(exp_matrix))

for(i in 1:nrow(exp_matrix)) {
  max_value=max(exp_matrix[i,])
  site=which(exp_matrix[i,]==max_value)
  if(site[1]<50) site_vec[i]=site[1]
  else site_vec[i]=site[length(site)]
}

exp_matrix=exp_matrix[order(site_vec),]

bks <- seq(-3.1, 3.1, by = 0.1)
hmcols <- blue2green2red(length(bks) - 1)

pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, show_colnames = F,color = hmcols)

new_site_vec=site_vec[order(site_vec)]
which(new_site_vec==1)
which(new_site_vec==100)

split=c(1,89,306,nrow(exp_matrix))
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, show_colnames = F,color = hmcols,gaps_row = split[2:(length(split)-1)]-1)




 #提取部分分组monocle
sub1 = subset(GM.merged, subset = clusters %in% c('GMB3_3', 'GMB3_4', 'GMB3_6', 'GMD26_4', 'GMD26_7'))
sub2 = subset(GM.merged, subset = clusters %in% c('GMB3_3', 'GMB3_6', 'GMD26_4', 'GMD26_7'))
sub3 = subset(GM.merged, subset = clusters %in% c('GMB3_4', 'GMB3_6', 'GMD26_4', 'GMD26_7'))
sub4 = subset(GM.merged, subset = clusters %in% c('GMD26_4', 'GMD26_7', 'GME37_8'))
sub5 = subset(GM.merged, subset = clusters %in% c('GMB3_1', 'GMD26_4', 'GMD26_7', 'GME37_8'))
sub6 = subset(GM.merged, subset = clusters %in% c('GMB3_1', 'GMD26_4', 'GMD26_7', 'GME37_8', 'GME37_11'))
sub7 = subset(GM.merged, subset = clusters %in% c('GMB3_2', 'GMD26_4', 'GMD26_7', 'GME37_8'))
sub8 = subset(GM.merged, subset = clusters %in% c('GMB3_1', 'GMB3_2', 'GMD26_4', 'GMD26_7', 'GME37_8'))
sub9 = subset(GM.merged, subset = clusters %in% c(
  'GMB3_1', 'GMB3_2', 'GMD26_3', 'GMD26_4', 'GMD26_7', 'GME37_7', 'GME37_8', 'GME37_9', 'GME37_11'))
sub10 = subset(GM.merged, subset = clusters %in% c(
  'GMB3_1', 'GMB3_2', 'GMD26_3', 'GMD26_4', 'GMD26_7', 'GME37_3', 'GME37_5', 'GME37_7', 'GME37_8', 'GME37_9', 'GME37_11'))
sub11 = subset(GM.merged, subset = clusters %in% c('GMD26_4', 'GMD26_7', 'GME37_8', 'GME37_11'))
sub12 = subset(GM.merged, subset = clusters %in% c(
  'GMB3_2', 'GMD26_3', 'GMD26_4', 'GMD26_7', 'GME37_7', 'GME37_8', 'GME37_9', 'GME37_11'))
sub13 = subset(GM.merged, subset = clusters %in% c('GMB3_2', 'GMD26_4', 'GMD26_7', 'GME37_8', 'GME37_11'))
sub14 = subset(GM.merged, subset = orig.sample == 'GME37')


#monocle2构建细胞发育轨迹
from = sub3
mnc = as(as.matrix(from@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = from@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc),row.names = row.names(mnc))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds = newCellDataSet(mnc,
                      featureData = fdata,
                      phenoData = pdata,
                      lowerDetectionLimit = 0.5,
                      expressionFamily = negbinomial.size()) %>%
##估计size factors 和 dispersion
  estimateSizeFactors() %>% #标准化细胞之间的mRNA差异
  estimateDispersions() %>% #计算基因方差用于后续的差异分析
##过滤低质量细胞
  detectGenes(min_expr = 0.1) %>%
  setOrderingFilter(row.names(subset(fData(.), num_cells_expressed >= 10))) %>%
##降维
  reduceDimension(
    max_components = 2, num_dim = 10, reduction_method = 'DDRTree', residualModelFormulaStr = "~orig.sample + num_genes_expressed", 
    verbose = TRUE) %>%
  orderCells()
cds = orderCells(cds, root_state = 2)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势

p01 = plot_cell_trajectory(cds, color_by = "State")
p02 = plot_cell_trajectory(cds, color_by = "clusters") + scale_color_manual(values=c(
  '#d62728', 
  '#e377c2', 
  '#7bbfea', 
  '#005831', 
))
p03 = plot_cell_trajectory(cds, color_by = "Pseudotime")
p04 = plot_cell_trajectory(cds, color_by = "orig.sample") + facet_wrap(~orig.sample, nrow=1)
p01 + p02 + p03
plot_cell_trajectory(cds, color_by = "clusters") + facet_wrap(~clusters, nrow=1)

cds134 <- cds[,cds$State %in% c('1', '3', '4')]
cds135 <- cds[,cds$State %in% c('1', '3', '5')]

#find differentially expressed genes
diff_test_res <- differentialGeneTest(cds12, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, qval < 0.5)
sig_genes = sig_genes[order(sig_genes$qval,decreasing=F),]
sig_genes <- read.csv('./R_output/GB_B2E0G0358_345_sig_genes.csv', header = TRUE)
nrow(sig_genes)
write.csv(sig_genes, './R_output/GB_G038_1235_sig_genes.csv')

#temp=cds[head(row.names(sig_genes),10)[1:5],]

#plot_genes_in_pseudotime(temp, color_by = "Pseudotime")
#plot_genes_jitter(temp, grouping = "MySample", color_by = "MySample")
#plot_genes_violin(temp, grouping = "MySample", color_by = "MySample")

#get differentially expressed genes
diff_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, qval < 0.5)
sig_genes = sig_genes[order(sig_genes$qval,decreasing=F),]

#find time related genes
time_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~sm.ns(Pseudotime)")
time_genes <- subset(time_test_res, qval < 0.5)
time_genes = time_genes[order(time_genes$qval,decreasing=F),]

#get expression matrix for plot
exp_matrix=plot_genes_branched_heatmap1(cds[row.names(sig_genes),], num_clusters=10, show_rownames=F, return_heatmap=T)
dim(exp_matrix)

site_vec=rep(1,nrow(exp_matrix))

for(i in 1:nrow(exp_matrix)) {
  max_value=max(exp_matrix[i,])
  site=which(exp_matrix[i,]==max_value)
  site=as.integer(median(site))
  if(site>ncol(exp_matrix)) site=ncol(exp_matrix)
  site_vec[i]=site
}

new_site_vec=site_vec[order(site_vec)]
which(new_site_vec==1)
which(new_site_vec==100 | new_site_vec==101)
which(new_site_vec==200)

exp_matrix=exp_matrix[order(site_vec),]

#plot heatmap
bks <- seq(-3.1, 3.1, by = 0.1)
hmcols <- blue2green2red(length(bks) - 1)

split=c(1,11,75,85,124,nrow(exp_matrix))
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, 
         show_colnames = F, color = hmcols, gaps_row = split[2:(length(split)-1)])


GMD26_012347_monocled <- exportCDS(cds, export_to = c("Seurat"), export_all = T)
