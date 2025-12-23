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
source("./plot_genes_branched_heatmap1.R")

sample_list=c("GB_s2", "GB_s3", "GM_s1", "GM_s3", "PT_s1", "PT_s3")
sample_dir=c("./Report_Data/Ginkgo_biloba/GBE40/manually_filtered/subdata/L7_mf",
             "./Report_Data/Ginkgo_biloba/GBG6/manually_filtered/subdata/L7_mf",
             "./Report_Data/Gnetum_montanum/GMB3/manually_filtered/subdata/L7_mf",
             "./Report_Data/Gnetum_montanum/GME37/manually_filtered/subdata/L7_s11",
             "./Report_Data/Pinus_tabuliformis/YSC2/manually_filtered/subdata/L7_mf",
             "./Report_Data/Pinus_tabuliformis/YSH4/manually_filtered/subdata/L7_mf")

#laod samples
for (i in 1:length(sample_list)) {
  sample=sample_list[i]
  folder=sample_dir[i]
  data <- Read10X(data.dir = folder)
  
  TenX_data <- CreateSeuratObject(counts = data, project = sample)
  TenX_data$stim <- sample
  
  assign(sample,TenX_data)
}

GB_s2.cell.annotation <- read.csv('./scanpy_output_v2/GBE40_annotation.csv', row.names=1)
GB_s2.cell.annotation <- unlist(GB_s2.cell.annotation$clusters)
GB_s3.cell.annotation <- read.csv('./scanpy_output_v2/GBG6_annotation.csv', row.names=1)
GB_s3.cell.annotation <- unlist(GB_s3.cell.annotation$clusters)
GM_s1.cell.annotation <- read.csv('./scanpy_output_v2/GMB3_annotation.csv', row.names=1)
GM_s1.cell.annotation <- unlist(GM_s1.cell.annotation$clusters)
GM_s3.cell.annotation <- read.csv('./scanpy_output_v2/GME37_annotation.csv', row.names=1)
GM_s3.cell.annotation <- unlist(GM_s3.cell.annotation$clusters)
PT_s1.cell.annotation <- read.csv('./scanpy_output_v2/YSC2_annotation.csv', row.names=1)
PT_s1.cell.annotation <- unlist(PT_s1.cell.annotation$clusters)
PT_s3.cell.annotation <- read.csv('./scanpy_output_v2/YSH4_annotation.csv', row.names=1)
PT_s3.cell.annotation <- unlist(PT_s3.cell.annotation$clusters)

# 导入细胞分类结果
GB_s2$clusters <- paste("GB_s2", as.character(GB_s2.cell.annotation), sep = "_")
GB_s2$orig.sample <- "GB_s2"
GB_s3$clusters <- paste("GB_s3", as.character(GB_s3.cell.annotation), sep = "_")
GB_s3$orig.sample <- "GB_s3"
GM_s1$clusters <- paste("GM_s1", as.character(GM_s1.cell.annotation), sep = "_")
GM_s1$orig.sample <- "GM_s1"
GM_s3$clusters <- paste("GM_s3", as.character(GM_s3.cell.annotation), sep = "_")
GM_s3$orig.sample <- "GM_s3"
PT_s1$clusters <- paste("PT_s1", as.character(PT_s1.cell.annotation), sep = "_")
PT_s1$orig.sample <- "PT_s1"
PT_s3$clusters <- paste("PT_s3", as.character(PT_s3.cell.annotation), sep = "_")
PT_s3$orig.sample <- "PT_s3"

GB_s2_5 <- subset(GB_s2, clusters %in% c("GB_s2_5"))
GB_s3_46 <- subset(GB_s3, clusters %in% c("GB_s3_4", "GB_s3_6"))


# Merge the 3 Seurat objects (sample type tags are kept in object@meta.data$orig.ident)
GB.merged <- merge(GB_s2, GB_s3, project = "GB_merged")
GM.merged <- merge(GM_s1, GM_s3, project = "GM_merged")
PT.merged <- merge(PT_s1, PT_s3, project = "PT_merged")

GB.merged <- subset(GB.merged, clusters %in% c("GB_s2_5", "GB_s3_4", "GB_s3_6"))
GM.merged <- subset(GM.merged, clusters %in% c("GM_s1_0", "GM_s3_7", "GM_s3_9"))
PT.merged <- subset(PT.merged, clusters %in% c("PT_s1_2", "PT_s3_1", "PT_s3_5"))

# Temporarily join the layers for preprocessing
# GM.merged[["RNA"]] <- JoinLayers(GM.merged[["RNA"]])

### Dimensionality reduction and clustering ###
# Normalization
# GM.merged <- NormalizeData(GM.merged, normalization.method = "LogNormalize", scale.factor = 10000)

# Find variable features
# GM.merged <- FindVariableFeatures(GM.merged, selection.method = "vst", nfeatures = 2000)

# Scale the data
# all.genes <- rownames(GM.merged)
# GM.merged <- ScaleData(GM.merged, features = all.genes)
# Run PCA
# GM.merged <- RunPCA(GM.merged, features = VariableFeatures(object = GM.merged))


# GB.merged <- RunUMAP(GB.merged, dims = 1:10)
# DimPlot(GB.merged, reduction = "umap") #显示聚类标签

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

GB.merged[["RNA"]] <- JoinLayers(GB.merged[["RNA"]])
GM.merged[["RNA"]] <- JoinLayers(GM.merged[["RNA"]])
PT.merged[["RNA"]] <- JoinLayers(PT.merged[["RNA"]])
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



saveRDS(GB.merged, file = './R_output/GB_E5G46_merged_for_monocle')
saveRDS(GM.merged, file = './R_output/GM_B0E79_merged_for_monocle')
saveRDS(PT.merged, file = './R_output/PT_C2H15_merged_for_monocle')
GB.merged <- readRDS(file = './R_output/GB_E5G46_merged_for_monocle')
GM.merged <- readRDS(file = './R_output/GM_B0E79_merged_for_monocle')
PT.merged <- readRDS(file = './R_output/PT_C2H15_merged_for_monocle')

#monocle2构建细胞发育轨迹
mnc = as(as.matrix(GB.merged@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = GB.merged@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc),row.names = row.names(mnc))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds_GB = newCellDataSet(mnc,
                        featureData = fdata,
                        phenoData = pdata,
                        lowerDetectionLimit = 0.5,
                        expressionFamily = negbinomial.size())
##估计size factors 和 dispersion
cds_GB = estimateSizeFactors(cds_GB)#标准化细胞之间的mRNA差异
cds_GB = estimateDispersions(cds_GB)#计算基因方差用于后续的差异分析
##过滤低质量细胞
cds_GB = detectGenes(cds_GB, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds_GB), num_cells_expressed >= 25))
cds_GB = cds_GB[expressed_genes]
##降维
cds_GB = reduceDimension(
  cds_GB, 
  max_components = 2,
  reduction_method = 'DDRTree',
  residualModelFormulaStr = "~orig.sample + num_genes_expressed",
  verbose = TRUE)
cds_GB = orderCells(cds_GB)
cds_GB = orderCells(cds_GB, root_state = 7)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势
p1 = plot_cell_trajectory(cds_GB, color_by = "State") + coord_equal()
p2 = plot_cell_trajectory(cds_GB, color_by = "Pseudotime") + coord_equal()
p3 = plot_cell_trajectory(cds_GB, color_by = "clusters")  + coord_equal()
p4 = plot_cell_trajectory(cds_GB, color_by = "orig.sample") + coord_equal()
p1 + p2 + p3 + p4
plot_cell_trajectory(cds_GB, color_by = "clusters")  + coord_equal() + facet_wrap(~clusters)

write.csv(cds_GB@phenoData@data, './R_output/GB_E5G46_monocled_result.csv')
saveRDS(cds_GB, file = './R_output/GB_E5G46_monocled_cds')



#monocle2构建细胞发育轨迹
mnc = as(as.matrix(GM.merged@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = GM.merged@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc),row.names = row.names(mnc))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds_GM = newCellDataSet(mnc,
                        featureData = fdata,
                        phenoData = pdata,
                        lowerDetectionLimit = 0.5,
                        expressionFamily = negbinomial.size())
##估计size factors 和 dispersion
cds_GM = estimateSizeFactors(cds_GM)#标准化细胞之间的mRNA差异
cds_GM = estimateDispersions(cds_GM)#计算基因方差用于后续的差异分析
##过滤低质量细胞
cds_GM = detectGenes(cds_GM, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds_GM), num_cells_expressed >= 50))
cds_GM = cds_GM[expressed_genes]
##降维
cds_GM = reduceDimension(
  cds_GM, 
  max_components = 2,
  reduction_method = 'DDRTree',
  residualModelFormulaStr = "~orig.sample + num_genes_expressed",
  verbose = TRUE, 
  lambda = 877 * 10)
cds_GM = orderCells(cds_GM)
cds_GM = orderCells(cds_GM, root_state = 7)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势
p1 = plot_cell_trajectory(cds_GM, color_by = "State") + coord_equal()
p2 = plot_cell_trajectory(cds_GM, color_by = "Pseudotime") + coord_equal()
p3 = plot_cell_trajectory(cds_GM, color_by = "clusters")  + coord_equal()
p4 = plot_cell_trajectory(cds_GM, color_by = "orig.sample") + coord_equal()
p1 + p2 + p3 + p4

write.csv(cds_GM@phenoData@data, './R_output/GM_B0E79_monocled_result.csv')
saveRDS(cds_GM, file = './R_output/GM_B0E79_monocled_cds')


#monocle2构建细胞发育轨迹
mnc = as(as.matrix(PT.merged@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = PT.merged@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc),row.names = row.names(mnc))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds_PT = newCellDataSet(mnc,
                        featureData = fdata,
                        phenoData = pdata,
                        lowerDetectionLimit = 0.5,
                        expressionFamily = negbinomial.size())
##估计size factors 和 dispersion
cds_PT = estimateSizeFactors(cds_PT)#标准化细胞之间的mRNA差异
cds_PT = estimateDispersions(cds_PT)#计算基因方差用于后续的差异分析
##过滤低质量细胞
cds_PT = detectGenes(cds_PT, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds_PT), num_cells_expressed >= 300))
cds_PT = cds_PT[expressed_genes]
##降维
cds_PT = reduceDimension(
  cds_PT, 
  max_components = 2,
  reduction_method = 'DDRTree',
  residualModelFormulaStr = "~orig.sample + num_genes_expressed",
  verbose = TRUE, 
  # lambda = 1084 * 50, 
  # param.gamma = 20
  )
cds_PT = orderCells(cds_PT)
cds_PT = orderCells(cds_PT, root_state = 7)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势
p1 = plot_cell_trajectory(cds_PT, color_by = "State") + coord_equal()
p2 = plot_cell_trajectory(cds_PT, color_by = "Pseudotime") + coord_equal()
p3 = plot_cell_trajectory(cds_PT, color_by = "clusters")  + coord_equal()
p4 = plot_cell_trajectory(cds_PT, color_by = "orig.sample") + coord_equal()
p1 + p2 + p3 + p4

write.csv(cds_PT@phenoData@data, './R_output/PT_C2H15_monocled_result.csv')
saveRDS(cds_PT, file = './R_output/PT_C2H15_monocled_cds')



#find differentially expressed genes
diff_test_res <- differentialGeneTest(cds_PT, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, pval < 0.05)
sig_genes = sig_genes[order(sig_genes$qval,decreasing=F),]
nrow(sig_genes)

temp=cds[head(row.names(sig_genes),10)[1:5],]

plot_genes_in_pseudotime(temp, color_by = "Pseudotime")
plot_genes_jitter(temp, grouping = "MySample", color_by = "MySample")
plot_genes_violin(temp, grouping = "MySample", color_by = "MySample")

#find time related genes
time_test_res <- differentialGeneTest(cds_GM, cores = 10, fullModelFormulaStr = "~sm.ns(Pseudotime)")
time_genes <- subset(time_test_res, pval < 0.05)





#get expression matrix for plot
exp_matrix=plot_genes_branched_heatmap1(cds_GM[row.names(time_genes),], num_clusters=10, show_rownames=F, return_heatmap=T)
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

split=c(1,53,220,386,498,nrow(exp_matrix))
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, 
         show_colnames = F, color = hmcols, gaps_row = split[2:(length(split)-1)])


GMD26_012347_monocled <- exportCDS(cds, export_to = c("Seurat"), export_all = T)
