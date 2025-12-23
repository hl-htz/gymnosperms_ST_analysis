library(monocle)
library(dplyr)
library(Seurat)
library(patchwork)
library(harmony)
library(RColorBrewer)
library(colorRamps)
library(pheatmap)

setwd('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_ST/')
source("./plot_pseudotime_heatmap1.R")
source("./plot_genes_branched_heatmap1.R")

sample_list=c("s1","s2","s3")
sample_dir=c("./Report_Data/Ginkgo_biloba/GBB15/manually_filtered/subdata/L7_mf",
             "./Report_Data/Ginkgo_biloba/GBE40/manually_filtered/subdata/L7_mf",
             "./Report_Data/Ginkgo_biloba/GBG6/manually_filtered/subdata/L7_mf")

#laod samples
for (i in 1:length(sample_list)) {
  sample=sample_list[i]
  folder=sample_dir[i]
  data <- Read10X(data.dir = folder)
  
  TenX_data <- CreateSeuratObject(counts = data, project = sample)
  TenX_data$stim <- sample
  
  assign(sample,TenX_data)
}

s1.cell.annotation <- read.csv('./scanpy_output_v2/annotations/GBB15_annotation.csv', row.names=1)
s1.cell.annotation <- unlist(s1.cell.annotation$clusters)
s2.cell.annotation <- read.csv('./scanpy_output_v2/annotations/GBE40_annotation.csv', row.names=1)
s2.cell.annotation <- unlist(s2.cell.annotation$clusters)
s3.cell.annotation <- read.csv('./scanpy_output_v2/annotations/GBG6_annotation.csv', row.names=1)
s3.cell.annotation <- unlist(s3.cell.annotation$clusters)

# 导入细胞分类结果
s1$clusters <- paste("GBB15", as.character(s1.cell.annotation), sep = "_")
s1$orig.sample <- "GBB15"
s2$clusters <- paste("GBE40", as.character(s2.cell.annotation), sep = "_")
s2$orig.sample <- "GBE40"
s3$clusters <- paste("GBG6", as.character(s3.cell.annotation), sep = "_")
s3$orig.sample <- "GBG6"

# Merge the 3 Seurat objects (sample type tags are kept in object@meta.data$orig.ident)
GB.merged <- merge(s1, c(s2, s3), project = "GB_merged")

# Temporarily join the layers for preprocessing
GB.merged[["RNA"]] <- JoinLayers(GB.merged[["RNA"]])

### Dimensionality reduction and clustering ###
# Normalization
GB.merged <- NormalizeData(GB.merged, normalization.method = "LogNormalize", scale.factor = 10000)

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



saveRDS(GB.merged, file = './R_output/GB_merged_for_monocle')
GB.merged <- readRDS(file = './R_output/GB_merged_for_monocle')

GB.merged.chlazal=subset(GB.merged, clusters == 'GBB15_2' | clusters=='GBE40_1' | clusters == 'GBG6_1')

GB.B2E015 = subset(GB.merged, clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_1', 'GBE40_5'))

#monocle2构建细胞发育轨迹
mnc1 = as(as.matrix(GB.B2E015@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = GB.B2E015@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc1),row.names = row.names(mnc1))
fdata = new('AnnotatedDataFrame', data = fdata)
##构建monocle2使用的S4对象，CellDataSet
cds = newCellDataSet(mnc1,
                     featureData = fdata,
                     phenoData = pdata,
                     lowerDetectionLimit = 0.5,
                     expressionFamily = negbinomial.size())
##估计size factors 和 dispersion
cds = estimateSizeFactors(cds)#标准化细胞之间的mRNA差异
cds = estimateDispersions(cds)#计算基因方差用于后续的差异分析
##过滤低质量细胞
cds = detectGenes(cds, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds), num_cells_expressed >= 20))
cds = cds[expressed_genes]

GB.markers <- read.csv('./scanpy_output_v2/GB_total_markers.csv', header = T)
GB.markers <- GB.markers$X0
cds = cds[GB.markers]
##降维
cds = reduceDimension(
  cds,
  max_components = 2,
  reduction_method = 'DDRTree',
  residualModelFormulaStr = "~orig.sample + num_genes_expressed",
  lambda = 283 * 20,
  #param.sigma = 20,
  verbose = TRUE)
cds = orderCells(cds)
cds = orderCells(cds, root_state = 2)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势
p1 = plot_cell_trajectory(cds, color_by = "State") + coord_equal()
p2 = plot_cell_trajectory(cds, color_by = "Pseudotime") + coord_equal()
p3 = plot_cell_trajectory(cds, color_by = "clusters")  + coord_equal()
p4 = plot_cell_trajectory(cds, color_by = "orig.sample") + coord_equal()
p1 + p2 + p3 + p4

write.csv(cds@phenoData@data, './R_output/GB_B2E015_monocle_state.csv')

plot_cell_trajectory(cds_gb, color_by = "clusters") + facet_wrap(~clusters, nrow=3)
p5 = plot_cell_trajectory(cds_gb, color_by = "clusters") + scale_color_manual(values = c(
  # '#84bf96', 
  # '#279e68', 
  '#decb00', 
  '#d62728', 
  # '#4e72b8', 
  # '#f47920', 
  # '#94d6da',
  # '#279e68', 
  # '#84bf96', 
  '#1f77b4', 
  # '#ff7f0e', 
  # '#279e68', 
  '#e377c2', 
  # '#aa40fc', 
  '#8c564b', 
  # '#d62728'
  # '#b5bd61', 
  '#17becf'
  # '#aec7e8'
  )) + coord_equal(1)
p1 + p2 + p3 + p4

saveRDS(cds, file = './R_output/GB_monocled_cds')
cds <- readRDS(file = './R_output/GB_monocled_cds')
#find differentially expressed genes
diff_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, qval < 0.01)
sig_genes = sig_genes[order(sig_genes$pval,decreasing=F),]
nrow(sig_genes)

temp=cds[head(row.names(sig_genes),10)[1:5],]

plot_genes_in_pseudotime(temp, color_by = "Pseudotime")
plot_genes_jitter(temp, grouping = "MySample", color_by = "MySample")
plot_genes_violin(temp, grouping = "MySample", color_by = "MySample")

#find time related genes
time_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~sm.ns(Pseudotime)")
time_genes <- subset(time_test_res, pval < 0.01)
time_genes = time_genes[order(time_genes$pval,decreasing=F),]
nrow(time_genes)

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
which(new_site_vec == 50)
which(new_site_vec==100)

split=c(1,311,nrow(exp_matrix))
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, show_colnames = F,color = hmcols,gaps_row = split[2:(length(split)-1)]-1)

write.csv(row.names(exp_matrix), './plotting/Fig3/GB_B2E015_time_genes_p_val<0.02_812.csv')



 #提取部分分组monocle
sub1 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_1', 'GBG6_1', 'GBG6_5', 'GBG6_7'))
sub2 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_1', 'GBG6_0', 'GBG6_6'))
sub3 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_2', 'GBG6_0', 'GBG6_3', 'GBG6_8'))
sub4 = subset(GB.merged, subset = clusters %in% c('GBE40_0', 'GBE40_2', 'GBG6_0', 'GBG6_3', 'GBG6_8'))
sub5 = subset(GB.merged, subset = clusters %in% c('GBE40_0', 'GBE40_2', 'GBG6_0', 'GBG6_3'))
sub6 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_1', 'GBG6_6', 'GBG6_7', 'GBG6_9'))
sub7 = subset(GB.merged, subset = clusters %in% c('GBE40_1', 'GBG6_6', 'GBG6_7', 'GBG6_9'))
sub8 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_2', 'GBG6_0', 'GBG6_3'))
sub9 = subset(GB.merged, subset = clusters %in% c('GBE40_0', 'GBG6_1', 'GBG6_5'))
sub10 = subset(GB.merged, subset = clusters %in% c('GBE40_0', 'GBG6_1', 'GBG6_5', 'GBG6_7'))
sub11 = subset(GB.merged, subset = clusters %in% c('GBE40_1', 'GBG6_6', 'GBG6_7'))
sub12 = subset(GB.merged, subset = clusters %in% c('GBE40_2', 'GBG6_0', 'GBG6_3'))
sub13 = subset(GB.merged, subset = clusters %in% c('GBE40_2', 'GBG6_0', 'GBG6_8'))
sub14 = subset(GB.merged, subset = clusters %in% c('GBE40_2', 'GBG6_0', 'GBG6_3', 'GBG6_8'))
sub15 = subset(GB.merged, subset = clusters %in% c('GBE40_2', 'GBG6_0', 'GBG6_2', 'GBG6_3', 'GBG6_4'))
sub16 = subset(GB.merged, subset = clusters %in% c('GBE40_0', 'GBG6_1', 'GBG6_5'))
sub17 = subset(GB.merged, subset = clusters %in% c('GBG6_1', 'GBG6_5', 'GBG6_7'))
sub18 = subset(GB.merged, subset = clusters %in% c('GBG6_0', 'GBG6_5', 'GBG6_8'))
sub19 = subset(GB.merged, subset = clusters %in% c('GBG6_0', 'GBG6_1', 'GBG6_8'))
sub20 = subset(GB.merged, subset = clusters %in% c('GBG6_0', 'GBG6_1', 'GBG6_3', 'GBG6_8'))
sub21 = subset(GB.merged, subset = clusters %in% c('GBG6_0', 'GBG6_3', 'GBG6_5', 'GBG6_8'))
sub22 = subset(GB.merged, subset = clusters %in% c('GBE40_0', 'GBG6_0', 'GBG6_3', 'GBG6_5', 'GBG6_8'))
sub23 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBG6_0', 'GBG6_3', 'GBG6_5', 'GBG6_8'))
sub24 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_2', 'GBG6_0', 'GBG6_3', 'GBG6_5', 'GBG6_8'))
sub25 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_1'))
sub26 = subset(GB.merged, subset = clusters %in% c('GBG6_0', 'GBG6_3', 'GBG6_8'))
sub27 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_1', 'GBG6_6', 'GBG6_7'))
sub28 = subset(GB.merged, subset = clusters %in% c('GBG6_1', 'GBG6_5', 'GBG6_7'))
sub29 = subset(GB.merged, subset = clusters %in% c('GBB15_2', 'GBE40_0', 'GBE40_1', 'GBE40_2'))

#monocle2构建细胞发育轨迹
mnc = as(as.matrix(sub25@assays$RNA$counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = sub25@meta.data)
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
  #setOrderingFilter(row.names(subset(fData(.), num_cells_expressed >= 10))) %>%
##降维
  reduceDimension(
    max_components = 2, reduction_method = 'DDRTree', residualModelFormulaStr = "~orig.sample + num_genes_expressed", 
    verbose = TRUE) %>%
  orderCells()
cds = orderCells(cds, root_state = 2)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势

p01 = plot_cell_trajectory(cds, color_by = "State")
p02 = plot_cell_trajectory(cds, color_by = "clusters") 
p03 = plot_cell_trajectory(cds, color_by = "Pseudotime")
p01 + p02 + p03
plot_cell_trajectory(cds, color_by = "clusters") + facet_wrap(~clusters, nrow=1)

cds345 <- cds[,cds$State %in% c('3', '4', '5')]
cds135 <- cds[,cds$State %in% c('1', '3', '5')]
cds235 <- cds[,cds$State %in% c('2', '3', '5')]

cds12 <- cds[,cds$State %in% c('1', '2')]
cds23 <- cds[,cds$State %in% c('2', '3')]

cds13 <- cds[,cds$State %in% c('1', '3')]
cds35 <- cds[,cds$State %in% c('3', '5')]

cds1235 <- cds[,cds$State %in% c('1', '2', '3', '5')]
cds2345 <- cds[,cds$State %in% c('2', '3', '4', '5')]


#find differentially expressed genes
diff_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, pval < 0.05)
sig_genes = sig_genes[order(sig_genes$pval,decreasing=F),]
sig_genes <- read.csv('./R_output/GB_B2E0G0358_135_sig_genes.csv', header = TRUE, row.names = 1)
nrow(sig_genes)
write.csv(sig_genes, './R_output/GB_B2E0G0358_235_sig_genes.csv')

#temp=cds[head(row.names(sig_genes),10)[1:5],]

#plot_genes_in_pseudotime(temp, color_by = "Pseudotime")
#plot_genes_jitter(temp, grouping = "MySample", color_by = "MySample")
#plot_genes_violin(temp, grouping = "MySample", color_by = "MySample")

#find time related genes
time_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~sm.ns(Pseudotime)")
time_genes <- subset(time_test_res, qval < 0.03)
time_genes <- time_genes[order(time_genes$pval,decreasing=F),]
time_genes <- read.csv('./R_output/GB_B2E0G0358_135_time_genes.csv', row.names = 1)
nrow(time_genes)
write.csv(time_genes, './R_output/GB_B2E0G0358_345_time_genes.csv')


exp_matrix=plot_pseudotime_heatmap1(cds[row.names(time_genes),], num_clusters=5, show_rownames=F, return_heatmap=T)
exp_matrix=plot_pseudotime_heatmap1(cds[row.names(time_genes),], num_clusters=5, show_rownames=F, return_heatmap=T)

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

# pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, show_colnames = F,color = hmcols)

new_site_vec=site_vec[order(site_vec)]
which(new_site_vec==1)
which(new_site_vec==100)

split=c(1,120,595,nrow(exp_matrix))
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, show_colnames = F,color = hmcols,gaps_row = split[2:(length(split)-1)]-1)


GMD26_012347_monocled <- exportCDS(cds, export_to = c("Seurat"), export_all = T)


#get differentially expressed genes
diff_test_res <- differentialGeneTest(cds, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, pval < 0.01)
sig_genes = sig_genes[order(sig_genes$qval,decreasing=F),]

#get expression matrix for plot
exp_matrix=plot_genes_branched_heatmap1(cds[row.names(time_genes),], 
                                        branch_point = 1, 
                                        num_clusters=10, 
                                        show_rownames=F, 
                                        return_heatmap=T,
                                        trend_formula = "~sm.ns(Pseudotime, df=3) * Branch")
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

split=c(1,9,24,37,nrow(exp_matrix))
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, 
         show_colnames = F, color = hmcols, gaps_row = split[2:(length(split)-1)])


orig_cds = cds

cds = cds_red5
ica_space_df <- Matrix::t(reducedDimK(cds)) %>% as.data.frame() %>% 
  select(prin_graph_dim_1 = 1, prin_graph_dim_2 = 2) %>% 
  mutate(sample_name = rownames(.), sample_state = rownames(.))

edge_df <- minSpanningTree(cds) %>% igraph::as_data_frame() %>% select(source = "from", 
    target = "to") %>% left_join(ica_space_df %>% select(source = "sample_name", 
    source_prin_graph_dim_1 = "prin_graph_dim_1", source_prin_graph_dim_2 = "prin_graph_dim_2"), 
    by = "source") %>% left_join(ica_space_df %>% select(target = "sample_name", 
    target_prin_graph_dim_1 = "prin_graph_dim_1", target_prin_graph_dim_2 = "prin_graph_dim_2"), 
    by = "target")

data_df <- t(monocle::reducedDimS(cds)) %>% as.data.frame() %>% 
    select(data_dim_1 = 1, data_dim_2 = 2) %>% tibble::rownames_to_column("sample_name") %>% 
    mutate(pData(cds)$State) %>% left_join(pData(cds) %>% 
    tibble::rownames_to_column("sample_name"), by = "sample_name")

g1 <- ggplot(data = data_df, aes(x = data_dim_1, y = data_dim_2)) + geom_point(shape=20, color='green') + coord_fixed(1)
g2 <- ggplot(data = data_df, aes(x = data_dim_1, y = data_dim_2)) + geom_point(shape=20, color='green') + coord_fixed(1)
g1 <- g1 + geom_segment(aes_string(x = "source_prin_graph_dim_1", 
                                   y = "source_prin_graph_dim_2", xend = "target_prin_graph_dim_1", 
                                   yend = "target_prin_graph_dim_2"), size = 0.75, 
                        linetype = "solid", na.rm = TRUE, data = edge_df)
g2 <- g2 + geom_point(aes(x=source_prin_graph_dim_1, y=source_prin_graph_dim_2), shape=20, color='red', data=edge_df)
g1
g2


