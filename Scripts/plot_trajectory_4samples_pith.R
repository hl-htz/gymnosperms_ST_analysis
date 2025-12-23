library(Seurat)
library(dplyr)
library(ggsci)
library(monocle)
library(RColorBrewer)
library(colorRamps)
library(pheatmap)
source("~/nymphaea_colorata_project/analysis/palette.R")
source("~/guochunce_project/moso_bamboo_shoot/analysis/x06_trajectory/plot_pseudotime_heatmap1.R")

harmony_clusters=read.table("~/guochunce_project/moso_bamboo_shoot/analysis/x01_cell_type/harmony_output/4samples.map.15.updated",header=F,row.names = 1)
colnames(harmony_clusters)=c("x","y","Cluster")
bead_list_S1_6=grep("_1$",row.names(harmony_clusters),value=T)
bead_list_S1_21=grep("_2$",row.names(harmony_clusters),value=T)
bead_list_S3_3=grep("_3$",row.names(harmony_clusters),value=T)
bead_list_S3_7b=grep("_4$",row.names(harmony_clusters),value=T)

sample_list=c("S1_6","S1_21","S3_3","S3_7b")
sample_dir=c("~/guochunce_project/moso_bamboo_shoot/data/S1_6/filtered_feature_bc_matrix/",
             "~/guochunce_project/moso_bamboo_shoot/data/S1_21/filtered_feature_bc_matrix/",
             "~/guochunce_project/moso_bamboo_shoot/data/S3_3/filtered_feature_bc_matrix/",
             "~/guochunce_project/moso_bamboo_shoot/data/S3_7b/filtered_feature_bc_matrix/")

#laod samples
for (i in 1:length(sample_list)) {
  sample=sample_list[i]
  folder=sample_dir[i]
  data <- Read10X(data.dir = folder)
  
  TenX_data <- CreateSeuratObject(counts = data, project = sample)
  TenX_data$stim <- sample
  
  assign(sample,TenX_data)
}

anchors <- FindIntegrationAnchors(object.list = list(S1_6,S1_21,S3_3,S3_7b), dims = 1:30)
obj_combined_all <- IntegrateData(anchorset = anchors, dims = 1:30) #integrate multiple samples by seurat
DefaultAssay(obj_combined_all) <- "integrated"

#remove S3_3
obj_combined_all=subset(obj_combined_all,cells=c(bead_list_S1_6,bead_list_S1_21,bead_list_S3_7b))
#selected clusters
cluster_ids=c(15)
# cluster_ids=c(12)
# cluster_ids=c(15)
# cluster_ids=c(7)
# cluster_ids=c(4)
# cluster_ids=c(7,12,15)
obj_combined=subset(obj_combined_all,cells=row.names(harmony_clusters[harmony_clusters$Cluster %in% cluster_ids,]))
file_suffix=paste("S1_6_S1_21_S3_7b",paste(cluster_ids,collapse="_"),sep = "_")
#read data from harmony
mat <- as(as.matrix(obj_combined@assays$RNA@counts), 'sparseMatrix')
#mat <- as(as.matrix(obj_combined@assays$integrated), 'sparseMatrix')

pd <- new('AnnotatedDataFrame', data = obj_combined@meta.data)
fData <- data.frame(gene_short_name = row.names(mat), row.names = row.names(mat))
fd <- new('AnnotatedDataFrame', data = fData)

data <- newCellDataSet(mat, phenoData = pd, featureData = fd, lowerDetectionLimit = 0.5, expressionFamily = negbinomial.size())

data = estimateSizeFactors(data)
data = estimateDispersions(data)
data = detectGenes(data,min_expr = 0.1)
disp_table <- dispersionTable(data)
unsup_clustering_genes <- subset(disp_table, mean_expression >= 0.1) 
data = setOrderingFilter(data, unsup_clustering_genes$gene_id)
plot_ordering_genes(data)

###data$orig.ident == MySample

#data = reduceDimension(data, max_components= 2, reduction_method = 'DDRTree')
#data = reduceDimension(data, max_components= 2, reduction_method = 'DDRTree',residualModelFormulaStr = "~orig.ident",verbose = F)
#data = reduceDimension(data, max_components= 2, reduction_method = 'DDRTree',residualModelFormulaStr = "~num_genes_expressed",verbose = F)

#remove sample effect by residualModelFormulaStr = "~orig.ident + num_genes_expressed"
table(data$orig.ident)
data = reduceDimension(data, max_components= 2, reduction_method = 'DDRTree',residualModelFormulaStr = "~orig.ident + num_genes_expressed",verbose = F)

#data = reduceDimension(data, max_components= 2, reduction_method = "tSNE",verbose = T)

data = orderCells(data)
data = orderCells(data,root_state = 3)

my_sample=as.data.frame(rep(1,nrow(pData((data)))))
row.names(my_sample)=row.names(pData((data)))
my_sample[row.names(my_sample),1]=gsub("^.*_","",row.names(my_sample))
pData(data)$MySample=as.factor(my_sample[,1])
plot_cell_trajectory(data, color_by = "MySample") + scale_color_manual(values=brewer.pal(12, "Paired")[c(2,4,6,8)]) + theme_void() + theme(legend.position="none")
plot_cell_trajectory(data, color_by = "MySample") + scale_color_manual(values=brewer.pal(12, "Paired")[c(2,4,6,8)]) + facet_wrap(~MySample, nrow = 2, ncol=2) + theme_void() + theme(legend.position="none", strip.text = element_blank())

plot_cell_trajectory(data, color_by = "Pseudotime")
plot_cell_trajectory(data, color_by = "Pseudotime") + theme_void() + theme(legend.position="none")

plot_cell_trajectory(data, color_by = "State") + scale_color_manual(values=brewer.pal(12, "Paired")) 
plot_complex_cell_trajectory(data, color_by = "State") + scale_color_manual(values=brewer.pal(12, "Paired"))

#find differentially expressed genes
diff_test_res <- differentialGeneTest(data, cores = 10, fullModelFormulaStr = "~State")
sig_genes <- subset(diff_test_res, qval < 0.01)
sig_genes = sig_genes[order(sig_genes$qval,decreasing=F),]
nrow(sig_genes)

temp=data[head(row.names(sig_genes),10)[1:5],]

plot_genes_in_pseudotime(temp, color_by = "MySample")
plot_genes_jitter(temp, grouping = "MySample", color_by = "MySample")
plot_genes_violin(temp, grouping = "MySample", color_by = "MySample")

#find time related genes
time_test_res <- differentialGeneTest(data, cores = 10, fullModelFormulaStr = "~sm.ns(Pseudotime)")
time_genes <- subset(time_test_res, qval < 0.01)

exp_matrix=plot_pseudotime_heatmap1(data[row.names(time_genes),], num_clusters=10, show_rownames=F, return_heatmap=T)
exp_matrix=plot_pseudotime_heatmap1(data[row.names(sig_genes),], num_clusters=10, show_rownames=F, return_heatmap=T)
a=exp_matrix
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

layout(1:3,3,1)
for(i in c(1,2,4)) hist(pData(data)[pData(data)$MySample==i,]$Pseudotime,seq(0,40,5),xlab=NULL, ylab=NULL, main=NULL)

layout(1:3,3,1)
for(i in c(3,2,1)) hist(pData(data)[pData(data)$State==i,]$Pseudotime,seq(0,40,5),xlab=NULL, ylab=NULL, main=NULL)
