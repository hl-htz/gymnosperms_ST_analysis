library(Seurat)
library(dplyr)
library(ggsci)
library(ggplot2)
library(patchwork)
devtools::load_all("/Library/Frameworks/R.framework/Versions/4.2/Resources/library/monocle")
library(monocle)
library(RColorBrewer)

#读入数据，创建seurat对象，添加位置坐标
data=Read10X(data.dir = "/Users/lczzz/Desktop/Nymphaea_colorata/analysis/data/new_S3/L4_Conts")
position = read.table("~/Desktop/Nymphaea_colorata/analysis/data/new_S3/L4_Conts/barcodes_pos.tsv",
                      header = F, row.names = 1, sep = "\t")
TenX_data=CreateSeuratObject(counts = data, project = "TenX_data",min.cells = 3, min.features = 20) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
TenX_data[['x']] = position[1]
TenX_data[['y']] = position[2]

#向10X data新增两列数据，percent.mt & percent.HB
TenX_data[["percent.mt"]] = PercentageFeatureSet(TenX_data, pattern = "^MT-")
HB.genes = rownames(TenX_data@assays$RNA)
#head(HB.genes)
TenX_data[["percent.HB"]] = PercentageFeatureSet(TenX_data,features=HB.genes)
#head(TenX_data@meta.data)
#VlnPLot可视化QC指标
#VlnPlot(TenX_data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"), ncol = 4)#+scale_color_npg()
#FeatureScatter可视化不同指标间相关性
#plot1 = FeatureScatter(TenX_data, feature1 = "nCount_RNA", feature2 = "percent.mt")+scale_color_npg()
#plot2 = FeatureScatter(TenX_data, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")+scale_color_npg()
#plot3 = FeatureScatter(TenX_data, feature1 = "nCount_RNA", feature2 = "percent.HB")+scale_color_npg()
#plot1+plot2+plot3

#过滤极值细胞，数据标准化，默认全局缩放归一化方法“LogNormalize”
TenX_data = subset(TenX_data, subset = nFeature_RNA > 80 & nFeature_RNA < 3000)
TenX_data = NormalizeData(TenX_data)

#高变基因
TenX_data = FindVariableFeatures(TenX_data, nfeatures = 4000, selection.method = "vst")
#top10 = head(VariableFeatures(TenX_data),10)
#绘制不带标签或带标签基因点图
#plot4 = VariableFeaturePlot(TenX_data)
#plot5 = LabelPoints(plot = plot4, points = top10, repel = TRUE)
#plot4 + plot5

#数据缩放，PCA降维前需预处理
all.genes = rownames(TenX_data)
TenX_data = ScaleData(TenX_data, features = all.genes)

#PCA线性降维
TenX_data = RunPCA(TenX_data, features = VariableFeatures(object = TenX_data))
print(TenX_data[["pca"]], dims = 1:5, nfeatures = 5)
#可视化细胞，定义PCA特性
DimPlot(TenX_data, reduction = "pca")
DimHeatmap(TenX_data, dims = 1:15, cells = 500, balanced = TRUE)#15个PC，500个cell
#两种确定维度的方法
TenX_data = JackStraw(TenX_data, num.replicate = 100)
TenX_data = ScoreJackStraw(TenX_data, dims = 1:20)
#plot5 = JackStrawPlot(TenX_data, dims = 1:15)
#plot6 = ElbowPlot(TenX_data)
#CombinePlots(plots = list(plot5, plot6),legend="bottom")

#细胞聚类KNN
TenX_data = FindNeighbors(TenX_data, dims = 1:10)#选取前10个主成分分类细胞
TenX_data = FindClusters(TenX_data, resolution = 6.6)
head(Idents(TenX_data))

#非线性降维UMAP/tSNE
#TenX_data = RunUMAP(TenX_data, dims = 1:10)
#DimPlot(TenX_data, reduction = "umap", label = TRUE) #显示聚类标签
#TenX_data = RunTSNE(TenX_data, dims = 1:10)
#DimPlot(TenX_data, reduction = "tsne", label = TRUE)

#ncount和nfeature图
ncount_plot = ggplot(TenX_data@meta.data, aes(x = x, y = y, color = nCount_RNA))+
  geom_point(shape = 19, size = 0.45)+
  scale_color_gradient(low = "blue3",high = "wheat1")+
  coord_flip()
ncount_plot
nfeature_plot = ggplot(TenX_data@meta.data, aes(x = x, y = y, color = nFeature_RNA))+
  geom_point(shape = 19, size = 0.45)+
  scale_color_gradient(low = "springgreen4",high = "indianred3")+
  coord_flip()
nfeature_plot

#seurat聚类结果结合空间坐标绘图
ce=0.45
position = data.frame(TenX_data$x,TenX_data$y)
colnames(position)=c("x","y")
position$level = TenX_data$seurat_clusters
plot7 = ggplot(position, aes(x = x, y = y, color=level)) +
  geom_point(shape = 19, size = ce) +
  theme(panel.background = element_rect(fill = "white"),
        panel.grid = element_line(colour = "white"),
        axis.title = element_blank(),
        legend.title = element_blank(),
        legend.key.size = unit(20, "pt"),
        legend.position = "right",
        plot.margin = margin(t = 30, r = 30, b = 30, l = 30, unit = "pt")) +
  xlim(0, 1100) + ylim(0, 1100) + 
  labs(title = 'seurat clusters') +
  scale_color_manual(values = palette_84)
plot7

#change clusters name
temp = TenX_data
temp = FindClusters(temp,resolution = 1.3)
head(Idents(temp))
###write.table(temp, file = "/Users/lczzz/Desktop/Nymphaea_colorata/analysis/steel2seurat/s3l4_merged_cluster.list", sep = "\t")
steel_clu = read.table(file = "~/Desktop/Nymphaea_colorata/analysis/steel2seurat/S3L4/s3l4_merged_cluster.list", sep = "\t", row.names = 1)
Idents(temp)=factor(steel_clu[,6], levels=c(1:max(steel_clu[,6])))
temp@meta.data$RNA_snn_res.6.6 = as.character(steel_clu[,6])
temp@meta.data$seurat_clusters = as.character(steel_clu[,6])
head(Idents(temp))

#steel聚类结果结合空间坐标绘图
ce=0.45
position = data.frame(temp$x,temp$y)
colnames(position)=c("x","y")
position$level = temp$seurat_clusters
plot7 = ggplot(position, aes(x = x, y = y, color=level)) +
  geom_point(shape = 19, size = ce) +
  theme(panel.background = element_rect(fill = "white"),
        panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA),
        axis.title = element_blank()) +
  xlim(0, 1100) + ylim(0, 1100) +
  scale_color_manual(values = palette_84) +
  guides(color = FALSE)
plot7

x1 = 180
y1 = 0
x2 = 450
y2 = 450
slope = (y2 - y1) / (x2 - x1)
intercept = y1 - slope * x1
slope
intercept

plot8 = plot7 + geom_abline(slope = 1.35, intercept = -145, size = 1, color = "red")
plot8

temp1 = temp@meta.data
temp2 = temp1 %>%
  filter(y-1.35*x+145>=0, seurat_clusters %in% c(3,4,49,51,54,60,61,63,64,65,66,70))
View(temp2)
write.table(temp2, file = "/Users/lczzz/Desktop/Nymphaea_colorata/analysis/data/subset_data/split_seurat_data.txt",
            sep = "\t", quote = F)

#seurat example for changing clusters name(not work)
#new.cluster.ids = paste("cluster",c(1:70),sep = "")
#new.cluster.ids = as.character(new.cluster.ids)
#names(new.cluster.ids) = levels(temp)
#temp = RenameIdents(temp,new.cluster.ids)

#single gene feature plot
a=c("Nycol.B02267.v1.2")
b=TenX_data@assays$RNA@counts[a,]
sub=position[names(b),]
sub$level=b
p=ggplot(sub, aes(x=y, y=x, color=level)) + 
  geom_point(shape=20,size=ce1) + scale_colour_gradientn(colours = rev(brewer.pal(n=11,name="Spectral"))) +
  theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
        axis.title = element_blank(),axis.text = element_blank(),axis.ticks = element_blank(),
        legend.key.size = unit(20,"pt"), legend.position="right",legend.title = element_text(size = 20), plot.title = element_text(size = 25)) + 
  xlim(0,1100)+ylim(0,1100)+ labs(title=a) 
p

#get marker genes for each cluster(one cluster vs all other clusters HVGs)
allmarker = FindAllMarkers(temp, min.pct = 0.25)
write.table(x = allmarker, file = "Desktop/Nymphaea_colorata/analysis/markers4each_cluster/S3L4/S3L4_allmarkers.txt", sep = "\t")
top100_perclu = allmarker %>% group_by(cluster) %>% top_n(n = 100, wt = avg_log2FC)
write.table(top100_perclu, file = "/Users/lczzz/Desktop/Nymphaea_colorata/analysis/markers4each_cluster/S3L4/S3L4_perclu_top100markers.txt", sep = "\t", quote = F)

#get marker genes for each cluster(one cluster vs another cluster HVGs)
for(i in 1:70){
  x = FindMarkers(temp, ident.1 = i, min.pct = 0.25)
  outfile = paste("Desktop/Nymphaea_colorata/analysis/markers4each_cluster/",i,".S3L4_markers.txt", sep = "")
  write.table(x, outfile)
  
  message(i)
}

#feature plot for selected gene list
colnames(position)=c("x","y")
list = read.table(file = "~/Desktop/Nymphaea_colorata/analysis/keygenes_list&GO_annotation/floral_gene_from_Guo.5.list")[,1]
pdf("~/Desktop/Nymphaea_colorata/analysis/plot/floral_gene_from_Guo.1.pdf")
ce1=0.5
for(i in 1:length(list)) {
  x=TenX_data@assays$RNA@counts[list[i],]
  sub=position[names(x),]
  sub$level=x
  p=ggplot(sub, aes(x=y, y=x, color=level)) + 
    geom_point(shape=20,size=ce1) + scale_colour_gradientn(colours = rev(brewer.pal(n=11,name="Spectral"))) +
    theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
          axis.title = element_blank(),axis.text = element_blank(),axis.ticks = element_blank(),
          legend.title = element_blank(), legend.key.size = unit(10,"pt"), legend.position="right") + 
    xlim(0,1100)+ylim(0,1100)+ labs(title=list[i])
  
  print(p)
  message(i)
}
dev.off()

#feature plot for each cluster marker genes
setwd("/Users/lczzz/Desktop/Nymphaea_colorata/analysis/markers4each_cluster/S3L4/S3L4_sepclu_top250markers/")
colnames(position)=c("x","y")
for (i in 1:70) {
  file = paste("S3L4_top250markers_clu", i, ".txt", sep = "")
  list = read.table(file = file, sep = "\t")[,7]
  ce1=0.5
  outname = paste("/Users/lczzz/Desktop/Nymphaea_colorata/analysis/plot/S3L4_top250markers_plot/S3L4_top250markers_clu", i, ".pdf", sep = "")
  pdf(outname)
  for(j in 1:length(list)) {
    x=TenX_data@assays$RNA@counts[list[j],]
    sub=position[names(x),]
    sub$level=x
    
    p=ggplot(sub, aes(x=y, y=x, color=level)) + 
      geom_point(shape=20,size=ce1) + scale_colour_gradientn(colours = rev(brewer.pal(n=11,name="Spectral"))) +
      theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
            axis.title = element_blank(),axis.text = element_blank(),axis.ticks = element_blank(),
            legend.title = element_blank(), legend.key.size = unit(10,"pt"), legend.position="right") + 
      xlim(0,1100)+ylim(0,1100)+ labs(title=list[j])
    
    print(p)
    message(j)
  }
  dev.off()
}


#提取部分分组monocle
sub1 = subset(temp, idents = c(36,37,38,39))
sub2 = subset(temp, idents = c(37,67,68))
sub3 = subset(temp, idents = c(3,4,49,51,54,58,60,61,64,65))
sub4 = subset(temp, idents = c(37,67,68))
sub5 = subset(temp, idents = c(36,37,67))

#monocle2构建细胞发育轨迹
mnc1 = as(as.matrix(sub1@assays$RNA@counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = sub1@meta.data)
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
cds = estimateDispersions(cds)#计算基因方差用以后续的差异分析
##过滤低质量细胞
cds = detectGenes(cds, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds), num_cells_expressed >= 10))
##降维
cds = reduceDimension(cds, max_components = 3,num_dim = 20,method = 'DDRTree')
cds = orderCells(cds)
##monocle2半监督，用高变基因辅助轨迹构建
#ordergene = head(VariableFeatures(temp), 2000)
#cds = setOrderingFilter(cds, ordergene)
#p1 = plot_ordering_genes(cds)
#p1 #黑色点表示轨迹构建使用的基因，灰色为背景基因，红线为基因大小和离散程度分布趋势

p2 = plot_cell_trajectory(cds, color_by = "seurat_clusters") 
p2
p3 = plot_cell_trajectory(cds, color_by = "seurat_clusters") + facet_wrap(~State, nrow = 1) 
p3
p4 = plot_cell_trajectory(cds, color_by = "State")
p4
p5 = plot_cell_trajectory(cds, color_by = "Pseudotime") 
p5

mnc2 = as(as.matrix(sub2@assays$RNA@counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = sub2@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc2),row.names = row.names(mnc2))
fdata = new('AnnotatedDataFrame', data = fdata)
cds2 = newCellDataSet(mnc2,
                     featureData = fdata,
                     phenoData = pdata,
                     lowerDetectionLimit = 0.5,
                     expressionFamily = negbinomial.size())
cds2 = estimateSizeFactors(cds2)
cds2 = estimateDispersions(cds2)
cds2 = detectGenes(cds2, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds2), num_cells_expressed >= 10))
cds2 = reduceDimension(cds2, max_components = 3,num_dim = 20,method = 'DDRTree')
cds2 = orderCells(cds2)
p6 = plot_cell_trajectory(cds2, color_by = "seurat_clusters") 
p6
p7 = plot_cell_trajectory(cds2, color_by = "seurat_clusters") + facet_wrap(~State, nrow = 1) 
p7
p8 = plot_cell_trajectory(cds2, color_by = "State")
p8
p9 = plot_cell_trajectory(cds2, color_by = "Pseudotime") 
p9

mnc5 = as(as.matrix(sub5@assays$RNA@counts), 'sparseMatrix')
pdata = new('AnnotatedDataFrame', data = sub5@meta.data)
fdata = data.frame(gene_short_name = row.names(mnc5),row.names = row.names(mnc5))
fdata = new('AnnotatedDataFrame', data = fdata)
cds5 = newCellDataSet(mnc5,
                      featureData = fdata,
                      phenoData = pdata,
                      lowerDetectionLimit = 0.5,
                      expressionFamily = negbinomial.size())
cds5 = estimateSizeFactors(cds5)
cds5 = estimateDispersions(cds5)
cds5 = detectGenes(cds5, min_expr = 0.1)
expressed_genes = row.names(subset(fData(cds5), num_cells_expressed >= 10))
cds5 = reduceDimension(cds5, max_components = 3,num_dim = 20,method = 'DDRTree')
cds5 = orderCells(cds5)
p10 = plot_cell_trajectory(cds5, color_by = "seurat_clusters") 
p10
p11 = plot_cell_trajectory(cds5, color_by = "seurat_clusters") + facet_wrap(~State, nrow = 1) 
p11
p12 = plot_cell_trajectory(cds5, color_by = "State")
p12
p13 = plot_cell_trajectory(cds5, color_by = "Pseudotime") 
p13
#rm(list = ls())
