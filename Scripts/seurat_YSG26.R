library(Seurat)
library(dplyr)
library(ggsci)
library(RColorBrewer)

source("~/nymphaea_colorata_project/analysis/palette.R")
rotate05=matrix(c(cos(pi*0.5),sin(pi*0.5),-1*sin(pi*0.5),cos(pi*0.5)),nrow=2)
rotate10=matrix(c(cos(pi*1.0),sin(pi*1.0),-1*sin(pi*1.0),cos(pi*1.0)),nrow=2)
rotate15=matrix(c(cos(pi*1.5),sin(pi*1.5),-1*sin(pi*1.5),cos(pi*1.5)),nrow=2)

data <- Read10X(data.dir = "./Report_Data/Pinus_tabuliformis/YSG26/manually_filtered/subdata/L13_mf/")

TenX_data <- CreateSeuratObject(counts = data, project = "TenX_data",min.cells = 3, min.features = 20)

#Feature, count
#VlnPlot(TenX_data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"), ncol = 4)#+scale_color_npg()
#plot1 <- FeatureScatter(TenX_data, feature1 = "nCount_RNA", feature2 = "percent.mt")+scale_color_npg()
#plot2 <- FeatureScatter(TenX_data, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")+scale_color_npg()
#plot3 <- FeatureScatter(TenX_data, feature1 = "nCount_RNA", feature2 = "percent.HB")+scale_color_npg()
#CombinePlots(plots = list(plot1, plot2),legend="none")

#normalization
TenX_data <- subset(TenX_data, subset = nFeature_RNA > 100)
TenX_data <- NormalizeData(TenX_data, normalization.method = "LogNormalize", scale.factor = 10000)

pass=apply(TenX_data@assays$RNA@layers$counts,1,max)
pass=rownames(TenX_data@assays$RNA)[pass>=10]

#Identification of highly variable features (feature selection)
TenX_data <- FindVariableFeatures(TenX_data, selection.method = "vst", nfeatures = 500)
# Identify the 10 most highly variable genes
VariableFeatures(TenX_data)=intersect(VariableFeatures(TenX_data),pass)
# plot variable features with and without labels
#plot1 <- VariableFeaturePlot(TenX_data)
#plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
#CombinePlots(plots = list(plot1, plot2),legend="bottom")

#ScaleData
all.genes <- rownames(TenX_data)
TenX_data <- ScaleData(TenX_data, features = all.genes)

#PCA
TenX_data <- RunPCA(TenX_data, features = VariableFeatures(object = TenX_data))
#print(TenX_data[["pca"]], dims = 1:5, nfeatures = 5)
#DimPlot(TenX_data, reduction = "pca")
#DimHeatmap(TenX_data, dims = 1:15, cells = 500, balanced = TRUE)

TenX_data <- JackStraw(TenX_data, num.replicate = 100)
TenX_data <- ScoreJackStraw(TenX_data, dims = 1:20)
#plot1<-JackStrawPlot(TenX_data, dims = 1:15)
#plot2<-ElbowPlot(TenX_data)
#CombinePlots(plots = list(plot1, plot2),legend="bottom")

set.seed(1)
TenX_data <- FindNeighbors(TenX_data, dims = 1:10, k.param=10)

TenX_data <- FindClusters(TenX_data, resolution = 0.5) #3 groups

results=as.data.frame(TenX_data@active.ident)
results[,1]=as.integer(results[,1])
col=brewer.pal(12,"Paired")
position=read.table("./Report_Data/Pinus_tabuliformis/YSG26/manually_filtered/subdata/L13_mf/barcodes_pos.tsv.gz",header=F,row.names = 1,sep="\t")
position=position[rownames(results),]
colnames(position)=c("x","y")

position$cluster=results[,1]
plot(cbind(position[,1],-1*position[,2]),col=col[position[,3]],pch=16,cex=1)

marker_genes = FindAllMarkers(TenX_data)
marker_genes = marker_genes[marker_genes$p_val_adj<0.05,]
marker_genes$cluster=as.integer(marker_genes$cluster)

x=c("Pt4G61260","Pt7G11640","Pt3G38480")
marker_genes[marker_genes$gene %in% x,]

### 2nd round ###

selected_genes=marker_genes[marker_genes$p_val_adj<0.01,]
selected_genes=unique(selected_genes$gene)
selected_genes=intersect(selected_genes,pass)
VariableFeatures(TenX_data)=selected_genes

#PCA
TenX_data <- RunPCA(TenX_data, features = VariableFeatures(object = TenX_data))

TenX_data <- JackStraw(TenX_data, num.replicate = 100)
TenX_data <- ScoreJackStraw(TenX_data, dims = 1:20)

set.seed(1)
TenX_data <- FindNeighbors(TenX_data, dims = 1:10, k.param=5)

TenX_data <- FindClusters(TenX_data, resolution = 0.4)

results=as.data.frame(TenX_data@active.ident)
results[,1]=as.integer(results[,1])
col=brewer.pal(12,"Paired")
position=read.table("./Report_Data/Pinus_tabuliformis/YSG26/manually_filtered/subdata/L13_mf/barcodes_pos.tsv.gz",header=F,row.names = 1,sep="\t")
position=position[rownames(results),]
colnames(position)=c("x","y")

position$cluster=results[,1]
plot(cbind(position[,1],-1*position[,2]),col=col[position[,3]],pch=16,cex=1)

position[position$cluster==4,]$cluster=2
position[position$cluster==5,]$cluster=4
position[position$cluster==6,]$cluster=5
col=brewer.pal(12,"Paired")[c(1,2,7,5,6)]
plot(cbind(position[,1],-1*position[,2]),col=col[position[,3]],pch=16,cex=1)

Idents(TenX_data)=position$cluster

marker_genes = FindAllMarkers(TenX_data)
marker_genes = marker_genes[marker_genes$p_val_adj<0.05,]
marker_genes$cluster=as.integer(marker_genes$cluster)

write.csv(position,"./R_output/YSG26_annotation.csv")

### plot markers ###

list=unique(selected_genes)
name=list
pdf("~/yangji_project/analysis/x01_cell_types/YSG26.L13_markers.pdf",width = 5, height = 3)

ce1=2

for(i in 1:length(list)) {
  x=TenX_data@assays$RNA@counts[list[i],]
  sub=position[names(x),]
  sub$level=x
  #sub$level=log(x+1,2)
  mean=quantile(sub$level[sub$level>0],0.5)
  sub$level[sub$level<mean]=0
  
  p=ggplot(sub, aes(x=x, y=-1*y, color=level)) + 
    geom_point(shape=20,size=ce1) + scale_colour_gradientn(colours = rev(brewer.pal(n=11,name="Spectral"))) +
    theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
          axis.title = element_blank(),axis.text = element_blank(),axis.ticks = element_blank(),
          legend.title = element_blank(), legend.key.size = unit(10,"pt"), legend.position="right") +labs(title=paste(list[i],name[i]))
  
  
  print(p)
  message(i)
}
dev.off()


