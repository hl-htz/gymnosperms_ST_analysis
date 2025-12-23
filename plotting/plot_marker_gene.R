library(Seurat)
library(dplyr)
library(ggsci)
library(RColorBrewer)

setwd('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_spatial_transcriptome/')

data1 <- Read10X(data.dir = "./Report_Data/Ginkgo_biloba/GBB15/manually_filtered/subdata/L7_mf/")
data2 <- Read10X(data.dir = "./Report_Data/Ginkgo_biloba/GBE40/manually_filtered/subdata/L7_mf/")
data3 <- Read10X(data.dir = "./Report_Data/Ginkgo_biloba/GBG6/manually_filtered/subdata/L7_mf/")
data4 <- Read10X(data.dir = "./Report_Data/Gnetum_montanum/GMB3/manually_filtered/subdata/L7_mf/")
data5 <- Read10X(data.dir = "./Report_Data/Gnetum_montanum/GMD26/manually_filtered/subdata/L7_mf/")
data6 <- Read10X(data.dir = "./Report_Data/Gnetum_montanum/GME37/manually_filtered/subdata/L7_s11/")


TenX_data <- CreateSeuratObject(counts = data1, project = "TenX_data",min.cells = 1, min.features = 1)
position = read.table("./Report_Data/Ginkgo_biloba/GBB15/manually_filtered/subdata/L7_mf/barcodes_pos.tsv.gz",
                      header = F, row.names = 1, sep = "\t")
TenX_data <- CreateSeuratObject(counts = data2, project = "TenX_data",min.cells = 1, min.features = 1)
position = read.table("./Report_Data/Ginkgo_biloba/GBE40/manually_filtered/subdata/L7_mf/barcodes_pos.tsv.gz",
                      header = F, row.names = 1, sep = "\t")
TenX_data <- CreateSeuratObject(counts = data3, project = "TenX_data",min.cells = 1, min.features = 1)
position = read.table("./Report_Data/Ginkgo_biloba/GBG6/manually_filtered/subdata/L7_mf/barcodes_pos.tsv.gz",
                      header = F, row.names = 1, sep = "\t")

TenX_data <- CreateSeuratObject(counts = data4, project = "TenX_data",min.cells = 1, min.features = 1)
position = read.table("./Report_Data/Gnetum_montanum/GMB3/manually_filtered/subdata/L7_mf/barcodes_pos.tsv.gz",
                      header = F, row.names = 1, sep = "\t")
TenX_data <- CreateSeuratObject(counts = data5, project = "TenX_data",min.cells = 1, min.features = 1)
position = read.table("./Report_Data/Gnetum_montanum/GMD26/manually_filtered/subdata/L7_mf/barcodes_pos.tsv.gz",
                      header = F, row.names = 1, sep = "\t")
TenX_data <- CreateSeuratObject(counts = data6, project = "TenX_data",min.cells = 1, min.features = 1)
position = read.table("./Report_Data/Gnetum_montanum/GME37/manually_filtered/subdata/L7_s11/barcodes_pos.tsv.gz",
                      header = F, row.names = 1, sep = "\t")

gene1 = 'Gb-29220'
gene2 = 'Gb-06451'

gene1 = 'TnS000092337g02'
gene2 = 'TnS000006303g04'

colnames(position)=c("x","y")
position['y'] = 1000 - position['y']

x1=TenX_data@assays$RNA$counts[gene1,]
#x1=log1p(x1)
sub=position[names(x1),]
sub$level=x1

ce=3

p1=ggplot(sub, aes(x=x, y=y, color=level)) + 
  geom_point(shape=20,size=ce) + scale_colour_gradientn(colours = c("black", "red")) +
  theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.title = element_blank(), legend.text = element_blank(), legend.position="right") + 
  xlim(0,1100)+ylim(0,1100)+ labs(title=gene1) + coord_fixed(ratio = 1)

x2=TenX_data@assays$RNA$counts[gene2,]
#x2=log1p(x2)
sub=position[names(x2),]
sub$level=x2

ce=3

p2=ggplot(sub, aes(x=x, y=y, color=level)) + 
  geom_point(shape=20,size=ce) + scale_colour_gradientn(colours = c("black", "green")) +
  theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.title = element_blank(), legend.text = element_blank(), legend.position="right") + 
  xlim(0,1100)+ylim(0,1100)+ labs(title=gene2) + coord_fixed(ratio = 1)


x3=TenX_data@assays$RNA$counts[gene1,]
x3=log1p(x3)
sub=position[names(x3),]
sub$level=x3

ce=3

p3=ggplot(sub, aes(x=x, y=y, color=level)) + 
  geom_point(shape=20,size=ce) + scale_colour_gradientn(colours = c("black", "red")) +
  theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.title = element_blank(), legend.text = element_blank(), legend.position="right") + 
  xlim(0,1100)+ylim(0,1100)+ labs(title=gene1) + coord_fixed(ratio = 1)

x4=TenX_data@assays$RNA$counts[gene2,]
x4=log1p(x4)
sub=position[names(x4),]
sub$level=x4

ce=3

p4=ggplot(sub, aes(x=x, y=y, color=level)) + 
  geom_point(shape=20,size=ce) + scale_colour_gradientn(colours = c("black", "green")) +
  theme(panel.background = element_rect(fill = "black"), panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.title = element_blank(), legend.text = element_blank(), legend.position="right") + 
  xlim(0,1100)+ylim(0,1100)+ labs(title=gene2) + coord_fixed(ratio = 1)

print(p1)
print(p2)
print(p3)
print(p4)



