library(monocle)
library(dplyr)
library(Seurat)
library(RColorBrewer)
library(colorRamps)
library(pheatmap)

setwd('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_ST/')

sample_list=c("s1","s2","s3")
sample_dir=c("/Users/hl/Documents/Bioinformatics/Data/BMK_S1000/gymnosperms_ST/Ginkgo_biloba/s1/subdata/L7_mf",
             "/Users/hl/Documents/Bioinformatics/Data/BMK_S1000/gymnosperms_ST/Ginkgo_biloba/s2/subdata/L7_mf",
             "/Users/hl/Documents/Bioinformatics/Data/BMK_S1000/gymnosperms_ST/Ginkgo_biloba/s3/subdata/L7_mf")
pos_list=c("s1.pos", "s2.pos", "s3.pos")

#laod samples
for (i in 1:length(sample_list)) {
  sample=sample_list[i]
  folder=sample_dir[i]
  data <- Read10X(data.dir = folder)
  
  TenX_data <- CreateSeuratObject(counts = data, project = sample)
  TenX_data$stim <- sample
  
  pos=read.table(paste(folder, '/barcodes_pos.tsv.gz', sep=''), header=F, row.names=1, sep='\t')
  colnames(pos)=c("x", "y")
  
  assign(sample, TenX_data)
  assign(pos_list[i], pos)
}

s1$orig.sample <- "GBB15"
s2$orig.sample <- "GBE40"
s3$orig.sample <- "GBG6"

s1$monocle_state <- cds[,cds@phenoData@data$stim == 's1']@phenoData@data$State
s2$monocle_state <- cds[,cds@phenoData@data$stim == 's2']@phenoData@data$State
s3$monocle_state <- cds[,cds@phenoData@data$stim == 's3']@phenoData@data$State

ce=0.5

s1.plot_data=s1.pos[]
s1.plot_data$x=s1.plot_data$x + 1100 * 0
s1.plot_data$level=s1$monocle_state
s2.plot_data=s2.pos[]
s2.plot_data$x=s2.plot_data$x + 1100 * 1
s2.plot_data$level=s2$monocle_state
s3.plot_data=s3.pos[]
s3.plot_data$x=s3.plot_data$x + 1100 * 2
s3.plot_data$level=s3$monocle_state

total_plot_data <- bind_rows(s1.plot_data, s2.plot_data, s3.plot_data)

p1=ggplot(total_plot_data, aes(x=x, y=y, color=level)) +
  geom_point(shape=20,size=ce) +
  theme(panel.background = element_rect(fill = "black"),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.title = element_blank(), legend.text = element_blank(), legend.position="right") + 
  xlim(0,1100 * 3) + ylim(0,1100) +
  labs(title='total_monocle_state') +
  coord_fixed(ratio = 1)

p1




