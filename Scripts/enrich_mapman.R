library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(stringr)
library(RColorBrewer)

setwd('~/Documents/Bioinformatics/Qi_lab/gymnosperms_spatial_transcriptome/')
# gene2anno=read.table("gene2mapman.tsv.level3",header=T,sep="\t")
gene2anno=read.csv("./scanpy_output_v2/GB_mapman.tsv",header=T,sep="\t")

term2name=gene2anno[,c(2,2)]
term2gene=gene2anno[,c(2,1)]

data=read.csv("./R_output/GB_B2E01_sig_genes.csv",header=T)
data$gene=data$X

data=data[data$gene %in% gene2anno$id,]
results = compareCluster(gene~cluster, data = data, fun=enricher, pvalueCutoff=0.5, TERM2GENE=term2gene, TERM2NAME=term2name)
results = data.frame(results)
results$p.adjust=-log10(results$p.adjust)

# ggplot(results,aes(x=Cluster,y=Description)) +
#   geom_point(aes(fill=p.adjust,size=Count),alpha=0.9,pch=21,colour="gray25") + #fill对应点的填充色，colour对应点的边框色
#   scale_fill_gradientn(values = seq(0,1,0.1), colours = rev(brewer.pal(11,"RdYlBu"))) + #设定颜色的变化范围
#   scale_size_area(max_size = 10, breaks=c(10,20)) + #设定点的大小比例和图例上显示的间隔
#   labs(y='',x='',fill='FDR',size='Gene number') +
#   theme(axis.text.x = element_text(angle = 90,color="black"),axis.text.y = element_text(color="black"))

ggplot(results,aes(x=Cluster,y=factor(Description,levels = rev(unique(Description))))) +
  geom_point(aes(fill=p.adjust,size=Count),alpha=0.9,pch=21,colour="gray25") + #fill对应点的填充色，colour对应点的边框色
  scale_fill_gradientn(values = seq(0,1,0.1), colours = rev(brewer.pal(11,"RdYlBu"))) + #设定颜色的变化范围
  scale_size_area(max_size = 10, breaks=c(10,20)) + #设定点的大小比例和图例上显示的间隔
  labs(y='',x='',fill='FDR',size='Gene number') +
  theme(axis.text.x = element_text(angle = 90,color="black"),axis.text.y = element_text(color="black"))


result <- read.csv("GMD26_cluster_347.csv", header=T, sep=',')
result$expression_fraction <- as.integer(result$expression_fraction * 100)

ggplot(result,aes(x=annotation,y=factor(gene, levels = rev(unique(gene))))) + 
  geom_point(aes(fill=mean_counts,size=expression_fraction),alpha=0.9,pch=21,colour="white") + #fill对应点的填充色，colour对应点的边框色
  sca