library(colorRamps)
source("~/guochunce_project/moso_bamboo_shoot/analysis/x06_trajectory/plot_pseudotime_heatmap1.R")

mav <- function(x,n=5){
  m=as.integer(n/2)
  extra=rep(0,m)
  stats::filter(c(extra,x,extra),rep(1/n,n), sides=2)[(m+1):(length(x)+m)]
}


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

new_site_vec=site_vec[order(site_vec)]
which(new_site_vec==1)
which(new_site_vec==100)
which(new_site_vec<=50)

new_site_vec=mav(new_site_vec,20)
temp=new_site_vec-c(0,new_site_vec[1:(length(new_site_vec)-1)])
temp=mav(temp,20)
plot(temp,type='l',ylim=c(-1,1))

which(temp==max(temp[2000:3000]))
abline(v=1775)
abline(v=3629)
abline(v=2674)


split=c(1,1775,2674,3629,nrow(exp_matrix))
clusters=rep("zone1",nrow(exp_matrix))
for(i in 1:(length(split)-1)) {
  clusters[split[i]:split[i+1]]=paste("zone",i,sep="")
}
clusters=as.data.frame(clusters)
colnames(clusters)=c("cluster")
row.names(clusters)=rownames(exp_matrix)

ann_colors=list(clusters=c("S1"=brewer.pal(12, "Set3")[1],"S2"=brewer.pal(12, "Set3")[5],"S3"=brewer.pal(12, "Set3")[6]),"S4"=brewer.pal(12, "Set3")[4])
pheatmap(exp_matrix,scale = "none", cluster_cols = F, cluster_rows = F, show_rownames = F, show_colnames = F,color = hmcols, annotation_row = clusters,annotation_colors=ann_colors,gaps_row = split[2:(length(split)-1)]-1)

write.table(clusters,paste(out_path,file_suffix,".diff_zones_4",sep=""),sep="\t",quote = F, row.names = T, col.names = F)
