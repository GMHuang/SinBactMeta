library(monocle)
library(dplyr)

cds<-GetAssayData(pbmc,slot = "counts")

Mono_matrix<-as(as.matrix(GetAssayData(Mono_tj,slot = "counts")), 'sparseMatrix')
feature_ann<-data.frame(gene_id=rownames(Mono_matrix),gene_short_name=rownames(Mono_matrix))
rownames(feature_ann)<-rownames(Mono_matrix)
Mono_fd<-new("AnnotatedDataFrame", data = feature_ann)

sample_ann<-Mono_tj@meta.data
Mono_pd<-new("AnnotatedDataFrame", data =sample_ann)

Mono.cds<-newCellDataSet(Mono_matrix,phenoData =Mono_pd,featureData =Mono_fd,expressionFamily=negbinomial.size())

head(pData(Mono.cds))
head(fData(Mono.cds))

Mono.cds <- estimateSizeFactors(Mono.cds)
Mono.cds <- estimateDispersions(Mono.cds)

disp_table <- dispersionTable(Mono.cds)
unsup_clustering_genes <- subset(disp_table)
unsup_clustering_genes <- subset(disp_table, mean_expression >= 0)
Mono.cds <- setOrderingFilter(Mono.cds, unsup_clustering_genes$gene_id)

deg.cluster<-FindAllMarkers(pbmc)
unsup_clustering_genes<-subset(deg.cluster,p_val_adj<0.05)$gene
Mono.cds <- setOrderingFilter(Mono.cds, unsup_clustering_genes)

Mono.cds <- reduceDimension(
  Mono.cds,
  max_components = 2,
  method = 'DDtree')

Mono.cds <- orderCells(Mono.cds)
head(pData(Mono.cds))

plot_cell_trajectory(Mono.cds,color_by = "State",cell_size = 1)
plot_cell_trajectory(Mono.cds,color_by = "seurat_clusters",cell_size = 3)
plot_cell_trajectory(Mono.cds, color_by = "Pseudotime",cell_size = 3,cell_link_size = 1,show_branch_points = T)

p<-plot_cell_trajectory(Mono.cds, color_by = "seurat_clusters",cell_size = 2)
plotly::ggplotly(p)
p$data
write.csv(p$data,file = "trajectory.csv")