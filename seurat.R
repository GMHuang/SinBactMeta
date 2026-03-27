library(Seurat)
library(ggplot2)


your_data <- read.csv("data.csv",row.names = 1)

pbmc <- CreateSeuratObject(counts = your_data)
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize",scale.factor = 10000)

all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)

pbmc <- RunPCA(pbmc, features = all.genes, npcs = 20, nfeatures.print = 3)

print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(pbmc, dims = 1:2, reduction = "pca")
DimPlot(pbmc,reduction = "pca")
DimHeatmap(pbmc,dims = 1,balanced = TRUE)


pbmc <- JackStraw(pbmc, num.replicate = 200)
pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
JackStrawPlot(pbmc, dims = 1:20)
ElbowPlot(pbmc)
DimHeatmap(pbmc,dims=1:15, balanced = TRUE)

pbmc <- FindNeighbors(pbmc, dims = 1:3)
pbmc <- FindClusters(pbmc, resolution = 0.6)
head(Idents(pbmc), 5)

pbmc <- RunTSNE(pbmc, dims = 1:3)
DimPlot(pbmc, reduction = "tsne", pt.size = 3)

pbmc@meta.data$result<-result$group
DimPlot(pbmc, reduction = "tsne",group.by = "result", pt.size = 3)

p<-DimPlot(pbmc, reduction = "tsne", pt.size = 1.8)
plotly::ggplotly(p)
p$data
write.csv(p$data,file = "tsne.csv")
