library(dplyr)
library(Seurat)
library(patchwork)

# Load the PBMC dataset
Human_intestine_1 <- Read10X(data.dir = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/human_intestine_1/")
Human_intestine_2 <- Read10X(data.dir = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/human_intestine_2/")
Human_intestine_3 <- Read10X(data.dir = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/human_intestine_3/")
Human_intestine_4 <- Read10X(data.dir = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/human_intestine_4/")
Human_colon_5<- Read10X(data.dir = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/human_colon_5/")
Human_colon_6<- Read10X(data.dir = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/human_colon_6/")
# Initialize the Seurat object with the raw (non-normalized data).
Human_intestine_1  <- CreateSeuratObject(counts = Human_intestine_1, project = "Ileum", min.cells = 3, min.features = 200)
Human_intestine_2  <- CreateSeuratObject(counts = Human_intestine_2, project = "Jejunum 2", min.cells = 3, min.features = 200)
Human_intestine_3  <- CreateSeuratObject(counts = Human_intestine_3, project = "Jejunum 1", min.cells = 3, min.features = 200)
Human_intestine_4  <- CreateSeuratObject(counts = Human_intestine_4, project = "Duodenum", min.cells = 3, min.features = 200)
Human_colon_5  <- CreateSeuratObject(counts = Human_colon_5, project = "Colon Proximal", min.cells = 3, min.features = 200)
Human_colon_6  <- CreateSeuratObject(counts = Human_colon_6, project = "Colon Distal", min.cells = 3, min.features = 200)


#Merging two Seurat objects
EC0 <- merge(x = Human_intestine_1, y= list(Human_intestine_2,Human_intestine_3,Human_intestine_4,Human_colon_5,Human_colon_6))
saveRDS(EC0, file = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/EC0.RDS")

# Load the RDS file
EC0 <- readRDS("C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/EC0.RDS")

# Check the loaded object
print(EC0)


#Checking mt percentage
EC0[["percent.mt"]] <- PercentageFeatureSet(EC0, pattern = "^MT-")
hist(EC0[["percent.mt"]]$percent.mt)
hist(EC0[["nCount_RNA"]]$nCount_RNA)
hist(log10(EC0[["nCount_RNA"]]$nCount_RNA + 1), 
     main = "Log10 Transformed nCount_RNA", 
     xlab = "Log10(nCount_RNA + 1)", 
     xlim = c(1, max(log10(EC0[["nCount_RNA"]]$nCount_RNA + 1))))

hist(EC[["nFeature_RNA"]]$nFeature_RNA)
hist(log10(EC0[["nFeature_RNA"]]$nFeature_RNA + 1), 
     main = "Log10 Transformed nFeature_RNA", 
     xlab = "Log10(nFeature_RNA + 1)", 
     xlim = c(1, max(log10(EC0[["nFeature_RNA"]]$nFeature_RNA + 1))))


#Quality control
View(EC0@meta.data)
View(EC@meta.data)
View(EC1@meta.data)
VlnPlot(EC0, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(EC, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(EC, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1+plot2
#EC- nFeature- 2.4 and 3.6 ; nCount- 2.7 and 4.3
EC <- subset(EC0, subset = nFeature_RNA > 250 & nFeature_RNA < 3980 & nCount_RNA > 500 & nCount_RNA < 19951 & percent.mt < 25)
#EC1- nFeature- 2.3 and 3.7; nCount- 2.7 and 4.5
EC1 <- subset(EC0, subset = nFeature_RNA > 198 & nFeature_RNA < 5010 & nCount_RNA > 500 & nCount_RNA < 31622 & percent.mt < 25)
##EC2- nFeature- 2.4 and 3.7; nCount- 2.7 and 4.4
EC2 <- subset(EC0, subset = nFeature_RNA > 250 & nFeature_RNA < 5010 & nCount_RNA > 500 & nCount_RNA < 25117 & percent.mt < 25)
EC0
EC
EC1
EC2
table(Idents(EC2))
table(Idents(EC))
table(Idents(EC1))
saveRDS(EC, file = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/EC.RDS")
View(EC)


#Normalize the data
EC <- NormalizeData(EC, normalization.method = "LogNormalize", scale.factor = 10000)
EC
View(EC@meta.data)
EC1 <- NormalizeData(EC1, normalization.method = "LogNormalize", scale.factor = 10000)
EC1
EC2 <- NormalizeData(EC2, normalization.method = "LogNormalize", scale.factor = 10000)
EC2

VlnPlot(EC, features = c("CDH5", "PECAM1", "KDR", "EPCAM", "PDGFRA", "CDH1", "PTPRC"))
VlnPlot(EC1, features = c("CDH5", "PECAM1", "KDR", "EPCAM", "PDGFRA", "CDH1", "PTPRC"))
VlnPlot(EC2, features = c("CDH5", "PECAM1", "KDR", "EPCAM", "PDGFRA", "CDH1", "PTPRC"))


EC<- subset (EC, subset = CDH5>1 | PECAM1>1 | KDR>1)
EC <-subset (EC, subset = EPCAM<1)
EC<-subset (EC, subset = PDGFRA<1)
EC<- subset (EC, subset = CDH1<1)
EC <- subset (EC, subset = PTPRC<1) 

#Find Variable features
EC <- FindVariableFeatures(EC, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(EC), 10)
top10
plot1 <- VariableFeaturePlot(EC)
plot2 <- LabelPoints(plot=plot1, points = top10, repel = TRUE)
plot2
top11 <- head(VariableFeatures(EC), 50)
top11


#Scaling the data
all.genes <- rownames(EC)
all.genes
# MergedHuman <- ScaleData(MergedHuman, features = all.genes)
EC <- ScaleData(EC)
EC
EC <- ScaleData(EC, vars.to.regress = 'percent.mt')
EC
hist(EC[["percent.mt"]]$percent.mt)
RDS(EC, file = "C:/Users/navee/OneDrive/Documents/STEM_CELL_biology_Brisa/Human Intestine for Naveena-selected/MergedHuman1.RDS")

#PCA
EC <- RunPCA(EC, features = VariableFeatures(object = EC))
# Examine and visualize PCA results a few different ways
print(EC[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(EC, dims = 1:2, reduction = "pca")
EC

DimHeatmap(EC, dims = 1:17, cells = 500, balanced = TRUE)

ElbowPlot(EC)

#Clustering
EC <- FindNeighbors(EC, dims = 1:15)
EC <- FindClusters(EC, resolution = 0.5)
# Look at cluster IDs of the first 5 cells
head(Idents(EC), 5)

#Non-linear dimensional reduction
EC  <- RunUMAP(EC, dims = 1:15)
# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
DimPlot(EC, reduction = "umap", label = TRUE)

EC <- RunTSNE(object = EC)
DimPlot(object = EC, reduction = "tsne")

# Joining Layers
EC <- JoinLayers(EC)
# find markers for every cluster compared to all remaining cells, report only the positive
# ones
EC.markers <- FindAllMarkers(EC, only.pos = TRUE)
topmarkers <- EC.markers %>%
  group_by(cluster) %>%
  slice_max(n=50, order_by = avg_log2FC)
print(topmarkers, n = Inf)

FeaturePlot(EC, features = c("LYVE1", "PDPN", "CDH5", "KDR", "EPCAM", "PDGFRA", "PTPRC", "PROX1", "PECAM1", 
                                      "ESAM", "CD44", "LGR5","VWF","CDH1"))
FeaturePlot(EC, 
            features = c("LYVE1", "PDPN", "CDH5", "KDR", "EPCAM", "PDGFRA", 
                         "PTPRC", "PROX1", "PECAM1", "ESAM", "CD44", 
                         "LGR5", "VWF", "CDH1"), 
            label = TRUE,                   # Add cluster labels
            label.size = 3,                  # Adjust label size
            cols = c("lightgrey", "blue", "red", "green", "purple", "orange"))  # Adjust color scale



#Separate based on markers of LEC and BEC
#LEC Subclustering

LEC <- subset(x= EC, idents = c("0","1","6","8","11","12"))
DimPlot(LEC, reduction = "umap", label = TRUE)

# Filter out empty clusters
LEC <- subset(LEC, seurat_clusters %in% c(0,1,6,8,11,12))

# Now, try the plot again
DimPlot(LEC, split.by = "orig.ident", label = TRUE)
DimPlot(LEC, label = TRUE) +
  annotate("text", x = 0, y = 11, label = "LEC", size = 6, color = "blue", fontface = "bold")


#Cluster composition analysis
table(LEC$seurat_clusters)
prop.table(table(LEC$seurat_clusters)) * 100

cluster_counts <- table(Idents(LEC))
cluster_summary <- as.data.frame(cluster_counts)
colnames(cluster_summary) <- c("Cluster", "Cell_Count")
cluster_summary$Percentage <- (cluster_summary$Cell_Count / sum(cluster_summary$Cell_Count)) * 100
cluster_summary <- cluster_summary[order(cluster_summary$Cluster), ]
print(cluster_summary)

#Stacked Barplot
# Summarize data by sample and cluster
cluster_summary <- as.data.frame(table(LEC$orig.ident, LEC$seurat_clusters))
colnames(cluster_summary) <- c("Sample", "Cluster", "Count")

# Calculate percentages
cluster_summary <- cluster_summary %>%
  group_by(Sample) %>%
  mutate(Percentage = Count / sum(Count) * 100)

# Remove rows with 0 count or 0 percentage
cluster_summary <- cluster_summary %>%
  filter(Count > 0)

# Specify the desired order of samples
desired_order <- c("Duodenum", "Jejunum 1", "Jejunum 2", "Ileum", "Colon Proximal", "Colon Distal")

# Convert 'Sample' to a factor with the specified order
cluster_summary$Sample <- factor(cluster_summary$Sample, levels = desired_order)

# Plot stacked bar plot with rearranged order
ggplot(cluster_summary, aes(x = Sample, y = Percentage, fill = Cluster)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "LEC Percentage", 
       x = "Sample", 
       y = "Percentage (%)", 
       fill = "Cluster") +
  scale_y_continuous(labels = scales::percent_format(scale = 1))

#umap visual
# Specify the desired order of splits
desired_order <- c("Duodenum", "Jejunum 1", "Jejunum 2", "Ileum", "Colon Proximal", "Colon Distal")

# Convert 'orig.ident' to a factor with the specified order
LEC$orig.ident <- factor(LEC$orig.ident, levels = desired_order)

# Plot UMAP with rearranged split panels
DimPlot(LEC, split.by = "orig.ident", label = TRUE) +
  labs(title = "LEC in Various regions of Small Intestine and Colon")




##BEC Subclustering

BEC <- subset(x= EC, idents = c("2","3","4","5","7","9","10"))
DimPlot(BEC, reduction = "umap", label = TRUE)

# Filter out empty clusters
BEC <- subset(BEC, seurat_clusters %in% c(2,3,4,5,7,9,10))

# Now, try the plot again
DimPlot(BEC, split.by = "orig.ident", label = TRUE)
DimPlot(BEC, label = TRUE) +
  annotate("text", x = -3, y = 11, label = "BEC", size = 6, color = "blue", fontface = "bold")


#Cluster composition analysis
table(BEC$seurat_clusters)
prop.table(table(BEC$seurat_clusters)) * 100

cluster_counts <- table(Idents(BEC))
cluster_summary <- as.data.frame(cluster_counts)
colnames(cluster_summary) <- c("Cluster", "Cell_Count")
cluster_summary$Percentage <- (cluster_summary$Cell_Count / sum(cluster_summary$Cell_Count)) * 100
cluster_summary <- cluster_summary[order(cluster_summary$Cluster), ]
print(cluster_summary)

#Stacked Barplot
# Summarize data by sample and cluster
cluster_summary <- as.data.frame(table(BEC$orig.ident, BEC$seurat_clusters))
colnames(cluster_summary) <- c("Sample", "Cluster", "Count")

# Calculate percentages
cluster_summary <- cluster_summary %>%
  group_by(Sample) %>%
  mutate(Percentage = Count / sum(Count) * 100)

# Remove rows with 0 count or 0 percentage
cluster_summary <- cluster_summary %>%
  filter(Count > 0)

# Specify the desired order of samples
desired_order <- c("Duodenum", "Jejunum 1", "Jejunum 2", "Ileum", "Colon Proximal", "Colon Distal")

# Convert 'Sample' to a factor with the specified order
cluster_summary$Sample <- factor(cluster_summary$Sample, levels = desired_order)

# Plot stacked bar plot with rearranged order
ggplot(cluster_summary, aes(x = Sample, y = Percentage, fill = Cluster)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "BEC Percentage", 
       x = "Sample", 
       y = "Percentage (%)", 
       fill = "Cluster") +
  scale_y_continuous(labels = scales::percent_format(scale = 1))

#umap visual
# Specify the desired order of splits
desired_order <- c("Duodenum", "Jejunum 1", "Jejunum 2", "Ileum", "Colon Proximal", "Colon Distal")

# Convert 'orig.ident' to a factor with the specified order
BEC$orig.ident <- factor(BEC$orig.ident, levels = desired_order)

# Plot UMAP with rearranged split panels
DimPlot(BEC, split.by = "orig.ident", label = TRUE) +
  labs(title = "BEC in Various regions of Small Intestine and colon")

# find all markers of cluster 0
cluster0.markers <- FindMarkers(LEC, ident.1 = 0)
head(cluster0.markers, n = 200)

# extract the top 200 marker names
top_200_markers <- rownames(head(cluster0.markers, n = 200))

# print the marker names
top_200_markers

# find all markers of cluster 1
cluster1.markers <- FindMarkers(LEC, ident.1 = 1)
head(cluster1.markers, n = 200)

# extract the top 200 marker names
top_200_markers <- rownames(head(cluster1.markers, n = 200))

# print the marker names
top_200_markers

# find all markers of cluster 6
cluster6.markers <- FindMarkers(LEC, ident.1 = 6)

# extract the top 200 marker names
top_200_markers <- rownames(head(cluster6.markers, n = 200))

# print the marker names
top_200_markers

# find all markers of cluster 6
cluster6.markers <- FindMarkers(LEC, ident.1 = 6)
cluster8.markers <- FindMarkers(LEC, ident.1 = 8)
cluster11.markers <- FindMarkers(LEC, ident.1 = 11)
cluster12.markers <- FindMarkers(LEC, ident.1 = 12)

# extract the top 200 marker names
top_200_markers <- rownames(head(cluster6.markers, n = 200))
top_200_markers.8 <- rownames(head(cluster8.markers, n = 200))
top_200_markers.11 <- rownames(head(cluster11.markers, n = 200))
top_200_markers.12 <- rownames(head(cluster12.markers, n = 200))

# print the marker names
top_200_markers.8
top_200_markers.11
top_200_markers.12


