
setwd('/Users/lorenzolobianco/Desktop/transcriptomics/laboratory/project_ventral_midbrain_scRNA//')

library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)


load('SRA667466_SRS3060012.sparse.RData')



# rows are named by gene- but here they put together both the gene name and ensembl ID:
sm@Dimnames[[1]]<-sub('[_].*', '', sm@Dimnames[[1]] )

#remove duplicates
sm<-sm[!duplicated(rownames(sm)),]

#initialize seurat object (with non normnalized data) and quality control.
midbrain<- CreateSeuratObject(counts = sm, project = 'midbrain', min.cells = 3, min.features = 200)
midbrain   
#now 22592 rows (genes) across 8370 cells (samples)


### CELL QUALITY CONTROL:
# - number of unique genes detected in each cell: low quality cells or empty droplets (few genes with counts >0)
# - cell doublets --> high count of expressed genes -similarly, the total number of reads detected in a cell
# - percentage of reads that map on MT genome (low quality/ dying cells have extensive mt contamination) --> PercentageFeatureSet() function computes mt QC metrics

# select rows with name that starts with MT
grep('^mt-', rownames(midbrain), value = T)
midbrain[['percent.mt']]<- PercentageFeatureSet(midbrain, pattern = '^mt-') #computes the % of all counts that belong to MT set and creates a new column 'percent.mt'.

# ribosomal protein genes 'eat up' many reads because highly expressed--> their gene name usually starts with 'RPL' or 'RPS'
grep('^Rp[ls]', rownames(midbrain), value = T)
midbrain[['percent.rbp']]<- PercentageFeatureSet(midbrain, pattern= '^Rp[ls]')

head(midbrain@meta.data) #nFeauture means the number of unique genes in a cell, nCount means the number of reads after UMI selection) in a cell. the first column is the ID of a cell.

# visualize QC metrics as violin plot:
VlnPlot(midbrain, features = c('nCount_RNA', 'nFeature_RNA', 'percent.mt', 'percent.rbp'), ncol=4)

#without dots:
VlnPlot(midbrain, features = c('nCount_RNA', 'nFeature_RNA', 'percent.mt', 'percent.rbp'),ncol=4, pt.size = 0 )


# feauture-feature (feature of metadata used before) relationship with FeatureScatter function.
plot1<-FeatureScatter(midbrain, feature1 = 'nCount_RNA', feature2 = 'percent.mt')
plot1 #not so correlated

plot2<-FeatureScatter(midbrain, feature1 = 'nCount_RNA', feature2 = 'nFeature_RNA')
plot2 #very correlated

plot3<-FeatureScatter(midbrain,feature1 =  'nCount_RNA', feature2 = 'percent.rbp')
plot3 #not so correlated

#the only visible correlation is between the overall number of genes detected and the number of reads (after UMI filtering)
#when they both are too low--> empty droplet
#when they both are too high --> probably doublet
#so: quality subsetting, 
midbrain<- subset(midbrain, subset = nFeature_RNA>200 & nFeature_RNA <2000 & percent.mt <4 ) 

midbrain #now 22592 genes and only 7263 cells.



##### NORMALIZING DATA: from counts per 10K to log(CP10K)
midbrain<- NormalizeData(midbrain, normalization.method = 'LogNormalize', scale.factor = 10000)

#but the original counts and the normalized counts are buried inside the Seurat object:
midbrain@assays$RNA$counts #the original raw
midbrain@assays$RNA$data #normalized (remember that dots are genes not expressed in that cell)


#take a look to the genes that have the highest mean expression level across the cells:

gene.expression<- apply(midbrain[['RNA']]$data, 1, mean) #mean of expression of each gene across the cells
gene.expression<-sort(gene.expression, decreasing = T) #sorting them

head(gene.expression, n = 50)




# CELL CYCLE: seurat contains a pre-computed list of cell cycle specific genes that can be used to guess which cycle-cell phase each cell is in
cc.genes.updated.2019 #list of genes

midbrain<-CellCycleScoring(midbrain, 
                 s.features = cc.genes.updated.2019$s.genes, #for S phase
                 g2m.features = cc.genes.updated.2019$g2m.genes, #for g2m phase
                  set.ident = TRUE)
midbrain[[]]





# each cell is a point in a n-dimensional space (n= number of genes). the closer two points, the more similar are the transcriptomes of the correspong cells.
#however the dimension are too many, and , also, most of coordinates of each cell will be 0, so, the choice is to keep only a subset of genes: those with greatest variability of expression:
# those are the ones that make the difference from one cell type to another.
midbrain<- FindVariableFeatures(midbrain, selection.method = 'vst', nfeatures = 2000) #2000 genes with more variability , VST compute the mean-variance relationship of each gene and chooses the 2000 genes with highest variance

top10<-head(VariableFeatures(midbrain), 10) #10 most variable genes

plot1<- VariableFeaturePlot(midbrain) #x= mean expression of each gene, y=variance normalized
plot2<- LabelPoints(plot = plot1, points = top10, repel = T) #same as before but with the top10 genes labeled

plot2 




#### SCALING:
#shift the expression of each gene so that the mean expression across the cells is 0 and the variance is 1.
#this step gives equal weight in downstream analysis--> high expression will have >0, average expression=0, low expression : <0.
#this is done for all the genes

all.genes<-rownames(midbrain)

midbrain<-ScaleData(midbrain, features = all.genes)

#EXAMPLE of gene scaled
midbrain@assays$RNA$scale.data['Malat1',]


#### DIMENSIONALITY REDUCTION:
#PCA is performed not on all the genes but only on the 2000 most variable.
# before PCA data are scaled.
# the 'loadings' are the correlation between the original variables and the principal component.

# positive loading indicates that the variable (gene) contributes a lot in a positive way to that component (when the gene is highly expressed the component increases)
# 0 loading values means that if the gene increase the component is not influenced.
# negative loading indicates that the variable (gene) contributes a lot in a negative way to that component


midbrain<-RunPCA(midbrain, features = VariableFeatures(object = midbrain)) #pca
print(midbrain[['pca']], dims = 1:5, nfeatures = 5) # 5 PC

VizDimLoadings(midbrain, dims = 1:2, reduction = 'pca') #useful to see the loadings (weight) of genes of the first 2 PC

DimPlot(midbrain, reduction = 'pca') #all cells are colored according to cicly cell phase, they do not seem to group according to the cc phase


#elbow to see the top component 
ElbowPlot(midbrain, ndims = 20)

#keep  all the PCs until 75% of variance is explained:
pc.touse<-(midbrain$pca@stdev)^2 #variance
pc.touse<- pc.touse/sum(pc.touse) #trasform in %, the sum will be 1
pc.touse<-cumsum(pc.touse)[1:50] # example:  PC1 explains 30%, PC1+PC2 50%, PC1+PC2+PC3 explain 65% ecc, until to PC50
pc.touse<-min(which(pc.touse>=0.75)) #min number of PCs that explain 75% of total variance
pc.touse
# the vignette of seurat usually use 10 PCs (I am lucky!, exactly 10 PCs)

#now with 85%
pc.touse_1<-(midbrain$pca@stdev)^2 #variance
pc.touse_1<- pc.touse_1/sum(pc.touse_1) #trasform in %, the sum will be 1
pc.touse_1<-cumsum(pc.touse_1)[1:50] # example:  PC1 explains 30%, PC1+PC2 50%, PC1+PC2+PC3 explain 65% ecc, until to PC50
pc.touse_1<-min(which(pc.touse_1>=0.85)) #min number of PCs that explain 85% of total variance
pc.touse_1 #20 PC




##### CLUSTERING:
#seurat constructs a KNN graph based on euclidean distance in PCA spce, connecting each node (cell) to the k- nearest neighborns
# and refines the edge weights between any two connected cells based on jaccard similarity (shared overlap in their local neighbors)
# function--> FindNeighbors()

midbrain<- FindNeighbors(midbrain, dims = 1:10) #10 PCs, as in the vignette
midbrain1<-FindNeighbors(midbrain, dims = 1:20)
#cluster cell--> Louvain algorithm -_> FindCluster()
midbrain<- FindClusters(midbrain, resolution = 0.1) #clustering of cells using the graph created with FindNeighbors. resolution=0.5 --> less than 1, so less number of cluster (but bigger)
midbrain1<- FindClusters(midbrain1, resolution = 0.3)

head(Idents(midbrain), 5 ) # cluster ID for the first 5 cells. 
# levels means that there are 17 clusters (from 0 to 16)

head(midbrain[[]], 5 )

# plot them in the space of the first 2 PCA components:
DimPlot(midbrain, reduction = 'pca') #principal component plot
DimPlot(midbrain1, reduction = 'pca')
# it is possible to see how the points (cells) are spread by the first 2 PCs 

# for visualization and 2D plotting there better strategies: t_SNE and UMAP:

#t_SNE:
midbrain<-RunTSNE(midbrain, dims = 1:10)
DimPlot(midbrain, reduction = 'tsne')

#UMAP:
midbrain<-RunUMAP(midbrain, dims = 1:10)
DimPlot(midbrain, reduction = 'umap')+ggtitle('UMAP with resolution 0.3 and 11 PCs')


midbrain1<-RunUMAP(midbrain1, dims=1:20) #for 20PC used
DimPlot(midbrain1, reduction = 'umap') + ggtitle('UMAP with resolution 0.3 and 20 PCs')


# check if some critical quality parameters influenced the clustering:
VlnPlot(midbrain, features = 'nCount_RNA')

VlnPlot(midbrain, features = 'nFeature_RNA')

VlnPlot(midbrain, features = 'percent.mt')

VlnPlot(midbrain, features = 'percent.rbp')

# or CELL CYCLE:
library(ggplot2)
midbrain@meta.data %>%
  group_by(seurat_clusters, Phase) %>%
  count() %>% #counts how many cells there are in each combination of cluster and phase of cc
  group_by(seurat_clusters) %>% 
  mutate(percent=100*n/sum(n)) %>% #for each cluster computes the % of cells in each phase of cc
  ungroup() %>%
  ggplot(aes(x=seurat_clusters, y=percent, fill = Phase)) + 
  geom_col()+
  ggtitle('percentage of cell cycle per cluster')


#useful to see whether some clusters are dominated by cells in a particolar phase of cc,
#anyway it is not a big problem if we are able to assign a cell type to the cluster.





#### FINDING MARKER GENES
cluster2.markers<- FindMarkers(midbrain, ident.1 = 2, min.pct= 0.25, test.use= 'wilcox') #find marker of cluster 2
head(cluster2.markers, n=5)


# but can be iterated automatically with FindAllMarkers
#return only genes 'over expressed', found in at least 25% of the cells, and with a logFC treshold of at least 0.25

midbrain.markers<- FindAllMarkers(midbrain,
                               only.pos = TRUE,
                               min.pct = 0.25, 
                               logfc.threshold = 0.25)

#and display only the top n (5 in this case) genes for each cluster.
midbrain.markers %>%
  group_by(cluster) %>%
  slice_max(n=5, 
            order_by = avg_log2FC)  %>%
print( n=85)

 



 midbrain.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10 #top 10 genes per cluster

  midbrain.markers %>%
   group_by(cluster) %>%
   top_n(n = 5, wt = avg_log2FC) -> top5 #top 5 genes per cluster

  midbrain.markers %>%
    group_by(cluster) %>%
    top_n(n = 2, wt = avg_log2FC) -> top2
  
  
DoHeatmap(midbrain, features = top10$gene) + NoLegend()
DoHeatmap(midbrain, features = top2$gene) + NoLegend()
#seems that some cluster share part of their over-expressed genes like cluster 0 and 3, and 3-8

####0 vs 3
#let's see the marker for cluster 1 sorted by logFC: (cluster 0 vs all other clusters)
cluster0.marker<- FindMarkers(midbrain, ident.1 = 0, min.pct=0.25, test.use='wilcox')

cluster0.marker<-cluster0.marker[order(-cluster0.marker$avg_log2FC), ]
head(cluster0.marker, n= 10)

# and for cluster 3 (cluster 3 vs all)
cluster3.marker<- FindMarkers(midbrain, ident.1 = 3, min.pct=0.25, test.use='wilcox')

cluster3.marker<-cluster3.marker[order(-cluster3.marker$avg_log2FC), ]
head(cluster3.marker, n= 10)

# cluster 0 and 3 vs all (markers shared by 0 and 3.)
cluster0AND3.markers<-FindMarkers(midbrain, ident.1 = c(0,3), min.pct=0.25, test.use='wilcox')
cluster0AND3.markers<-cluster0AND3.markers[order(-cluster0AND3.markers$avg_log2FC),]
head(cluster0AND3.markers, n=10)

#now compare the 2 cluster: (are they different? or just different phase of the same cell?)
# over expressed in 1 but not in 2:
cluster03.marker<-FindMarkers(midbrain, ident.1 = 0,
                              ident.2 = 3, 
                              min.pct=0.25, 
                              test.use='wilcox')
cluster03.marker<-cluster03.marker[order(-cluster03.marker$avg_log2FC),]
head(cluster03.marker, n=20)

# --> hapln2 specific for 0 respect to cluster 3, but not for cluster 8:
VlnPlot(midbrain, features = 'Hapln2')
# so..: compare 3 with 8 and 0 with 8
cluster8.marker<- FindMarkers(midbrain, ident.1 = 8, min.pct=0.25, test.use='wilcox')
cluster8.marker<-cluster8.marker[order(-cluster8.marker$avg_log2FC), ]
head(cluster8.marker, n= 10)
# gene carns specific for 8

cluster38.marker<-FindMarkers(midbrain, ident.1 = 3,
                              ident.2 = 8, 
                              min.pct=0.25, 
                              test.use='wilcox')
cluster38.marker<-cluster38.marker[order(-cluster38.marker$avg_log2FC),]
head(cluster38.marker, n=20)
#cluster 3--> slc1a1
# now for 0 vs 8
cluster08.marker<-FindMarkers(midbrain, ident.1 = 0,
                              ident.2 = 8, 
                              min.pct=0.25, 
                              test.use='wilcox')
cluster08.marker<-cluster08.marker[order(-cluster08.marker$avg_log2FC),]
head(cluster08.marker, n=10)
# seems that there no specific genes for cluster 0 respect to cluster 8--> same cell? 
cluster0AND8.markers<-FindMarkers(midbrain, ident.1 = c(0,8), min.pct=0.25, test.use='wilcox')
cluster0AND8.markers<-cluster0AND8.markers[order(-cluster0AND8.markers$avg_log2FC),]
head(cluster0AND8.markers, n=10)


cluster9.marker<- FindMarkers(midbrain, ident.1 = 9, min.pct=0.25, test.use='wilcox')




###
#cluster 0:
VlnPlot(midbrain, features = 'Hapln2') #oligodendrocytes


#cluster 1:
VlnPlot(midbrain, features = 'Cldn10') #astrocytes. 
VlnPlot(midbrain, features = 'Agt') #astrocytes 

#cluster 2:
VlnPlot(midbrain, features = 'Neu4') #oligodendrocytes precursor cells (OPC)
VlnPlot(midbrain, features = 'C1ql1') 
#cluster 3:
VlnPlot(midbrain, features = 'Rims2') # neural precursors

#cluster 4:
VlnPlot(midbrain, features = 'Ctla2a') #endothelial cells
VlnPlot(midbrain, features = 'Cldn5') #endothelial cells
#cluster 5: 
VlnPlot(midbrain, features = 'Scg2') #neurons
VlnPlot(midbrain, features = 'Snhg11') #neurons
# cluster 6: 

VlnPlot(midbrain, features = 'P2ry12') #microglia
VlnPlot(midbrain, features = 'Cd14') #macrophages

# cluster 7:
VlnPlot(midbrain, features = 'Mgp') #Fibroblasts
VlnPlot(midbrain, features = 'Dcn') #Fibroblasts

# cluster 8:
VlnPlot(midbrain, features = 'Pacs2') #oligodendrocytes 
VlnPlot(midbrain, features = 'Sec14l5')
#cluster 9
VlnPlot(midbrain, features = 'Tmem212') #ependymal cells
VlnPlot(midbrain, features = 'Sntn') #ependymal cells






new.cluster.ids<-c('oligodendrocytes', 'astrocytes', 'OPC', 'neural precursors', 'endothelial cells', 'neurons','microglia', 'Fibroblasts', 'oligodendrocytes', 'ependymal cells' )
names(new.cluster.ids)<- levels(midbrain)

midbrain <- RenameIdents(midbrain, new.cluster.ids)
DimPlot(midbrain, reduction = "umap", label = TRUE, pt.size = 0.5, repel = TRUE) + NoLegend()
DimPlot(midbrain, reduction = "tsne", label = TRUE, pt.size = 0.5) + NoLegend()
DotPlot(midbrain, features = c('Hapln2','Cldn10', 'C1ql1', 'Rims2', 'Cldn5', 'Snhg11', 'P2ry12', 'Mgp', 'Sec14l5', 'Tmem212'  ))+ theme(axis.text.x = element_text(angle = 45, hjust = 1))

DimPlot(midbrain, reduction = "umap", label = TRUE, pt.size = 1,
        repel = TRUE, label.size = 6) + NoLegend()


