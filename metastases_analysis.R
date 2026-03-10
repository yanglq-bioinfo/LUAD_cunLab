library(Seurat)
library(ggplot2)
library(dplyr)
library(paletteer)


sce <- readRDS('metastases_fastMNN.rds')
# VlnPlot(sce, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) & xlab(NULL)
sce <- subset(sce, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 20 & nCount_RNA < 100000)
sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 3000)
sce <- ScaleData(sce, features = rownames(sce))
sce <- RunPCA(object = sce, features = VariableFeatures(object = sce))
sce <- RunUMAP(sce, 
               reduction = "mnn", 
               metric = "euclidean", #euclidean/manhattan
               n.neighbors = 20,
               n.epochs=200,
               negative.sample.rate = 15L,
               dims = 1:30)
saveRDS(sce,'luad_metastases_dim.rds')
sce <- readRDS('luad_metastases_dim.rds')
sce <- FindNeighbors(sce, reduction = "mnn", dims = 1:30)
sce <- FindClusters(sce, resolution = 1.4,verbose = FALSE)
sce <- subset(sce,idents = 42,invert=T)
sce <- subset(sce,idents = 43,invert=T)
markers <- c(
  'CLDN5','PECAM1','VWF',#Endothelial
  'CAPS','EPCAM','KRT8',#Epithelial
  'CLDN18','AQP4','AGER','SFTPD',#alveolar epithelial
  # 'AGER','CAV1','PDPN','RTKN2',#AT1 
  # 'SFTPD','SFTPC','LAMP3',#AT2 
  # 'HBA-A2','HBB-B1',#Red blood cell
  'COL1A1','DCN','COL1A2',#Fibroblast
  'CD79A','MS4A1','BANK1',#B cell
  'SDC1','JCHAIN','MZB1',#Plasma
  # "NRXN1","SCN7A",#Neuronal cells
  'CPA3','TPSB2','GATA2',#MAST
  'LYZ','C1QA','CD68',#Myeloid
  'CD3D','CD3E',#T cell
  'OLIG1','OLIG2','CLDN11','MOG',# Oligo
  # 'STMN1','TOP2A',# Prol
  # "TRDV2",#γδ T
  # 'FCGR3B','LYN','CXCR2',#Neutrophil
  'GNLY','PRF1','KLRF1'#NK
)

pp1 <- DimPlot(sce,label = T,label.size = 6) + NoLegend()
ggsave("umap.pdf", plot = pp1, width = 8, height = 6)
DefaultAssay(sce)<-"RNA"
pp2 <- DotPlot(sce, features = unique(markers)) + theme_bw(base_size = 13) + coord_flip() +  #,group.by = "subtype"
  theme(panel.grid = element_blank(),  
        axis.text.x=element_text(hjust = 0.5,vjust=1)) + #angle=90,
  scale_color_gradientn(values = seq(0,1,0.2),
                        colours = c('#330066','#336699','#66CC66','#FFCC33')) + 
  labs(x=NULL,y=NULL) 
DefaultAssay(sce)<-"integrated"
ggsave("marker.pdf", plot = pp2, width = 12, height = 9)

cluster_anno <- function(pbmc){
  C1 = c(23,41)
  # C2 = c(20,21)
  C3 = c(6,11,14,19,22,24,25,28,29,32,33,20,21)
  C4 = c(18,34)
  C5 = c(4,7,38)
  C6 = c(26,31,35,39,40)
  C7 = c(5,8,9,10,12,15,30)
  C8 = c(0,2,3,13,17,27,37)
  C9 = c(1)
  C10 = c(16)
  C11 = c(36)
  current.cluster.ids <- c(C1,C3,C4,C5,C6,C7,C8,C9,C10,C11)
  new.cluster.ids <- c(rep("Endothelial",length(C1)),
                       #rep("Alveolar",length(C2)),
                       rep("Epithelial",length(C3)),
                       rep("Fibroblast",length(C4)),
                       rep("B",length(C5)),
                       rep("Plasma",length(C6)),
                       rep("Myeloid",length(C7)),
                       rep("T",length(C8)),
                       rep("NK",length(C9)),
                       rep("MAST",length(C10)),
                       rep("Oligo",length(C11))
                      
  )
  pbmc@meta.data$celltype <- plyr::mapvalues(x = as.integer(as.character(pbmc@meta.data$seurat_clusters)), 
                                             from = current.cluster.ids, 
                                             to = new.cluster.ids)
  return(pbmc)
}

cluster_anno <- function(pbmc){
  C1 = c(23,41)
  C2 = c(20,21)
  C3 = c(6,11,14,19,22,24,25,28,29,32,33)
  C4 = c(18,34)
  C5 = c(4,7,38)
  C6 = c(26,31,35,39,40)
  C7 = c(5,8,9,10,12,15,30)
  C8 = c(0,2,3,13,17,27,37)
  C9 = c(1)
  C10 = c(16)
  C11 = c(36)
  current.cluster.ids <- c(C1,C2,C3,C4,C5,C6,C7,C8,C9,C10,C11)
  new.cluster.ids <- c(rep("Endothelial",length(C1)),
                       rep("Alveolar",length(C2)),
                       rep("Epithelial",length(C3)),
                       rep("Fibroblast",length(C4)),
                       rep("B",length(C5)),
                       rep("Plasma",length(C6)),
                       rep("Myeloid",length(C7)),
                       rep("T",length(C8)),
                       rep("NK",length(C9)),
                       rep("MAST",length(C10)),
                       rep("Oligo",length(C11))
                       
  )
  pbmc@meta.data$celltype1 <- plyr::mapvalues(x = as.integer(as.character(pbmc@meta.data$seurat_clusters)), 
                                             from = current.cluster.ids, 
                                             to = new.cluster.ids)
  return(pbmc)
}

sce <- cluster_anno(sce)
DimPlot(sce,group.by = 'celltype1',label = T,label.size = 5) + NoLegend()
saveRDS(sce,'luad_metastases_anno.rds')

#======================================== Alveolar recluster by transfer
ref <- readRDS('../re_analysis/Epithelial_recluster.Rdata')
ref <- RunUMAP(ref, 
               reduction = "pca", 
               metric = "euclidean",#euclidean/manhattan
               n.neighbors = 20,
               n.epochs=200,
               return.model = TRUE,
               negative.sample.rate = 15L,
               dims = 1:20)
ref <- SCTransform(ref, verbose = FALSE,ncells = 20000,return.only.var.genes = F)
DimPlot(ref,group.by = 'celltype1')
query <- readRDS('luad_metastases_anno.rds')
query <- subset(query,celltype=='Epithelial')
query <- FindVariableFeatures(query, selection.method = "vst", nfeatures = 3000,assay = 'RNA')
query <- ScaleData(query, features = rownames(query))
query <- RunPCA(query, npcs = 30, verbose = FALSE)
query <- RunUMAP(query, 
                 reduction = "pca", 
                 metric = "euclidean",#euclidean/manhattan
                 n.neighbors = 20,
                 n.epochs=200,
                 negative.sample.rate = 15L,
                 dims = 1:20)
query <- SCTransform(query, verbose = FALSE,ncells = 20000,return.only.var.genes = F)
anchors <- FindTransferAnchors(reference = ref,
                               query = query,
                               normalization.method = "SCT",
                               reference.reduction = "pca",
                               dims = 1:20)
query <- MapQuery(anchorset = anchors,
                 query = query,
                 reference = ref,
                 refdata = list(predict_type='celltype1'),
                 reference.reduction = "pca", 
                 reduction.model = "umap")
DefaultAssay(query) <- 'RNA'
query[['SCT']] <- NULL
saveRDS(query,'luad_metastases_epc_transfer.rds')
DimPlot(
  object = query,
  group.by = "predicted.predict_type",  
  reduction = "ref.umap")

