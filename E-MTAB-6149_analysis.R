library(Seurat)
library(ggplot2)
library(dplyr)


sce <- readRDS('d6149_raw.rds')
VlnPlot(sce, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) & xlab(NULL)
addmeta <- read.csv('samplesheet.csv')
newmeta <- sce@meta.data
newmeta <- cbind(cells=rownames(newmeta),newmeta)
newmeta <- merge(newmeta,addmeta)
rownames(newmeta) <- newmeta[,2]
newmeta <- newmeta[,c(10:17)]
sce <- AddMetaData(sce,newmeta)
sce <- subset(sce, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 20 & nCount_RNA < 50000)
sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 3000)
sce <- ScaleData(sce, features = rownames(sce))
sce <- RunPCA(object = sce, features = VariableFeatures(object = sce))
sce <- RunUMAP(sce, 
               reduction = "pca", 
               # metric = "manhattan", #euclidean
               #n.neighbors = 20,
               n.epochs=200,
               negative.sample.rate = 15L,
               dims = 1:30)
saveRDS(sce,'d6149_dim.rds')
sce <- FindNeighbors(sce, reduction = "pca", dims = 1:30)
sce <- FindClusters(sce, resolution = 1.4,verbose = FALSE)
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
  C1 = c(6,28,33)
  C2 = c(25,29)
  C3 = c(4,11,22,30,31,34)
  C4 = c(20,26,32)
  C5 = c(3)
  C6 = c(13,35)
  C7 = c(7,12,15,17,18,23)
  C8 = c(0,1,2,5,8,9,10,14,19,24,16)
  C9 = c(21)
  C10 = c(27)
  current.cluster.ids <- c(C1,C2,C3,C4,C5,C6,C7,C8,C9,C10)
  new.cluster.ids <- c(rep("Endothelial",length(C1)),
                       rep("Alveolar",length(C2)),
                       rep("Epithelial",length(C3)),
                       rep("Fibroblast",length(C4)),
                       rep("B",length(C5)),
                       rep("Plasma",length(C6)),
                       rep("Myeloid",length(C7)),
                       rep("T",length(C8)),
                       rep("NK",length(C9)),
                       rep("MAST",length(C10))
                      
  )
  pbmc@meta.data$celltype <- plyr::mapvalues(x = as.integer(as.character(pbmc@meta.data$seurat_clusters)), 
                                             from = current.cluster.ids, 
                                             to = new.cluster.ids)
  return(pbmc)
}

sce <- cluster_anno(sce)
DimPlot(sce,group.by = 'celltype',label = T,label.size = 5) + NoLegend()
saveRDS(sce,'d6149_anno.rds')
