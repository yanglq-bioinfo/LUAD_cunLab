library(Seurat)
library(ggplot2)
library(dplyr)


sce <- readRDS('luad_Normal2IA_dim.rds')
sce <- RunUMAP(sce, 
               reduction = "pca", 
               metric = "manhattan", #euclidean
               #n.neighbors = 20,
               n.epochs=200,
               negative.sample.rate = 15L,
               dims = 1:30)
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
  C1 = c(19,23)
  C2 = c(10,13,18,30)
  C3 = c(24,28)
  C4 = c(21)
  C5 = c(5,31)
  C6 = c(20,33)
  C7 = c(6,7,9,15,16,17,22,26,27,32,34,35,36)
  C8 = c(0,2,3,4,8,12,14,29)
  C9 = c(1,25)
  C10 = c(11,37)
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
saveRDS(sce,'luad_Normal2IA_anno.rds')

DefaultAssay(sce)<-"RNA"
pp2 <- DotPlot(sce, features = unique(markers),group.by = "celltype") + theme_bw(base_size = 13) + #coord_flip() + 
  theme(panel.grid = element_blank(),  
        axis.text.x=element_text(angle=90,hjust = 0.5,vjust=1)) + #angle=90,
  scale_color_gradientn(values = seq(0,1,0.2),
                        colours = c('#330066','#336699','#66CC66','#FFCC33')) + 
  labs(x=NULL,y=NULL) 
DefaultAssay(sce)<-"integrated"
ggsave("marker.pdf", plot = pp2, width = 12, height = 9)

