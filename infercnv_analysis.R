library(dplyr)
library(Seurat)
library(ggplot2)
library(infercnv)

#====================== split malignant and plot
estimateCNV <- function(obs, ref){
  cnv_obs <- colMeans((obs-1)^2)
  cnv_ref <- colMeans((ref-1)^2) 
  cell_top <- names(sort(cnv_obs, decreasing=T))[1:length(cnv_obs)*0.05]
  cnv_top <- rowMeans(obs[, cell_top])
  cor_obs <- apply(obs, 2, function(x)cor(x, cnv_top))
  cor_ref <- apply(ref, 2, function(x)cor(x, cnv_top))
  cnv <- data.frame(score=c(cnv_obs, cnv_ref), 
                    cor=c(cor_obs, cor_ref), 
                    barcode=c(colnames(obs), 
                              colnames(ref)))
  cnv$type <- 'Other'
  score_threshold <- quantile(cnv$score, probs = 0.6)
  cor_threshold <- quantile(cnv$cor, probs = 0.6,na.rm = T)
  cnv$type[cnv$score>score_threshold & cnv$cor>cor_threshold] <- 'malignant'
  cnv$type[cnv$score<score_threshold & cnv$cor<cor_threshold] <- 'non-malignant'
  cnv$type <- gsub('Other','malignant',cnv$type)
  return(cnv)
}
sce <- readRDS('celltype4_p25.rds')
metas <- sce@meta.data
malignant <- list()
samples <- list.dirs(path = './',full.names = F,recursive = F)
for(s in samples){
  infile <- paste(s,'run.final.infercnv_obj',sep = '/')
  df <- readRDS(infile)
  df <- df@expr.data
  obs_cells <- intersect(colnames(df),rownames(metas[!metas$celltype %in% c('MAST','Plasma'),]))
  obs <- as.data.frame(df[,obs_cells])
  ref_cells <- intersect(colnames(df),rownames(metas[metas$celltype %in% c('MAST','Plasma'),]))
  ref <- as.data.frame(df[,ref_cells])
  aa2 <- estimateCNV(obs, ref)
  malignant[[s]] <- aa2
}
cell_predict <- Reduce(rbind,malignant)
colnames(cell_predict)[4] <- 'infercnv_predict'
addmetas <- cell_predict[,'infercnv_predict',drop=F]
sce <- AddMetaData(sce,addmetas)
anno.df <- sce@meta.data[,c('celltype','infercnv_predict')]
anno.df <- anno.df %>%
  mutate(group = case_when(
    (celltype %in% c("MAST", "Plasma") & infercnv_predict == "non-malignant") ~ "ref",
    (celltype != "MAST" & celltype != "Plasma" & infercnv_predict == "non-malignant") ~ "Non-mal.epi",
    (celltype != "MAST" & celltype != "Plasma" & infercnv_predict == "malignant") ~ "Mal.epi",
    TRUE ~ NA_character_ 
  ))
anno.df <- na.omit(anno.df)
write.csv(anno.df,'for_pheatmap_malignant.csv',quote = F)
exprlist <- list()
for(s in samples){
  infile <- paste(s,'run.final.infercnv_obj',sep = '/')
  df <- readRDS(infile)
  df1 <- df@expr.data
  df1 <- df1[,intersect(colnames(df1),rownames(anno.df))]
  df1 <- cbind(symbol=rownames(df1),df1)
  exprlist[[s]] <- as.data.frame(df1)
}
expr <- Reduce(merge,exprlist)
gene_pos <- read.table('D:/self/database/infercnv/gencode_v38_gene_pos.txt',header = F,row.names = 1)
colnames(gene_pos) <- c("chr","start","stop")
gene_pos <- gene_pos[expr$symbol,]
save(expr,file = 'pheatmap1_expr.rda')
save(gene_pos,file = 'pheatmap1_gene_pos.rda')

#================================== infercnv_predict pheatmap plot
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(stringr)

# load('pheatmap1_expr.rda')
# load('pheatmap1_gene_pos.rda')
rownames(expr) <- expr[,1]
expr$symbol <- NULL
gene_names <- rownames(expr)
expr <- as.data.frame(apply(expr, 2, as.numeric))
rownames(expr) <- gene_names
anno.df <- read.csv('for_pheatmap_malignant.csv',row.names=1)
# anno.df <- anno.df[anno.df$celltype!='Plasma',] #为了减少细胞量，这里只选择了MAST作为ref展示
anno.df$group <- gsub('Mal. epi','Mal.epi',anno.df$group)
anno.df$group <- gsub('Non-mal. epi','Non-mal.epi',anno.df$group)
anno.df <- anno.df %>% 
  mutate(group=fct_relevel(group,c("ref","Non-mal.epi","Mal.epi"))) %>% 
  arrange(group)
gene_pos <- gene_pos %>%
  mutate(chr_num = as.numeric(str_extract(chr, "\\d+"))) %>%  
  arrange(chr_num, start) %>%
  select(-chr_num)
expr <- expr[rownames(gene_pos),rownames(anno.df)]
expr <- t(expr)
expr[expr > 0.9 & expr < 1.1] <- 1
row_anno <- rowAnnotation(
  group = anno.df$group,
  col = list(group = c("ref"="#B3E2CD",
                       "Non-mal.epi"="#CBD5E8",
                       "Mal.epi"="#FDCDAC")))
ht <- Heatmap(expr,
              col = colorRamp2(c(0.8,1,1.2), c("#377EB8","#F0F0F0","#E41A1C")), 
              cluster_rows = F,
              cluster_columns = F,
              name = "cnv score",
              border = T,
              na_col = "white",
              column_split = factor(gene_pos$chr, paste("chr",1:22,sep = "")),
              column_title_rot = 90,
              column_gap = unit(1.5, "mm"),
              row_split = factor(anno.df$group,unique(anno.df$group)),
              row_title_rot = 0,
              use_raster = T,
              heatmap_legend_param = list(
                title_gp = gpar(fontsize = 12),
                labels_gp = gpar(fontsize = 12)),
              left_annotation = row_anno,
              show_row_dend = F,
              show_column_names = F,
              show_row_names = F)
pdf("Heatmap_1.pdf", width = 7.27, height = 4.29)  
draw(ht)
dev.off()
