library(Seurat)
library(harmony)
library(viridis)
library(RColorBrewer)
library(ggplot2)
library(magrittr)
library(dplyr)
library(tidyr)
library(fgsea)
library(ggpubr)
.cluster_cols <- c(
  "#DC050C", "#FB8072", "#1965B0", "#7BAFDE", "#882E72",
  "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
  "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D",
  "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999",
  "#aa8282", "#d4b7b7", "#8600bf", "#ba5ce3", "#808000",
  "#aeae5c", "#1e90ff", "#00bfff", "#56ff0d", "#ffff00")

setwd('/work/wx/HSC_zjk/scRNA/')
sc <- readRDS('ProcessedData/Embryo_DefineTypes.rds.gz')
table(sc$DefineTypes)
HSC <- subset(sc,DefineTypes=='HSC')

set.seed(48)
HSC <- HSC%>% 
  RunHarmony("orig.ident", plot_convergence = TRUE)
harmony_embeddings <- Embeddings(HSC, 'harmony')
HSC <- HSC %>% 
  RunUMAP(reduction = "harmony", dims = 1:30) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30)
HSC <- FindClusters(HSC, resolution = 0.2, algorithm = 1)
DimPlot(HSC,cols = .cluster_cols)
saveRDS(HSC,'ProcessedData/HSC_processed.rds.gz',compress = 'gzip')
library(Seurat)
library(tidyverse)
cols_map <- c(
  "#DC050C", "#FB8072", "#1965B0", "#7BAFDE", "#882E72",
  "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
  "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D",
  "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999",
  "#aa8282", "#d4b7b7", "#8600bf", "#ba5ce3", "#808000",
  "#aeae5c", "#1e90ff", "#00bfff", "#56ff0d", "#ffff00")

obj_HSC <- readRDS("rds_data/HSC_processed.rds.gz")
obj_HSC <- FindClusters(obj_HSC,resolution = 0.3, algorithm = 1)
markers <- FindAllMarkers(obj_HSC,group.by = 'seurat_clusters',only.pos = TRUE,min.pct = 0.25,logfc.threshold = 0.25)
markers %>% write.csv('HSC_define/scRNA_plot/HSPC_cluster_markers.csv',quote = F,row.names = F)
dat <- obj_HSC@meta.data 
dat %>% ggplot(aes(x=seurat_clusters,y=percent.RP))+geom_boxplot()+theme_classic()
dat %>% ggplot(aes(x=seurat_clusters,y=percent.mito))+geom_boxplot()+theme_classic()
DimPlot(obj_HSC,cols = cols_map)
genes <- markers %>% filter(cluster==4) %>% head(n=50) %>% dplyr::select(gene) %>% unlist() %>% as.character()
DotPlot(obj_HSC,features = c(genes),cols = 'RdBu')+coord_flip()
#HSC,MPP,Ery,Epi,Proliferation markers
# liuF_marker <- c('Afp','Alcam','Lyve1','Itga2b','Pf4','Alad','Hbb-bt','Hbb-bs',
#                  'Nr3c1','Car1','Adgre1','Csf1r','Elane','Spi1','Pax5','Il7r','Mpo','Flt3','Hoxa9')
DotPlot(obj_HSC,features = c(liuF_marker),cols = 'RdBu')+coord_flip()
HSC_marker <- c(
  'Cd34','Cd48','Meis1',
  'Hlf','Ly6a','Hoxa9','Kit',
  'Adgrl4','Mecom','Mycn','Myb'
)
lym_progenitor <- c('Ccr9','Ppp3ca',
                    'Il7r','Flt3',
                    'Tcf7','Id2','Tox','Trbc1','Trbc2','Itga4',
                    'Ighm','Mzb1')
Mye_marker <- c('Mpo','Irf8','Spi1')
Ery_marker <- c('Alad')
MegaE_marker <- c('Nr3c1','Car1',#MegaE progenitor
                  'Itga2b','Pf4'#Megakaryocytes
)
proliferation_marker <- c('Mki67','Top2a')
Endo_marker <- c('Lyve1','Pecam1','Cdh5')
p <- DotPlot(obj_HSC,features = c(proliferation_marker,HSC_marker,lym_progenitor,Mye_marker,MegaE_marker),
             cols = 'RdBu')+theme(axis.text.x = element_text(angle = 90,hjust=1,vjust=0.5))#+coord_flip()
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_cluster_marker_dotplot.pdf',
       egg::set_panel_size(p,width = unit(6,'in'),height = unit(2.5,'in')),
       width = 10,height = 6)
# save
cluster2type <- setNames(
  c('MPP','MPP','Proliferative MPP','HSC','Lymphoid progenitor','Lymphoid progenitor','Myeloid progenitor','Megakaryocyte','Lymphoid progenitor','low-feature'),
  c(0:9))
obj_HSC@meta.data$DefineTypes <- cluster2type[obj_HSC@meta.data$seurat_clusters]%>% as.character()
obj_HSC@meta.data$DefineTypes <- factor(obj_HSC@meta.data$DefineTypes,levels = unique(as.character(cluster2type)))
saveRDS(obj_HSC,file = 'rds_data/HSC_processed.rds.gz')
# plot according to definetypes
p <- DotPlot(obj_HSC,features = c(proliferation_marker,HSC_marker,lym_progenitor,Mye_marker,MegaE_marker),
             group.by = 'DefineTypes',cols = 'RdBu')+theme(axis.text.x = element_text(angle = 90,hjust=1,vjust=0.5)) #+coord_flip()
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_marker_dotplot.pdf',
       egg::set_panel_size(p,width = unit(5.5,'in'),height = unit(2.5,'in')),
       width = 10,height = 6)
# marker genes
markers <- FindAllMarkers(obj_HSC,group.by = 'DefineTypes',only.pos = TRUE,min.pct = 0.25,logfc.threshold = 0.25)
markers %>% write.csv('HSC_define/scRNA_plot/HSPC_markers.csv',quote = F,row.names = F)
# UMAP plot
HSC_color <- setNames(cols_map[1:7],unique(obj_HSC@meta.data$DefineTypes))
p <- DimPlot(obj_HSC,group.by = 'DefineTypes',cols = HSC_color)
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_UMAP.pdf',
       egg::set_panel_size(p,width = unit(4,'in'),height = unit(4,'in')),
       width = 8,height = 6)
cluster_color <- setNames(cols_map[1:10],c(0:9))
p <- DimPlot(obj_HSC,group.by = 'seurat_clusters',cols = cluster_color)
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_cluster_UMAP.pdf',
       egg::set_panel_size(p,width = unit(4,'in'),height = unit(4,'in')),
       width = 8,height = 6)

p <- DotPlot(obj_HSC,features = c(proliferation_marker,HSC_marker,lym_progenitor,Mye_marker,MegaE_marker),
             cols = 'RdBu',group.by = 'DefineTypes')+#coord_flip()+
      theme(axis.text.x = element_text(angle=90,hjust=1,vjust = 0.5))
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_marker_dotplot.pdf',
       egg::set_panel_size(p,width = unit(5,'in'),height = unit(2.5,'in')),
       width = 10,height = 6)
plot_markers <- c('Alad','Lyve1','Cdh5','Cd48','Mki67','Top2a','Flt3',
                  'Mecom','Mycn','Hlf','Kit','Hoxa9','Myb','Adgrl4')
p2 <- VlnPlot(obj_HSC,features = c(plot_markers),pt.size = 0,
        group.by = 'DefineTypes')
pdf(file = 'HSC_define/scRNA_plot/HSPC_DefineTypes_marker_Vlnplot.pdf',
    width=10,height = 14)
print(p2)
dev.off()
# return define types to embryo file
obj_FL <- readRDS('rds_data/Embryo_DefineTypes.rds.gz')
ID2type <- setNames(obj_HSC@meta.data$DefineTypes,rownames(obj_HSC@meta.data))
obj_FL@meta.data$DefineTypes <- as.character(obj_FL@meta.data$DefineTypes)
obj_FL@meta.data[names(ID2type),'DefineTypes'] <- ID2type[rownames(obj_FL@meta.data[names(ID2type),])]%>%as.character()
saveRDS(obj_FL,file = 'rds_data/Embryo_DefineTypes.rds.gz')
