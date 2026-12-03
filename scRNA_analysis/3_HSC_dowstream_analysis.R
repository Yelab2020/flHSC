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
HnMn <- read.csv("/work/wx/Tools/Reference/mouse.human.homology.genes.csv")
HMPathways <- gmtPathways("/work/wx/Tools/GeneList/h.all.v6.1.symbols.gmt")
HMPathways <- lapply(HMPathways,function(x){
  HnMn$mgi_symbol[match(x,HnMn$hgnc_symbol)] %>% unique
})
ROS_gene <- HMPathways$HALLMARK_REACTIVE_OXIGEN_SPECIES_PATHWAY
ROS_gene <- ROS_gene[!is.na(ROS_gene)]
HSC$ROS_score <- apply(HSC@assays$RNA@data[rownames(HSC@assays$RNA@data) %in% ROS_gene,],2,mean)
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
nadph_genera <- c(
  'Nnt','Mthfd2','Mthfd1','Me3','Me2','Me1','Idh2','Idh1','Pgd','G6pd',
  "Aldh1l1", "Aldh1l2", "Mthfd2l","Nadk", "Nadk2"
)
nadph_consum <- c(
  'Gsr','Txnrd1','Txnrd2','Txnrd3','Txndc17',
  'Fasn','Elovl1','Elovl2','Elovl3','Elovl4','Elovl5','Elovl6','Elovl7','Scd1','Scd5','Tecr',
  'Nos1','Nos2','Nos3',
  'Por','Cyp1a1','Cyp2e1','Cyp3a4',
  'Aldh1a1','Aldh3a1','Nqo1','Prdx1','Prdx2','Prdx3','Prdx4','Prdx5','Prdx6',
  'Nox1','Nox2','Nox4'
)
# NADPH in diff hspc subtype
obj_HSC$nadph_consum <- apply(obj_HSC@assays$RNA@data[rownames(obj_HSC@assays$RNA@data) %in% unlist(nadph_consum),],2,mean)
obj_HSC$nadph_genera <- apply(obj_HSC@assays$RNA@data[rownames(obj_HSC@assays$RNA@data) %in% unlist(nadph_genera),],2,mean)
obj_HSC$NADPH <- log2(obj_HSC$nadph_genera + 1) - log2(obj_HSC$nadph_consum + 1)
data <- obj_HSC@meta.data %>%filter(!DefineTypes %in% c('low-feature'))
cluster_order <- data %>%
  dplyr::group_by(DefineTypes) %>%
  dplyr::summarise(median = median(NADPH, na.rm = TRUE)) %>%
  dplyr::arrange(desc(median)) %>% dplyr::select(DefineTypes) %>% unlist()%>% as.character()
data$DefineTypes <- factor(data$DefineTypes,levels = cluster_order)

p <- ggplot(data, aes(x = DefineTypes, y = NADPH, fill = DefineTypes)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = HSC_color) +   # 使用指定的颜色
  labs(x = "Cluster", y = "NADPH score", fill = "DefineTypes",title = 'scRNA HSPC NADPH score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black',angle=90,hjust=1,vjust=0.5),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_NADPH_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)
#nadph consum
cluster_order <- data %>%
  dplyr::group_by(DefineTypes) %>%
  dplyr::summarise(median = median(nadph_consum, na.rm = TRUE)) %>%
  dplyr::arrange(desc(median)) %>% dplyr::select(DefineTypes) %>% unlist()%>% as.character()
data$DefineTypes <- factor(data$DefineTypes,levels = cluster_order)

p <- ggplot(data, aes(x = DefineTypes, y = nadph_consum, fill = DefineTypes)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = HSC_color) +   # 使用指定的颜色
  labs(x = "Cluster", y = "nadph_consum score", fill = "DefineTypes",title = 'scRNA HSPC nadph_consum score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black',angle=90,hjust=1,vjust=0.5),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_nadph_consum_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)
#nadph genera
cluster_order <- data %>%
  dplyr::group_by(DefineTypes) %>%
  dplyr::summarise(median = median(nadph_genera, na.rm = TRUE)) %>%
  dplyr::arrange(desc(median)) %>% dplyr::select(DefineTypes) %>% unlist()%>% as.character()
data$DefineTypes <- factor(data$DefineTypes,levels = cluster_order)

p <- ggplot(data, aes(x = DefineTypes, y = nadph_genera, fill = DefineTypes)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = HSC_color) +   # 使用指定的颜色
  labs(x = "Cluster", y = "nadph_genera score", fill = "DefineTypes",title = 'scRNA HSPC nadph_genera score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black',angle=90,hjust=1,vjust=0.5),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_nadph_genera_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)

#ros
cluster_order <- data %>%
  dplyr::group_by(DefineTypes) %>%
  dplyr::summarise(median = median(ROS_score, na.rm = TRUE)) %>%
  dplyr::arrange(desc(median)) %>% dplyr::select(DefineTypes) %>% unlist()%>% as.character()
data$DefineTypes <- factor(data$DefineTypes,levels = cluster_order)

p <- ggplot(data, aes(x = DefineTypes, y = ROS_score, fill = DefineTypes)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = HSC_color) +   # 使用指定的颜色
  labs(x = "Cluster", y = "ROS score", fill = "DefineTypes",title = 'scRNA ROS score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black',angle=90,hjust=1,vjust=0.5),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_ROS_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)
# LT-HSC
obj_LT_HSC <- subset(obj_HSC,subset = DefineTypes =='HSC')
obj_LT_HSC <- NormalizeData(obj_LT_HSC)
obj_LT_HSC <- FindVariableFeatures(obj_LT_HSC,nfeatures = 2000)
obj_LT_HSC <- ScaleData(obj_LT_HSC)
ElbowPlot(obj_LT_HSC,ndims = 50)
obj_LT_HSC <- RunPCA(obj_LT_HSC, npcs = 30)
obj_LT_HSC <- FindNeighbors(object = obj_LT_HSC ,reduction = "pca", dims = 1:30)
obj_LT_HSC <- RunUMAP(obj_LT_HSC,reduction = "pca", dims = 1:30)
obj_LT_HSC <- FindClusters(obj_LT_HSC,resolution = 0.5, algorithm = 1)
p <- DimPlot(obj_LT_HSC,group.by = 'seurat_clusters',cols = HSC_cluster_color)+
  labs(title = 'LT-HSC clusters')
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_cluster_UMAP.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(3.5,'in')),
       width = 8,height = 6)
FeaturePlot(obj_LT_HSC,features = 'ROS_score',  min.cutoff = 0.2,max.cutoff = 0.5)+
  scale_color_gradientn(
    colors = viridis(100),
    values = scales::rescale(c(0.2,0.4,0.5)))
DotPlot(obj_LT_HSC,features = c(HSC_marker,lym_progenitor,Mye_marker,MegaE_marker,proliferation_marker),
        cols = 'RdBu')+coord_flip()
VlnPlot(obj_LT_HSC,features = c(plot_markers),pt.size = 0)
#================
#LT-HST ROS SCORE
#================
class_col <- setNames(cols_map[1:5],c(0,1,2,3,4))
obj_LT_HSC@meta.data$seurat_clusters <- factor(obj_LT_HSC@meta.data$seurat_clusters,levels = c(1,2,3,0,4))
data <- obj_LT_HSC@meta.data
cluster_order <- data %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::summarise(ROS_median = median(ROS_score, na.rm = TRUE)) %>%
  dplyr::arrange(desc(ROS_median)) %>% dplyr::select(seurat_clusters) %>% unlist()%>% as.character()%>% as.numeric()
data$seurat_clusters <- factor(data$seurat_clusters,levels = cluster_order)
p <- ggplot(data, aes(x = seurat_clusters, y = ROS_score, fill = seurat_clusters)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = class_col) +   # 使用指定的颜色
  labs(x = "Cluster", y = "ROS score", fill = "Cluster",title = 'scRNA LT-HSC ROS score')+
  #stat_compare_means()+
  stat_compare_means(comparisons = list(c('2','3'),c('2','1'),c('2','4'),c('2','0')))+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_cluster_ROS_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(3.5,'in')),
       width = 8,height = 6)
obj_LT_HSC$nadph_consum <- apply(obj_LT_HSC@assays$RNA@data[rownames(obj_LT_HSC@assays$RNA@data) %in% unlist(nadph_consum),],2,mean)
obj_LT_HSC$nadph_genera <- apply(obj_LT_HSC@assays$RNA@data[rownames(obj_LT_HSC@assays$RNA@data) %in% unlist(nadph_genera),],2,mean)
obj_LT_HSC$ROS_level <- ifelse(obj_LT_HSC$seurat_clusters %in% c(1,2,3),'ROS_high','ROS_low')####NADPH level between ROS two group
obj_LT_HSC$NADPH <- log2(obj_LT_HSC$nadph_genera + 1) - log2(obj_LT_HSC$nadph_consum + 1)
saveRDS(obj_LT_HSC,file = 'rds_data/LT_HSC.rds.gz')

data <- obj_LT_HSC@meta.data
cluster_order <- data %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::summarise(ROS_median = median(NADPH, na.rm = TRUE)) %>%
  dplyr::arrange(desc(ROS_median)) %>% dplyr::select(seurat_clusters) %>% unlist()%>% as.character()%>% as.numeric()
data$seurat_clusters <- factor(data$seurat_clusters,levels = cluster_order)

p <- ggplot(data, aes(x = seurat_clusters, y = NADPH, fill = seurat_clusters)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = class_col) +   # 使用指定的颜色
  labs(x = "Cluster", y = "NADPH score", fill = "Cluster",title = 'scRNA LT-HSC NADPH score')+
  stat_compare_means(comparisons = list(c('2','3'),c('2','1'),c('2','0'),c('2','4')))+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_cluster_NADPH_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)

p <- ggplot(data, aes(x = seurat_clusters, y = nadph_consum, fill = seurat_clusters)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = class_col) +   # 使用指定的颜色
  labs(x = "Cluster", y = "NADPH consum score", fill = "Cluster",title = 'scRNA LT-HSC NADPH consum')+
  stat_compare_means(comparisons = list(c('2','3'),c('2','1'),c('2','0'),c('2','4')))+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_cluster_NADPH_consum_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)

p <- ggplot(data, aes(x = seurat_clusters, y = nadph_genera, fill = seurat_clusters)) +
  geom_boxplot(outlier.size = 0, notch = TRUE) + # 创建箱线图，notch 添加中位数凹槽
  scale_fill_manual(values = class_col) +   # 使用指定的颜色
  labs(x = "Cluster", y = "NADPH genera score", fill = "Cluster",title = 'scRNA LT-HSC NADPH genera')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_cluster_NADPH_genera_score.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(2.5,'in')),
       width = 8,height = 6)
#================
# Stemness
#================
library(CytoTRACE2)
obj_LT_HSC <- cytotrace2(obj_LT_HSC, 
                        is_seurat = TRUE, 
                        slot_type = "counts", 
                        parallelize_models = FALSE, parallelize_smoothing = FALSE,
                        species = 'mouse',
                        seed = 123)
saveRDS(obj_LT_HSC,file = 'rds_data/LT_HSC.rds.gz')
data <- obj_LT_HSC@meta.data
cluster_order <- data %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::summarise(ROS_median = median(CytoTRACE2_Relative, na.rm = TRUE)) %>%
  dplyr::arrange(desc(ROS_median)) %>% dplyr::select(seurat_clusters) %>% unlist()%>% as.character()%>% as.numeric()
data$seurat_clusters <- factor(data$seurat_clusters,levels = cluster_order)
class_col <- setNames(cols_map[1:5],c(0,1,2,3,4))
p <- ggplot(data, aes(x = seurat_clusters, y = CytoTRACE2_Relative, fill = seurat_clusters)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=seurat_clusters))+
  scale_color_manual(values = class_col) +   # 使用指定的颜色
  scale_fill_manual(values = class_col) +   # 使用指定的颜色
  stat_compare_means(comparisons = list(c('2','3'),c('2','1'),c('2','0'),c('2','4')))+
  labs(x = "Cluster", y = "Stemness score", fill = "Cluster",title='scRNA HSC stemness score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_cluster_stemness.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(3,'in')),
       width = 8,height = 6)
# HSPC stemness
obj_HSC <- readRDS('rds_data/HSC_processed.rds.gz')
obj_HSC <- cytotrace2(obj_HSC, 
                         is_seurat = TRUE, 
                         slot_type = "counts", 
                         parallelize_models = FALSE, parallelize_smoothing = FALSE,
                         species = 'mouse',
                         seed = 123)
saveRDS(obj_HSC,file = 'rds_data/HSC_processed.rds.gz')

data <- obj_HSC@meta.data %>%filter(!DefineTypes %in% c('low-feature'))
cluster_order <- data %>% 
  dplyr::group_by(DefineTypes) %>%
  dplyr::summarise(ROS_median = median(CytoTRACE2_Relative, na.rm = TRUE)) %>%
  dplyr::arrange(desc(ROS_median)) %>% dplyr::select(DefineTypes) %>% unlist()%>% as.character()
data$DefineTypes <- factor(data$DefineTypes,levels = cluster_order)
p <- ggplot(data, aes(x = DefineTypes, y = CytoTRACE2_Relative, fill = DefineTypes)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=DefineTypes))+
  scale_color_manual(values = HSC_color) +   # 使用指定的颜色
  scale_fill_manual(values = HSC_color) +   # 使用指定的颜色
  #stat_compare_means(comparisons = list(c('2','3'),c('2','1'),c('2','0'),c('2','4')))+
  labs(x = "Cluster", y = "Stemness score", fill = "Cluster",title='scRNA HSC stemness score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(angle=90,hjust=1,vjust=0.5,size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/HSPC_DefineTypes_stemness.pdf',
       egg::set_panel_size(p,width = unit(3.5,'in'),height = unit(3,'in')),
       width = 8,height = 6)
#====================================================================
#================================
# Group by ROS LEVEL
#================================
# UMAP
DimPlot(obj_LT_HSC,group.by = 'ROS_level',cols = color_ROS)
# marker gene dot,Violin
markers_HSC <- FindAllMarkers(obj_LT_HSC,group.by = 'ROS_level',only.pos = TRUE,min.pct = 0.25,logfc.threshold = 0.25)
markers_HSC %>% write.csv('HSC_define/scRNA_plot/LT_HSC_ROSlevel_markers.csv',quote = F,row.names = F)
marker_plot <- markers_HSC %>% slice_head(n=30,by = 'cluster')
p <- DotPlot(obj_LT_HSC,features = unique(c(marker_plot$gene)),cols = 'RdBu',group.by = 'ROS_level')+
  labs(title = 'LT-HSC cluster marker gene')+
  theme(axis.text.x = element_text(angle = 90,hjust=1,vjust = 0.5))
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_markergene_dotplot.pdf',
       egg::set_panel_size(p,width = unit(8,'in'),height = unit(2.5,'in')),
       width = 12,height = 6)
p <- VlnPlot(obj_LT_HSC,features = unique(c(marker_plot$gene)),group.by = 'ROS_level',pt.size = 0)
pdf(file = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_markergene_Vlnplot.pdf', width = 10,height = 40)
print(p)
dev.off()

#================================boxplot score
data <- obj_LT_HSC@meta.data
data$ROS_level <- factor(data$ROS_level,levels = c('ROS_low','ROS_high'))
color_ROS <- setNames(c("#1965B0","#DC050C" ),c('ROS_low','ROS_high'))
#ROS score
p <- ggplot(data, aes(x = ROS_level, y = ROS_score, fill = ROS_level)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=ROS_level))+
  scale_color_manual(values = color_ROS) +   # 使用指定的颜色
  scale_fill_manual(values = color_ROS) +   # 使用指定的颜色
  stat_compare_means(comparisons = list(c('ROS_low','ROS_high')))+
  labs(x = "Cluster", y = "ROS score", fill = "Group",title='scRNA HSC ROS score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_ROS_score.pdf',
       egg::set_panel_size(p,width = unit(2,'in'),height = unit(2.8,'in')),
       width = 8,height = 6)
#Stemness score
p <- ggplot(data, aes(x = ROS_level, y = CytoTRACE2_Relative, fill = ROS_level)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=ROS_level))+
  scale_color_manual(values = color_ROS) +   # 使用指定的颜色
  scale_fill_manual(values = color_ROS) +   # 使用指定的颜色
  stat_compare_means(comparisons = list(c('ROS_low','ROS_high')))+
  labs(x = "Cluster", y = "Stemness score", fill = "Group",title='scRNA HSC stemness score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_Stemness_score.pdf',
       egg::set_panel_size(p,width = unit(2,'in'),height = unit(2.8,'in')),
       width = 8,height = 6)
#NADPH score
p <- ggplot(data, aes(x = ROS_level, y = NADPH, fill = ROS_level)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=ROS_level))+
  scale_color_manual(values = color_ROS) +   # 使用指定的颜色
  scale_fill_manual(values = color_ROS) +   # 使用指定的颜色
  stat_compare_means(comparisons = list(c('ROS_low','ROS_high')))+
  labs(x = "Cluster", y = "NADPH score", fill = "Group",title='scRNA HSC NADPH score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_NADPH_score.pdf',
       egg::set_panel_size(p,width = unit(2,'in'),height = unit(2.8,'in')),
       width = 8,height = 6)
#NADPH genera
p <- ggplot(data, aes(x = ROS_level, y = nadph_genera, fill = ROS_level)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=ROS_level))+
  scale_color_manual(values = color_ROS) +   # 使用指定的颜色
  scale_fill_manual(values = color_ROS) +   # 使用指定的颜色
  stat_compare_means(comparisons = list(c('ROS_low','ROS_high')))+
  labs(x = "Cluster", y = "nadph_genera score", fill = "Group",title='scRNA HSC nadph_genera score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_NADPH_genera_score.pdf',
       egg::set_panel_size(p,width = unit(2,'in'),height = unit(2.8,'in')),
       width = 8,height = 6)
#NADPH consump
p <- ggplot(data, aes(x = ROS_level, y = nadph_consum, fill = ROS_level)) +
  geom_boxplot(outlier.size = 0, notch = TRUE,alpha=0.8) + # 创建箱线图，notch 添加中位数凹槽
  geom_jitter(alpha=1,size = 0.5,width = 0.1,aes(color=ROS_level))+
  scale_color_manual(values = color_ROS) +   # 使用指定的颜色
  scale_fill_manual(values = color_ROS) +   # 使用指定的颜色
  stat_compare_means(comparisons = list(c('ROS_low','ROS_high')))+
  labs(x = "Cluster", y = "nadph_consum score", fill = "Group",title='scRNA HSC nadph_consum score')+
  theme_classic()+theme(axis.title = element_text(size = 14,color = 'black'),plot.title = element_text(size = 16,color = 'black'),
                        axis.text.x = element_text(size = 14,color = 'black'),
                        axis.text.y = element_text(size = 14,color = 'black'))+
  guides(fill=guide_legend(override.aes = list(size=0.75)))+NoLegend()
p
ggsave(filename = 'HSC_define/scRNA_plot/LT-HSC_ROSlevel_NADPH_consum_score.pdf',
       egg::set_panel_size(p,width = unit(2,'in'),height = unit(2.8,'in')),
       width = 8,height = 6)
