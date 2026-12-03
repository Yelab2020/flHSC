library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)
library(tidyr)
library(tibble)
library(fgsea)
library(DoubletFinder)
setwd('/work/wx/HSC_zjk/')

.cluster_cols <- c(
  "#DC050C", "#FB8072", "#1965B0", "#7BAFDE", "#882E72",
  "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
  "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D",
  "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999",
  "#aa8282", "#d4b7b7", "#8600bf", "#ba5ce3", "#808000",
  "#aeae5c", "#1e90ff", "#00bfff", "#56ff0d", "#ffff00")

DotPlot(WholeTissueHarmony_Anno,group.by = 'DefineTypes',
        features = c('Afp','Alcam','Lyve1','Itga2b','Pf4','Alad','Hbb-bt',
                     'Hbb-bs','Nr3c1','Car1','Adgre1','Csf1r','Elane',
                     'Spi1','Pax5','Il7r','Mpo','Flt3','Hoxa9','Hlf','Adgrl4','Meis1'),cols = 'RdYlBu')+
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1))
CellLineage <- list(
  Hepatoblast =  c('Afp'), ##Mc38
  Stromal =  c('Alcam'),
  Endo =  c('Lyve1'),
  Megakaryocyte= c('Itga2b','Pf4'),
  `MegE progenitor`=c('Nr3c1','Car1'),
  Erythroid = c('Alad','Hbb-bt','Hbb-bs'),
  Basophil = c('Ms4a2','Cpa3','Prg2'),
  HSC=c('Hlf','Adgrl4','Meis1'),
  B=c('Cd79a','Ms4a1','Ighd','Bank1'),
  Macrophage=c('Adgre1','Csf1r'),
  Neu=c('Wfdc17','Pla2g7','Il1b')
  )

folder <- list.dirs('/work/wx/HSC_zjk/scRNA/Data',recursive = FALSE)
file <- sapply(strsplit(folder,'/'),function(x){x[7]})
fetalLiverSc_list <- purrr::map2(.x = folder,.y = file,function(.x,.y){
  sc <- CreateSeuratObject(counts = Read10X(data.dir = paste0(.x,'/outs/filtered_feature_bc_matrix')),
                        assay = "RNA",project = .y,min.cells = 3, min.features = 200,)
  return(sc)
})
names(fetalLiverSc_list) <- file
dir.create('/work/wx/HSC_zjk/scRNA/Fig')
setwd('/work/wx/HSC_zjk/scRNA/Fig/')
fetalLiverSc_list <- lapply(fetalLiverSc_list,function(sub){
  set.seed(123)
  sub <- NormalizeData(sub)
  sub <- FindVariableFeatures(object =sub , mean.function = ExpMean, 
                              dispersion.function = LogVMR)
  sub <- ScaleData(object = sub )
  sub <- RunPCA(object = sub ,  npcs = 50, verbose = FALSE)
  sub <- FindNeighbors(object = sub ,reduction = "pca", dims = 1:30)
  sub <- RunUMAP(sub,reduction = "pca", dims = 1:30)
  sub<- FindClusters(sub,resolution =1, algorithm = 1)
  meta_col <- colnames(sub@meta.data)
  ## pK Identification (no ground-truth) ---------------------------------------------------------------------------------------
  sweep.res.list <- paramSweep_v3(sub, PCs = 1:10, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  ## Doublet Proportion Estimate -------------------------------------------------------------------------------------
  annotations <- sub@meta.data$RNA_snn_res.1
  homotypic.prop <- modelHomotypic(annotations)           ## ex: 
  ## Assuming 2.5% doublet formation rate - tailor for your dataset
  nExp_poi <- round(0.05*nrow(sub@meta.data))  
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  ## Run DoubletFinder with varying classification stringencies ----------------------------------------------------------------
  sub <- doubletFinder_v3(sub, PCs = 1:10, pN = 0.25, pK = 0.09,
                          nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  sub <- doubletFinder_v3(sub, PCs = 1:10, pN = 0.25, pK = 0.09, 
                          nExp = nExp_poi.adj, reuse.pANN = 
                            colnames(sub@meta.data)[(ncol(sub@meta.data)-1)], 
                          sct = FALSE)
  colnames(sub@meta.data) <- c(colnames(sub@meta.data)[-ncol(sub@meta.data)],"Doublet")
  meta_col <- c(meta_col, "Doublet")
  sub@meta.data <- sub@meta.data[, meta_col, drop = FALSE]
  #mito estimate -high-mito cells(dead cells)
  mito.genes <- grep(pattern = "^mt-", x = rownames(sub@assays[["RNA"]]), 
                     value = TRUE)
  percent.mito <- Matrix::colSums(sub@assays[["RNA"]][mito.genes, ])/Matrix::colSums(sub@assays[["RNA"]])
  sub@meta.data$percent.mito <- percent.mito
  
  #hemoglobin gene -estimate high-hemoglobin cells(red cells)
  HB.genes <- grep(pattern = "^Hbb-bs", x = rownames(sub@assays[["RNA"]]), 
                   value = TRUE)
  percent.HB <- Matrix::colSums(sub@assays[["RNA"]][HB.genes,])/Matrix::colSums(sub@assays[["RNA"]])
  sub@meta.data$percent.HB <- percent.HB
  
  ##RP genes -estimate high-RP cells(dead cells)
  RP.genes <- grep(pattern = "^Rps|^Rpl", x = rownames(sub@assays[["RNA"]]), 
                   value = TRUE)
  percent.RP <- Matrix::colSums(sub@assays[["RNA"]][RP.genes,])/Matrix::colSums(sub@assays[["RNA"]])
  sub@meta.data$percent.RP <- percent.RP
  # sub@meta.data <- sub@meta.data[,c("orig.ident", "nCount_RNA", 
  #                                   "nFeature_RNA","Doublet","percent.mito", 
  #                                   "percent.HB", "percent.RP")]
  
  #create folders
  folder <- "1.QC"
  if (!file.exists(folder)) { dir.create(folder) }
  file <- names(table(sub$orig.ident))
  #visiualize Doublet
  png(paste("1.QC/",file,"_Doubelt_Distribution.png",sep=""),
      width = 1000,height = 1000,res=250)
  p <- DimPlot(sub,group.by = "Doublet")+NoLegend()
  print(p)
  dev.off()
  
  #co-visiualize contaminated-cells
  pdf(paste("1.QC/",file,"_QC_Mito_HB_RP_nFeature_nCount.pdf",sep=""),
      height = 3,width = 12)
  Mito_Plot <- VlnPlot(object =sub, features = c("percent.mito"),
                       group.by="orig.ident",pt.size = 0, ncol = 1)+
    geom_hline(yintercept = seq(0.05,0.4,by=0.05),linetype="dashed")+
    labs(title = 'Mito.percent')+NoLegend()
  
  HB_Plot <- VlnPlot(sub,features = 'percent.HB',group.by = "orig.ident",
                     pt.size = 0,ncol = 1,y.max = 0.02)+NoLegend()
  RP_Plot <- VlnPlot(sub,features = 'percent.RP',group.by = "orig.ident",
                     pt.size = 0,ncol = 1)+NoLegend()
  nFeature <- VlnPlot(object = sub, features = c("nFeature_RNA"),
                      group.by= "orig.ident",pt.size = 0)+
    geom_hline(yintercept = seq(2000,6000,by=1000),linetype="dashed",color="black")+NoLegend()
  
  nCount <- VlnPlot(object = sub, features = "nCount_RNA", 
                    group.by=  "orig.ident",pt.size = 0)+
    geom_hline(yintercept = seq(10000,50000,by=5000),linetype="dashed",color="black")+NoLegend()
  
  
  cowplot::plot_grid(plotlist = list(Mito_Plot,HB_Plot,RP_Plot,nFeature,nCount),ncol = 5)
  dev.off()
  folder <- "../ProcessedData"
  if (!file.exists(folder)) { dir.create(folder) }
  # save raw data
  readr::write_rds(sub,paste("../ProcessedData/",file,"_Raw.rds.gz",sep=""),
                   compress = 'gz')
  #sub <- readr::read_rds(paste('../ProcessedData/",file,"_Raw.rds.gz',sep=""))
  # 根据实际的数据分布情况确定自己的过滤标准
  sub1 <- subset(x = sub, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 
                   & percent.mito < 0.05 & `Hbb-bs` < 10 )
  sub1 <- subset(sub1,subset = Doublet %in% "Singlet")
  
  # 统计过滤前的样本的细胞数（可视化）
  SubCellsDisA <- data.frame(Class=names(table(sub$orig.ident)),
                             Raw=table(sub$orig.ident) %>% as.numeric())
  SubCellsDisA1 <- data.frame(Class=names(table(sub1$orig.ident)),
                              Fiter=table(sub1$orig.ident) %>% as.numeric())
  SubCellsDisA$Filter <- SubCellsDisA1$Fiter
  SubCellsDisA <- SubCellsDisA %>% tidyr::gather(-Class,key=Group,value = Number)
  pdf(paste("1.QC/",file,"Sample_CellCount.pdf",sep=""),width = 3,height = 4)
  p <- ggplot(data = SubCellsDisA, aes(x =Group, fill= Group,y=Number)) + #log2(as.numeric(CopyNumber)))
    geom_bar(stat = "identity",width = 0.6)+ labs(x = file)+
    
    #scale_fill_manual(values=.cluster_cols)+
    theme(axis.ticks.x=element_blank(), #axis.text.x=element_blank(),
          panel.background = element_blank(),panel.grid=element_blank(),
          strip.background = element_blank(),strip.text = element_text(size=12),
          legend.title=element_blank(), axis.text.y=element_text(color = "black"),
          axis.text.x = element_blank(),
          axis.line = element_line(color="black"),
          legend.text = element_text(size=8))+
    geom_text(stat='identity', aes(label=Number),hjust=0.7,angle=0)
  print(p)
  dev.off()
  set.seed(42)
  #re-cluster
  sub1 <- FindNeighbors(object = sub1 ,reduction = "pca", dims = 1:30)
  sub1 <- FindClusters(sub1, resolution =1, algorithm = 1)
  # }
  
  #确定data的细胞组成  
  for(CellName in names(CellLineage)){
    try(sub1@meta.data[,CellName] <- apply(sub1@assays$RNA@data[rownames
                                                                (sub1@assays$RNA@data) %in% CellLineage[[CellName]],],2,mean), silent=TRUE)
    print(CellName)
    
  }
  
  Types <- colnames(sub1@meta.data)[colnames(sub1@meta.data)%in%names(CellLineage)]
  #可视化降维聚类结果
  p1 <- DimPlot( sub1, reduction = "umap",label=T,group.by = "RNA_snn_res.1",
                 cols = colorRampPalette(.cluster_cols,space="rgb")
                 (length(unique(sub1$RNA_snn_res.1))))+NoLegend()
  
  #可视化降维聚类后的细胞组成
  Fea_p <-FeaturePlot(sub1,reduction = "umap",features =  Types,
                      cols = c("gray","orange","orange","red","red"),combine = FALSE)
  
  #将聚类的结果从数字转化为因子数据
  sub1$RNA_snn_res.1 <- factor(sub1$RNA_snn_res.1,levels = 0:
                                 (length(unique(sub1$RNA_snn_res.1))-1))
  
  #可视化data中各细胞类型的feature(可查看已定义的细胞类型特征是否明显，不明显需重新定义) 
  Vln_p <- VlnPlot(sub1, features= Types,group.by = "RNA_snn_res.1",
                   pt.size = 0,cols=.cluster_cols[1:length(unique(sub1
                                                                  @meta.data$RNA_snn_res.1))],combine = F)
  
  # dev.off()
  #计算每个cluster的各细胞类型占比，并用砖图可视化  
  ClusterSum <- sapply(split(sub1@meta.data[,Types],sub1@meta.data$RNA_snn_res.1),
                       function(x){apply(x,2,mean)}) %>% t %>% data.frame %>%
    dplyr::mutate(Cluster=rownames(.))
  
  ClusterSum$ClusterBelong <- apply(ClusterSum[,1:(ncol(ClusterSum)-1)],1,
                                    function(x)match(max(x),x))
  ClusterSum$ClusterDefine <- apply(ClusterSum,1,function(x)
  {names(x)[as.integer(x[length(x)])]})
  ClusterSum <- ClusterSum[order(ClusterSum$ClusterDefine),]
  ClusterSum.m <- ClusterSum %>% tidyr::gather(key=ThreeTypes,
                                               value=ClusterScore,-c(Cluster,ClusterBelong,ClusterDefine))
  ClusterDefineP  <- ggplot(ClusterSum.m,aes(y=Cluster,x=ThreeTypes))+
    geom_tile(aes(fill=ClusterScore))+
    scale_x_discrete(limit=Types)+
    scale_y_discrete(limit=ClusterSum$Cluster)+
    #coord_fixed(ratio = 2)+
    scale_fill_gradientn(colors = colorRampPalette(c("gray","orange","red"),
                                                   space = "rgb")(20),guide = F)+
    theme(panel.background=element_blank(),
          panel.grid=element_blank(),
          axis.title=element_blank(),
          axis.text.x=element_text(size=8,colour = "black",angle=90,hjust=1,
                                   vjust=0.5),
          axis.text.y=element_text(size=8),
          axis.ticks=element_blank())
  #合并定义好的细胞组成之后可视化的降维图、特征图、细胞类型占比图
  AllP <- list(DimP = p1)
  Pre_l <- length(AllP)
  
  for(i in 1:length(Fea_p)) {
    AllP[[Pre_l+i]] <- Fea_p[[i]] + NoLegend() + NoAxes()
  }
  Pre_l <- length(AllP)
  for(i in 1:length(Vln_p)){
    AllP[[(i+Pre_l)]] <- Vln_p[[i]] + NoLegend()+theme(axis.text.x = 
                                                         element_text(size=7))
  }
  AllP[[(length( AllP)+1)]] <- ClusterDefineP
  
  
  sub1@meta.data$MainTypes <- ClusterSum$ClusterDefine[match(sub1@meta.data
                                                             $RNA_snn_res.1,ClusterSum$Cluster)]
  
  MainType_p <- DimPlot( sub1, reduction = "umap",label=T,group.by = "MainTypes",
                         cols = .cluster_cols)+NoLegend()
  
  AllP[[(length(AllP)+1)]] <- MainType_p
  
  png(paste("1.QC/",file,"_res1_Cluster.png",sep=""),width = 6300,
      height = 1050*ceiling(length(AllP)/6),res=200)
  
  ggp <-  cowplot::plot_grid(plotlist = AllP,ncol = 6)
  print(ggp)
  dev.off()
  #过滤后的数据（已经定义好细胞组成）
  readr::write_rds(sub1,path=paste("../ProcessedData/",file,"_MainTypes.rds.gz",
                                   sep=""),compress = "gz")
  #过滤后定义好的各群细胞拆分后分别保存
  SubTypeObject <- SplitObject(sub1,split.by = "MainTypes")
  lapply(names(SubTypeObject),function(x){
    readr::write_rds(SubTypeObject[[x]],path=paste("../ProcessedData/",
                                                   file,"_",x,".rds.gz",sep=""),
                     compress = "gz")
  })
})
library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)
library(tidyr)
library(tibble)
library(fgsea)
setwd('/work/wx/HSC_zjk/scRNA/Fig/')
file <- list.files('../ProcessedData','MainTypes')
dir <- '../ProcessedData/'
MainType_list <- lapply(file,function(x){
  readRDS(paste0(dir,x))
})
for (i in seq_along(MainType_list)) {
  if ("Megakaryocyte" %in% MainType_list[[i]]$MainTypes) {
    MainType_list[[i]] <- subset(MainType_list[[i]], subset = MainTypes != "Megakaryocyte")
  }
}
sc <- merge(MainType_list[[5]],MainType_list[6:length(MainType_list)],merge.data = T)

set.seed(123)
sc<- NormalizeData(sc)
sc<- FindVariableFeatures(object = sc, mean.function = ExpMean, dispersion.function = LogVMR)
sc<- ScaleData(object =  sc)
sc<- RunPCA(object =  sc,  npcs = 50, verbose = FALSE)
sc<- sc%>% 
  RunHarmony("orig.ident", plot_convergence = TRUE)
harmony_embeddings <- Embeddings(Data, 'harmony')
sc<- sc%>% 
  RunUMAP(reduction = "harmony", dims = 1:30) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30)
sc<- FindClusters(sc, resolution =1, algorithm = 1)
DimPlot(sc,cols = zzm60colors,label = T)
marker <- FindAllMarkers(object = sc,logfc.threshold = 0.25,min.pct = 0.2,only.pos = TRUE)
DotPlot(sc,features = CellLineage,cols = 'RdBu')

###filter contamination----
nFeature <-  sapply(split(sc@meta.data[,"nFeature_RNA"],sc$RNA_snn_res.1),summary)[5,]
nFeatureL <- names(nFeature)[nFeature > 500]

png(paste("../Fig/DefineTypes/Filter_lowFeatures cells.png",sep=""),width = 1000,height = 1000,res=250)
#Idents(sc) <- 'RNA_snn_res.0.2'
FeaturePlot(sc,features = "nFeature_RNA",label=T) + NoLegend()
dev.off()

scF <- subset(sc,subset= RNA_snn_res.1 %in% nFeatureL)

set.seed(48)
scF <- scF%>% 
  RunHarmony("orig.ident", plot_convergence = TRUE)
harmony_embeddings <- Embeddings(scF, 'harmony')
scF <- scF %>% 
  RunUMAP(reduction = "harmony", dims = 1:30) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30)

for(i in c(seq(0.2,1,0.1))){
  scF <- FindClusters(scF, resolution = i, algorithm = 1)
}
scF <- readRDS('../ProcessedData/Embryo_DefineTypes.rds.gz')
png(paste("DefineTypes/Different Resolution.png",sep=""),width = 3500,height = 1700,res = 200)
DiffResolution_Plot <- lapply(seq(0.2,1,0.1),function(i){
  p <- DimPlot(scF,reduction = 'umap',group.by = paste('RNA_snn_res.',i,sep = ''),label = T,cols = .cluster_cols,pt.size = 0.2)+
    labs(title = paste('Resolution = ',i,sep = ''))
  return(p)
})
cowplot::plot_grid(plotlist = DiffResolution_Plot,ncol = 5)
dev.off()

Markers_allRes <- lapply(paste("RNA_snn_res.",seq(0.2,1,0.1),sep=""),function(x){
  Idents(scF)<- x
  FindAllMarkers(object = scF, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.25)
})
names(Markers_allRes) <- paste("RNA_snn_res.",seq(0.2,1,0.1),sep="")
openxlsx::write.xlsx(Markers_allRes,'../ProcessedData/scF_latter4Samples_Markers_allresolution.xlsx') 

Idents(scF)<- 'RNA_snn_res.0.2'
DotPlot(scF,features = c(CellLineage,'Cd3e','Cd3g','Klrk1'),cols = 'RdBu')

Idents(scF)<- 'RNA_snn_res.0.2'
p <- DimPlot(scF,reduction = 'umap',group.by = paste('RNA_snn_res.0.2',sep = ''),label = T,cols = .cluster_cols,pt.size = 0.2)+
  labs(title = paste('Resolution = 0.2',sep = ''))

nFeature <-  sapply(split(scF@meta.data[,"nFeature_RNA"],scF$RNA_snn_res.0.2),summary)[5,]
nFeatureL <- names(nFeature)[nFeature > 500]

ModifyCl <- list(HSC=c(0,1,2),B=c(4),Endo=c(5),Stomal=c(13),Hepatocyte=c(10,12),Neu=c(7),Macrophage=c(9,11),`Erythroid 1`=c(3),`MegE progenitor`=c(6),
                 `Erythroid 2`=c(8))
DefineTypes <- data.frame(RNA_snn_res.0.2 = unlist(ModifyCl),DefineTypes=rep(names(ModifyCl),times=unlist(lapply(ModifyCl,length))))

scF@meta.data$DefineTypes <- DefineTypes$DefineTypes[match(scF$RNA_snn_res.0.2,DefineTypes$RNA_snn_res.0.2)]
table(scF$DefineTypes)
Makers_forDotplot <- c('Cd79a','Ighd','Bank1','Lyve1','Alad','Hbb-bt','Hbb-bs','Afp','Hlf','Adgrl4','Adgre1','Csf1r','Nr3c1','Car1',
                       'Elane','Alcam')
scF$DefineTypes <- factor(scF$DefineTypes,levels = names(table(scF$DefineTypes)))
Idents(scF) <- 'DefineTypes'
p1 <- DotPlot(scF,features =Makers_forDotplot)+theme(axis.text.x = element_text(angle=90,vjust=0.5,hjust=1))+
  scale_color_distiller(palette = "RdBu") + NoLegend()   
ggsave('DefineTypes/Expression_dotplot.pdf',p1,width = 10,height = 8)

p3 <- DimPlot(scF,reduction = "umap",group.by = "DefineTypes",cols=.cluster_cols,split.by = "orig.ident",ncol=2,label=T) + NoLegend()
ggsave('DefineTypes/sample_split_dim.pdf',p3,width = 12,height = 10)

p1 <- DimPlot(scF,reduction = "umap",group.by = "DefineTypes",cols=.cluster_cols)  
p2 <- DimPlot(scF,reduction = "umap",group.by = "orig.ident")    
pp <- cowplot::plot_grid(plotlist = list(p1,p2),rel_widths = c(7,7))
ggsave('DefineTypes/sample_dimplot.pdf',pp,width = 12,height = 5)

Idents(scF) <- 'RNA_snn_res.0.2'
p4 <- DimPlot(scF,reduction = "umap",group.by = "RNA_snn_res.0.2",cols=.cluster_cols)  
ggsave('DefineTypes/res0.2_forDefine_dim.pdf',p4,width = 6,height = 5)

saveRDS(scF,'../ProcessedData/Embryo_DefineTypes.rds.gz',compress = 'gzip')
