# 2-level cell type annotation with UCell module score of Azimuth++ gene sets
# for the four core healthy data sets
# with manual adjustments 

# create folder "1A_SeuObj" & "1A_preIntAnnot_noBatchEff_UCell"


rm(list = ls())
library(data.table)
library(Matrix)
library(ggplot2)
library(patchwork)
library(grid)
library(gridExtra)
library(RColorBrewer)
library(Seurat)
library(clustree)
library(pheatmap)
library(clusterProfiler)

source("scripts/helper.R")

# load protein coding genes
codingPath = "inputs/ensembl108hg_geneInfo.txt"
coding_map <- fread(codingPath)
protein_coding <- coding_map[biotype == "protein_coding"]$geneName

# Preparation for the loops ----
# Preparing Marker Lists
azimuth <- read.csv("inputs/L1AutoAnnotMarkers.csv",header = TRUE)
l1_marker_list <- NULL
for(i in 1:dim(azimuth)[1]){
  ele <- as.vector(strsplit(azimuth[i,2], ",")[[1]])
  # remove mito and ribosomal genes
  if(length(grep("^RPL",ele))>0)
    ele <- ele[-grep("^RPL",ele)]
  if(length(grep("^RPS",ele))>0)
    ele <- ele[-grep("^RPS",ele)]
  if(length(grep("^MT-",ele))>0)
    ele <- ele[-grep("^MT-",ele)]
  # remove non-coding genes 
  ele = ele[ele %in% protein_coding]
  
  if(is.null(l1_marker_list))
    l1_marker_list <- list(unique(ele))
  else
    l1_marker_list <- append(l1_marker_list, list(unique(ele)))
}
names(l1_marker_list) <- azimuth$Label

# obtain marker gene lists 
azimuth <- read.csv("inputs/L2AutoAnnotMarkers.csv",header = TRUE)
l2_marker_list <- NULL
for(i in 1:dim(azimuth)[1]){
  ele <- as.vector(strsplit(azimuth[i,2], ",")[[1]])
  # remove mito and ribosomal genes
  if(length(grep("^RPL",ele))>0)
    ele <- ele[-grep("^RPL",ele)]
  if(length(grep("^RPS",ele))>0)
    ele <- ele[-grep("^RPS",ele)]
  if(length(grep("^MT-",ele))>0)
    ele <- ele[-grep("^MT-",ele)]
  # remove non-coding genes 
  ele = ele[ele %in% protein_coding]
  
  if(is.null(l2_marker_list))
    l2_marker_list <- list(unique(ele))
  else
    l2_marker_list <- append(l2_marker_list, list(unique(ele)))
}
names(l2_marker_list) <- azimuth$Label
l2_comp_gene_list <- list(HSPC = l2_marker_list[1:9], LyB = l2_marker_list[10:14],
                          LyT = l2_marker_list[15:28], MegaEry = l2_marker_list[29:31],
                          Mye = l2_marker_list[32:40])
names(l2_comp_gene_list) <- c("HSPC", "LyB-Other", "LyT-NK", "MegaEry", "Mye")

# bubble plot features for each compartment
bpfList = list(
  l1_bpf = c("CD34","CRHBP","GP9","APOC1","C1QTNF4","DNTT","IGLL1","CD19","MS4A1",
             "CD3E","CD3D","CD4","CD8A","GNLY","PRDX2","RHCE","PBX1","GATA2","TSPO2",
             "PPBP","ITGAM","CLEC10A","CD14","FCGR3A"),
  "HSPC" = c("ACY3","PRSS2","SPINK2","HDC","MS4A2","CLC","MPO","ELANE","AZU1","CRHBP","AVP","C1QTNF4",
               "BEX1","NPR3","NPW","APOC1","EPOR","GATA2","GP9","ITGA2B","CLEC1B",
               "CD79A","VPREB1","CD19","IGLL1","DNTT","CYGB"),
  "LyT-NK" = c("CD4","IL7R","FOXP3","CCR7","CRTAM","IFNG","ZNF683","PRSS23","GZMB","CD160",
                 "CD8B","GZMK","CD8A","LEF1","LDB2","TRAV1-2","KLRB1","GNLY","NCAM1","MKI67","RRM2"),
  cd4cd8 = c("MAL","TRAT1","AP3M2","CAMK4","AQP3","RCAN3","IL7R","BCL11B","LEF1","FLT3LG",
             "CD8B","CD8A","GZMK","CD3E","PIK3IP1","CD6","TRAC","SPOCK2"), 
  "LyB-Other" = c("TNFRSF13B","ARHGAP24","CD19","FCER2","IGLV6-57","TNFRSF17",
                    "IGFBP5","CP","BMP3","CFAP73","TCL1A"),
  "MegaEry" = c("CNRIP1","GATA1","CTSE","TSPO2","PPBP"),
  "Mye" = c("AXL","SCT","ITGAM","CD14","FCGR3A","CLEC10A","THBD","CD1C","CD5L","CCL18","IRF7",
              "JCHAIN","ENHO","RNASE2","SCT","SHD"))


# Manual Annot Table
ManualAnnot <- fread("inputs/ManualAnnot_UCell.csv")

# Study, raw files and QC values 
loopTable <- data.table(Study= c("Hay18","Oetjen18","Luecken21a","Luecken21b","Krishnan23"),
                        umiFile = c("inputs/scRNA/Hay18/Hay18.h5",
                                    "inputs/scRNA/Oetjen18/Oetjen18.h5",
                                    "inputs/scRNA/Luecken21/Luecken21a.h5",
                                    "inputs/scRNA/Luecken21/Luecken21b.h5",
                                    "inputs/scRNA/Krishnan23/Krishnan23.h5"),
                        umi_lowlim = c(1.2e3, 1.4e3, 1.75e3, 1.2e3, 1.2e3),
                        umi_uplim  = c(5e3, 15e3, 12.5e3, 5e3, 40e3),
                        gene_dip   = c(0.5e3, 0.5e3, 0.5e3, 0.3e3, 0.5e3),
                        gene_upp   = c(2e3, 2.5e3, 4e3, 3e3, 6e3),
                        mt_perc    = c(15, 10, 15, 10, 15)
)

loopTable <- fread("inputs/QC.csv")
#Looping all the data sets#
#"Krishnan23" shifted to the require integration group



for (iStudy in c("Luecken21a","Luecken21b","Oetjen18","Hay18")){
  # Input dataset ----
  # read input UMIs
  inpUMIs <- Read10X_h5(loopTable[Study == iStudy, umiFile])
  
  # QC ----
  QCvals <- loopTable[Study == iStudy, c(umi_lowlim, umi_uplim, gene_dip, gene_upp, mt_perc)]
  
  oupQCcell <- checkQC(inpUMIs, QCvals = QCvals)
  
  plotpath <- "outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/QC_images/"
  plotQC(oupQCcell, QCvals = QCvals, plotpath = plotpath, StudyName = iStudy, colLib = NULL)
  
  inpUMIs <- applyQC(inpUMIs, oupQCcell, QCvals = QCvals)
  
  # Extract coding genes only 
  inpUMIs_coding<- inpUMIs[rownames(inpUMIs) %in% protein_coding,]
  
  # Seurat Preprocessing ----
  seu <- CreateSeuratObject(inpUMIs_coding, project = iStudy)
  colnames(seu@meta.data)
  seu$pctMT <- 100 * colSums(inpUMIs[grep("^MT-",rownames(inpUMIs)),]) 
  seu$pctMT <- seu$pctMT / seu$nCount_RNA
  
  # Extract coding and non coding genes
  noncoding_counts <- inpUMIs[!rownames(inpUMIs) %in% protein_coding,]
  nc_RNA <- CreateAssayObject(noncoding_counts)
  seu[["ncRNA"]] <- nc_RNA
  
  # AutoAnnotation ---- 
  seu <- SeuLNtoClust (seu, res = 2) # Use Coding genes only  te
  
  # L1 Auto Annotation ----
  seu_l1 <- AutoAnnot_UCell(seu, l1_marker_list)
  
  
  # PLOTTING FOR MANUAL ANNOT
  Idents(seu_l1) <- as.factor(seu_l1$celltype_num)
  p1 <- DotPlot(seu_l1, features = bpfList$l1_bpf)+RotatedAxis() & scale_color_distiller(palette = "RdYlBu")
  ggsave(p1, height = 8, width = 14, filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/checks/",iStudy,"_l1_DotPlot.png"))
  p2 <- DimPlot(seu_l1, group.by = "celltype_num", label = T, raster = F)
  ggsave(p2, height = 12, width = 14, filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/checks/",iStudy,"_l1_DimPlot.png"))
  
  ## Saving l1 info to seu ----
  # save l1 score to seu metadata
  for (i in names(l1_marker_list))
    seu@meta.data[,paste0("l1_score_",i)] <-  seu_l1[[i]][,1]
  
  # appending l1 celltypes to seu
  seu$l1_celltype_auto <- seu_l1$celltype
  seu$l1_celltype_num <- seu_l1$celltype_num
  
  # cluster check
  nClust <- length(unique(seu_l1$celltype_num))
  ggOut <- list()
  for (i in 1:nClust){
    colBef <- i-1
    colAft <- nClust - i
    ggOut[[i]] <- DimPlot(seu_l1, cols = c(rep("grey",colBef), "red",rep("grey", colAft)), 
                          group.by = "celltype_num" ,shuffle = TRUE, raster = FALSE) & NoLegend()
  }
  ggsave(wrap_plots(ggOut) + plot_layout(ncol = 10, nrow = 9, guides = "collect"), 
         width = 30, height = 20, filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/checks/",iStudy, "_clustercheck.png"),limitsize = FALSE)
  
  ############################################
  # Manual checking and adjusting for L1---- #
  ############################################
  if(iStudy == "Hay18"){ #clustering algo failed to separate one cluster which span across multiple compartments. Sub-clustering performed. 
    seu_subclust <- subset(seu_l1, subset = celltype_num == "LyT-NK24")
    seu_subclust <- FindNeighbors(seu_subclust)
    seu_subclust <- FindClusters(seu_subclust, res = 0.5)
    # DimPlot(seu_subclust, group.by = "RNA_snn_res.0.5",label = T)
    # DotPlot(seu_subclust, features = bpfList$l1_bpf)& scale_color_distiller(palette = "RdYlBu")
    seu_l1@meta.data[colnames(seu_subclust[,seu_subclust$RNA_snn_res.0.5 == 1]),"celltype"] = "LyB-Other"
    for (i in c(0,2,3,4))
      seu_l1@meta.data[colnames(seu_subclust[,seu_subclust$RNA_snn_res.0.5 == i]),"celltype"] = "LyT-NK"
    #DimPlot(seu_l1, group.by = "celltype",shuffle = TRUE, label = TRUE, raster = FALSE)
    
    seu_subclust <- subset(seu_l1, subset = celltype_num == "MegaEry2")
    seu_subclust <- FindNeighbors(seu_subclust)
    seu_subclust <- FindClusters(seu_subclust, res = 0.5)
    # DimPlot(seu_subclust, group.by = "RNA_snn_res.0.5",label = T)
    # DotPlot(seu_subclust, features = bpfList$l1_bpf)& scale_color_distiller(palette = "RdYlBu")
    for (i in c(0,1,3))
      seu_l1@meta.data[colnames(seu_subclust[,seu_subclust$RNA_snn_res.0.5 == i]),"celltype"] = "HSPC"
    seu_l1@meta.data[colnames(seu_subclust[,seu_subclust$RNA_snn_res.0.5 == 2]),"celltype"] = "Mye"
    #DimPlot(seu_l1, group.by = "celltype",shuffle = TRUE, label = TRUE, raster = FALSE)
    
    seu_subclust <- subset(seu_l1, subset = celltype_num == "LyB-Other8")
    seu_subclust <- FindNeighbors(seu_subclust)
    seu_subclust <- FindClusters(seu_subclust, res = 0.5)
    # DimPlot(seu_subclust, group.by = "RNA_snn_res.0.5",label = T)
    # DotPlot(seu_subclust, features = bpfList$l1_bpf)& scale_color_distiller(palette = "RdYlBu")
    seu_l1@meta.data[colnames(seu_subclust[,seu_subclust$RNA_snn_res.0.5 == 2]),"celltype"] = "Mye"
    seu_l1@meta.data[colnames(seu_subclust[,seu_subclust$RNA_snn_res.0.5 == 4]),"celltype"] = "Mye"
  }
  
  
  ManualAnnot <- fread("inputs/ManualAnnot_UCell.csv")
  ManualTableL1 <- ManualAnnot[Study == iStudy & AnnotLevel == "L1", ]
  if(dim(ManualTableL1)[1]){
    for (i in 1:nrow(ManualTableL1)){
      old_annot <- ManualTableL1[i,Clust]
      new_annot <- ManualTableL1[i,NewID]
      seu_l1@meta.data$celltype[which(seu_l1$celltype_num == old_annot)] <- new_annot
    }
  }
  
  # PLOTTING FOR MANUAL ANNOT
  p3 <- DimPlot(seu_l1, group.by = "celltype", label = T, raster = F)
  ggsave(p3, height = 12, width = 14, filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/checks/",iStudy,"_l1_DimPlot_manual.png"))
  
  # appending manually changed l1 celltypes to seu
  seu$l1_celltype_manual <- seu_l1$celltype
  
  # L2 subsetting and annotation ----
  seu$l2_celltype_auto <- NA
  seu$l2_celltype_num <- NA
  #seu$l2_celltype_manual <- NA
  tmp <- data.frame(row.names = rownames(seu@meta.data))
  
  Idents(seu_l1) <- factor(seu_l1$celltype, levels = unique(seu_l1$celltype))
  for(iCompart in c("HSPC","LyB-Other","LyT-NK","MegaEry","Mye")){
    # subset into the compartments 
    seu_subcompart <- subset(seu_l1, idents = iCompart)
    seu_subcompart <- SeuLNtoClust (seu_subcompart, res = 5)
    
    # L2 Auto Annotation ----
    tmp_gene_list <- l2_comp_gene_list[[iCompart]]
    for(i in names(tmp_gene_list)){
      if(!any(tmp_gene_list[[i]] %in% rownames(seu))){
        tmp_gene_list[[i]] = NULL
      }
    }
    seu_subcompart <- AutoAnnot_UCell(seu_subcompart, tmp_gene_list)
    
    this_bpf <- bpfList[[iCompart]]
    Idents(seu_subcompart) <- as.factor(seu_subcompart$celltype_num)
    p1 <- DotPlot(seu_subcompart, features = unique(this_bpf)) +RotatedAxis() & 
      scale_color_distiller(palette = "RdYlBu")
    ggsave(p1, height = 8,  width = 12, filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/checks/",iStudy,"_l2_", iCompart,"_DotPlot.png"))
    p2 <- DimPlot(seu_subcompart, group.by = "celltype_num", label = T, raster = F)
    ggsave(p2, height = 12, width = 14, filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/checks/",iStudy,"_l2_", iCompart,"_DimPlot.png"))
    
    
    seu_subcompart$celltype_auto <- seu_subcompart$celltype
    seu_subcompart$celltype_manual <- NA
    
    ManualTableL2 <- ManualAnnot[Study == iStudy & Compart == iCompart & AnnotLevel == "L2", ]
    if(dim(ManualTableL2)[1]){
      for (i in 1:nrow(ManualTableL2)){
        old_annot <- ManualTableL2[i,Clust]
        new_annot <- ManualTableL2[i,NewID]
        # compart <- ManualTableL2[i,Compart]
        seu_subcompart@meta.data$celltype[which(seu_subcompart$celltype_num == old_annot)] <- new_annot
      }
    }
    
    # Merging some cell types 
    seu_subcompart@meta.data$celltype[which(seu_subcompart$celltype == "CD8Eff3")] <- "CD8Eff1"
    seu_subcompart@meta.data$celltype[which(seu_subcompart$celltype == "CD4Eff")]  <- "CD4Mem"
    seu_subcompart@meta.data$celltype[which(seu_subcompart$celltype == "CD8Mem")]  <- "CD8Naive"
    
    
    ## Saving l2 info to seu ----
    # Save umaps.
    ## Save the umaps of each compartment to seu
    umap_dim1 <- rep(max(seu_subcompart@reductions$umap[[,1]]),  nrow(seu@reductions$umap))
    umap_dim2 <- rep(max(seu_subcompart@reductions$umap[[,2]]),  nrow(seu@reductions$umap))
    umap <- cbind(umap_dim1, umap_dim2)
    rownames(umap) <- rownames(seu@meta.data)
    umap[rownames(seu_subcompart@meta.data),] <- seu_subcompart@reductions$umap[[]]
    # create the reduction with default value (max umap dim value)
    seu[[paste0("umap_",iCompart)]] <- CreateDimReducObject(embeddings =  umap, assay = "RNA")
    
    
    # Save scores. (Stromal Expression as NA when there's no Stromal genes)
    if(!("Stromal" %in% colnames(seu_subcompart)) && iCompart == "LyB-Other")
      seu_subcompart$Stromal <- NA
    # assign baseline value 0
    seu@meta.data[,paste0("l2_score_", names(l2_comp_gene_list[[iCompart]]))] <- rep(0, nrow(seu@meta.data))
    # assign score accordingly
    seu@meta.data[rownames(seu_subcompart@meta.data), 
                  paste0("l2_score_",names(l2_comp_gene_list[[iCompart]]))] <- 
      seu_subcompart[[names(l2_comp_gene_list[[iCompart]])]]
    
    # Save l2 auto celltype labels
    tmp_df <-seu_subcompart@meta.data[,c("celltype","celltype_auto","celltype_num")]
    tmp[rownames(tmp_df),"l2_celltype"] <- tmp_df$celltype
    tmp[rownames(tmp_df),"l2_celltype_auto"] <- tmp_df$celltype_auto
    tmp[rownames(tmp_df),"l2_celltype_num"] <- tmp_df$celltype_num
  }
  
  seu$l2_celltype <- tmp$l2_celltype
  seu$l2_celltype_auto <- tmp$l2_celltype_auto
  seu$l2_celltype_num <- tmp$l2_celltype_num
  saveRDS(seu, file =paste0("outputs/1_atlas/1A_SeuObj/",
                            iStudy,"_seu.rds"))
  
  
  
  # PLotting
  l2plusCol <- c(
    "#dda0dd","#00ced1","#4682b4","#556b2f","#7b68ee","#f0e68c","#d4af37","#87cefa","#9E7C5A",# HSC-lymph
    "#FF5733","#D85D7E","#228b22","#9C6FA4","#8b4513","#f4a460", # HSC-ery
    "#483d8b","#3cb371","#1e90ff","#F4B942","#9acd32","#0000ff", # B-other
    "#ffc0cb","#b03060","#dc143c","#800080","#008080","#00fa9a","#48B789","#ba55d3","#FF7900",# pre-mye
    "#deb887","#9D4C8F","#F4C542","#E35A5A","#538BC5","#A34F6B",# mye
    "#00ff00","#808000","#ff0000","#ffa07a","#7453AB","#57A361",# CD4T & MAIT
    "#cb16ff","#2daefd","#964B02","#6CB0B7","#AA6D8E", # CD8T
    "#8fbc8f","#EFAF4E","#5283B1","#7fffd4","#6E4B5B","#C691D0","#FFE4C4"# NK
  )
  origOGcol <- l2plusCol
  
  names(l2plusCol) = c("HSC", "HSC-LMPP", "LMPP", "CMP", "CLP", "CD229+ProB", "ProBcycling", "ProB", "PreT",
                       "HSC-MEP", "MEP","ERP", "MKP", "CDP" ,"EOBM", 
                       "PreB","TransB", "NaiveB", "MemB", "PlasmaB", "Stromal",
                       "EarlyEry", "MidEry","LateEry", "Platelet", "GMP", "pre-pDC" , "pDC" ,"ASDC",
                       "pre-mDC","cDC1", "cDC2" , "CD14Mono", "CD16Mono", "LYPD2+CD16Mono","Macrophage", 
                       "CD4Naive","AK5+CD4Naive", "CD4INF-activated", "CD4Mem", "CD4Treg", "MAIT",
                       "CD8Naive", "AK5+CD8Naive","CD8Eff1" , "CD8Eff2", "CD8INF-activated", "ProlifNK", "ILC",
                       "NKCD56", "NK", "AK5+CD16NK", "NKAdaptive", "Nksnrna")
  
  p <- DimPlot(seu, group.by="orig.ident", cols = origOGcol, label = T, raster = F, shuffle =T) + coord_fixed()
  ggsave(p, height = 12,width = 15,filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/UMAP_images/",iStudy,"_dimplot_origident.png"))
  p <- DimPlot(seu, group.by="l2_celltype", cols = l2plusCol, label = T, raster = F, shuffle =T) + coord_fixed()
  ggsave(p, height = 12,width = 15,filename = paste0("outputs/1_atlas/1A_preIntAnnot_noBatchEff_UCell/UMAP_images/",iStudy,"_dimplot_l2auto.png"))
  
  #DimPlot(seu, group.by="l2_celltype", cols = l2plusCol,raster = F, shuffle =T) + NoLegend() + coord_fixed()
  
}
