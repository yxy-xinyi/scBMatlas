# This is the finalized method for merging the diseased samples into the healthy reference 

rm(list = ls())
library(data.table)
library(stringr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(Seurat)
library(reticulate)
os <- import("os")
py_run_string("r.os.environ['OMP_NUM_THREADS'] = '4'")
plan("sequential")
options(future.globals.maxSize = 50000 * 1024^2)

proj_path = ""

seuRef <- readRDS(paste0(proj_path, "outputs/1_atlas/2A_refatlas/atlasHealthyRef_L3annot.rds"))
miscCol <- seuRef@misc$colL3
l3_celltype_level <- levels(seuRef$l3_celltype)
seuRef$l3_celltype <- as.character(seuRef$l3_celltype)


# Method 1: MapQuery + Use all cell pc ----
for(iStudy in c("Krishnan23","Lasry23","Penter23","Witkowski20","Jung22", "Ferrall22","Ainciburu23")){
  thisSeu <- readRDS(paste0(proj_path,"outputs/1_atlas/2B_RefNDis/inteMapq/mapq_",iStudy,".rds"))
  
  if(!iStudy %in% c("Lasry23","Penter23","Krishnan23","Ferrall22","Jung22","Witkowski20")){
    thisSeu[["RNA"]] <- as(object = thisSeu[["RNA"]], Class = "Assay")
  }
  
  ### Remove low mapping confidence cell
  print(iStudy)
  print(length(which(thisSeu$predicted.l3_celltype.score < 0.33))/dim(thisSeu)[2])
  
  thisSeu <- subset(thisSeu, predicted.l3_celltype.score > 0.33)
  
  # transferring the refuction data
  thisSeu@reductions[["orig.pca"]] <- thisSeu@reductions[["pca"]]
  thisSeu@reductions[["orig.umap"]] <- thisSeu@reductions[["umap"]]
  
  thisSeu@reductions[["pca"]] <- thisSeu[["ref.pca"]]
  thisSeu@reductions[["umap"]] <- thisSeu[["ref.umap"]]
  thisSeu@reductions[["pca"]]@assay.used <- 'integrated' # ref pca is calculated with integrated assay
  thisSeu@reductions[["umap"]]@assay.used <- 'integrated'
  thisSeu[["ref.pca"]] = NULL; thisSeu[["ref.umap"]] = NULL
  
  #thisSeu = subset(thisSeu, subset = predicted.l2plus_celltype %in% c("HSC","HSC-LMPP","HSC-MEP"))
  thisSeu = thisSeu
  
  thisSeu$l3_celltype <- thisSeu$predicted.l3_celltype
  seuMerge <- merge(thisSeu, seuRef)
  
  oupDR = rbind(Embeddings(thisSeu, reduction = "pca"), 
                Embeddings(seuRef, reduction = "pca")) 
  oupDR = oupDR[colnames(seuMerge), ]
  seuMerge[["pca"]] <- CreateDimReducObject(
    embeddings = oupDR, key = "pca_", assay = DefaultAssay(seuMerge))
  
  oupDR = rbind(Embeddings(thisSeu, reduction = "umap"), 
                Embeddings(seuRef, reduction = "umap")) 
  oupDR = oupDR[colnames(seuMerge), ]
  seuMerge[["umap"]] <- CreateDimReducObject(
    embeddings = oupDR, key = "umap_", assay = DefaultAssay(seuMerge))
  
  seuRef <- seuMerge
}

seuMerge[["ref.umap"]] <- seuMerge[["umap"]]
seuMerge$l3_celltype <- factor(seuMerge$l3_celltype, levels = l3_celltype_level)

seuMerge@misc$colL3 <- miscCol


#seuMerge <- RunUMAP(seuMerge, dims = 1:50)

colDisease = c("tan","limegreen","olivedrab","plum",
               "darkorange","violetred","indianred","red","gold",
               "dodgerblue","royalblue","blue","cyan","navy","turquoise4")
names(colDisease) = c("ctrl","BALLdn","MM","CMML",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")

seuMerge@misc$colDisease = colDisease
seuMerge$disease = tstrsplit(seuMerge$orig.ident, "-")[[2]]
seuMerge$disease[grep("x", seuMerge$disease)] = "DONTKEEP"
seuMerge$disease[grep("CMML", seuMerge$disease)] = "CMML"
seu = subset(seuMerge, subset = disease %in% names(colDisease))

saveRDS(seu, file = "outputs/1_atlas/2B_RefNDis/seuMerge_DN.rds")
saveRDS(seuMerge, file = "outputs/1_atlas/2B_RefNDis/seuMerge_all.rds")
rm(list = ls())
gc()

