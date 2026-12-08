rm(list = ls())
library(data.table)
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
if(!dir.exists("outputs")){dir.create("outputs")}



print(paste0(date(), " - Starting script."))
inpPath = "outputs/1_atlas/"
inpSeu = NULL
### Large healthy references #####
# name dataset as batches for healthy reference datasets
for (iStudy in c("Luecken21a","Oetjen18","Hay18")){
  if(iStudy == "Hay18"){
    this_seu <- readRDS(paste0(inpPath,"1A_SeuObj/",iStudy,"_seu_trimmed.rds"))
  } else {
    this_seu <- readRDS(paste0(inpPath,"1A_SeuObj/",iStudy,"_seu.rds"))
  }
  this_seu[["ncRNA"]] <- NULL
  this_seu$batch <- iStudy
  if(is.null(inpSeu)){
    inpSeu <- this_seu
  } else {
    inpSeu <- merge(inpSeu, y=this_seu)
  }
}


### Smaller healthy references #####
# name sample as batches for smaller datasets 
for (iStudy in c("Krishnan23","Lasry23","Witkowski20")){
  this_seu <- readRDS(paste0(inpPath,"1A_SeuObj/",iStudy,"_seu.rds"))
  
  this_seu[["ncRNA"]] <- NULL
  ctrlSamples <- as.character(unique(this_seu$orig.ident)[
    grep("ctrl", unique(this_seu$orig.ident))])
  ctrlSamples <- setdiff(ctrlSamples, "Lasry23-ctrl-M20-Control0058")
  this_seu <- subset(this_seu, subset = orig.ident %in% ctrlSamples)
  this_seu$orig.ident <- factor(this_seu$orig.ident)
  
  nCell_table <- sort(table(this_seu$orig.ident))
  nCell_table <- nCell_table[nCell_table < 500]
  if(length(nCell_table) > 0){
    print(paste("removing sample:", paste0(names(nCell_table), collapse = "|")))
    this_seu <- subset(this_seu, subset = orig.ident %in% names(nCell_table), invert =T)
  }
  this_seu$batch <- this_seu$orig.ident
  inpSeu <- merge(inpSeu, y=this_seu)
}


### Rename ainciburu sex metadata (orig.ident2) and cleanup other metadata #####
inpMeta <- inpSeu@meta.data
inpMeta$orig.ident2 = inpMeta$orig.ident
inpMeta$study = tstrsplit(inpMeta$orig.ident2, "-")[[1]]
inpMeta <- inpMeta[, c("orig.ident","orig.ident2","batch","study",
                       "nCount_RNA","nFeature_RNA","pctMT",
                       "l1_celltype_auto","l1_celltype_num","l1_celltype_manual",
                       "l2_celltype_auto","l2_celltype_num","l2_celltype")]
inpSeu@meta.data <- inpMeta
rm(this_seu, nCell_table, ctrlSamples, inpMeta); gc()
print(paste0(date(), " - All data loaded."))


### Preparing rPCA run #####
seu.list <- SplitObject(inpSeu, split.by = "batch")
seu.list <- lapply(X = seu.list, FUN = function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE)
})
seu.feat <- SelectIntegrationFeatures(object.list = seu.list)
seu.list <- lapply(X = seu.list, FUN = function(x) {
  x <- ScaleData(x, features = seu.feat, verbose = FALSE)
  x <- RunPCA(x, features = seu.feat, verbose = FALSE)
})
rm(inpSeu); gc()
print(paste0(date(), " - seu.list processed."))



### Actual RPCA run #####
seu.anch <- FindIntegrationAnchors(
  object.list = seu.list, anchor.features = seu.feat, scale = FALSE,
  reduction = "rpca", verbose = TRUE)
rm(seu.list); gc()
print(paste0(date(), " - Anchor done."))

nDim = 50
seu <- IntegrateData(anchorset = seu.anch, verbose = TRUE)
rm(seu.anch); gc()
print(paste0(date(), " - Integration done."))

seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:nDim, n.neighbors = 50, 
               verbose = FALSE, return.model = TRUE)
seu <- FindNeighbors(seu, dims = 1:nDim, verbose = FALSE)
seu <- FindClusters(seu, resolution = c(2,5), verbose = FALSE)

p1 <- DimPlot(seu, group.by = "study", cols = brewer.pal(8, "Dark2"), 
              raster = FALSE, shuffle = T)
ggsave(p1, height = 8, width = 10, file = "outputs/1_atlas/2A_refatlas/atlasHealthyRef_UMAP.png")
saveRDS(seu, file = paste0("outputs/1_atlas/2A_refatlas/atlasHealthyRef.rds"))
print(paste0(date(), " - PCA,UMAP done. Object saved."))



