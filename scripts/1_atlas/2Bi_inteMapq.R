# This script maps diseased samples with the ref atlas
# two arguements are accepted for the script: iStudy and rmCtrl
# iStudy inputs the name of the study to be integrated 
# rmCtrl inputs whether the input study contain control samples that need to be removed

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
if(!dir.exists("outputs/1_atlas/2B_RefNDis/inteMapq")){dir.create("outputs/1_atlas/2B_RefNDis/inteMapq")}

# Rscript 3_inteDis.R Penter23 TRUE
args = commandArgs(trailingOnly=TRUE)
# test if there is at least one argument: if not, return an error
if (length(args) != 2) {
  stop("Wrong number of arguments.n", call.=FALSE)
} else if (length(args) == 2) {
  iStudy = args[1]
  rmCtrl = args[2]
}
# for debugging
# iStudy = "Ainciburu23"
# rmCtrl = TRUE

print(paste("Start processing:", iStudy, "Timestamp:", date()))

### Load objects
seuRef <- readRDS("outputs/1_atlas/2A_refatlas/atlasHealthyRef_L3annot.rds")

seuPath <- "outputs/1_atlas/1A_SeuObj/"

if(!iStudy %in% c("Krishnan23","Lasry23","Penter23","Witkowski20","Jung22", "Ferrall22")){
  seuPath <- "outputs/0_preproc/0_QC/"
}


seuQuery <- readRDS(paste0(seuPath, iStudy, "_seu.rds"))


### Cleanup object (discard samples <500 cells & ctrl)
nCell_table <- sort(table(seuQuery$orig.ident))
nCell_table <- nCell_table[nCell_table < 500]
if(length(nCell_table) > 0){
  print(paste("removing sample:", paste0(names(nCell_table), collapse = "|")))
  seuQuery <- subset(seuQuery, subset = orig.ident %in% names(nCell_table), invert =T)
}
if(rmCtrl){
  ctrlSamples <- as.character(unique(seuQuery$orig.ident)[grep("ctrl", unique(seuQuery$orig.ident))])
  print(paste("removing sample:", paste0(ctrlSamples, collapse = "|")))
  seuQuery <- subset(seuQuery, subset = orig.ident %in% ctrlSamples, invert = TRUE)
}
seuQuery$orig.ident <- factor(seuQuery$orig.ident)
seuQuery$study = iStudy; seuQuery[["ncRNA"]] <- NULL


### Run Seurat Pipeline on seuQuery
if(!iStudy %in% c("Krishnan23","Lasry23","Penter23","Witkowski20","Jung22", "Ferrall22")){
  seuQuery <- NormalizeData(seuQuery, verbose = FALSE)
  seuQuery <- FindVariableFeatures(seuQuery, verbose = FALSE)
  seuQuery <- ScaleData(seuQuery, verbose = FALSE)
  seuQuery <- RunPCA(seuQuery, verbose = FALSE)
  seuQuery <- RunUMAP(seuQuery, dims = 1:50, verbose = FALSE)
}

### Start MapQuery
seu.anch <- FindTransferAnchors(reference = seuRef, query = seuQuery, 
                                dims = 1:50, reference.reduction = "pca")
seu <- MapQuery(anchorset = seu.anch, reference = seuRef, query = seuQuery,
                refdata = list(l3_celltype = "l3_celltype"), 
                reference.reduction = "pca", reduction.model = "umap")

seu$predicted.l3_celltype <- factor(seu$predicted.l3_celltype, 
                                        levels = levels(seuRef$l3_celltype))

p1 <- DimPlot(seu, group.by = "predicted.l3_celltype", raster=F, label=T, 
              reduction = "ref.umap", cols = seuRef@misc$colL3) + NoLegend()
p2 <- FeaturePlot(seu, features = "predicted.l3_celltype.score", raster=F,
                  reduction = "ref.umap") + 
  scale_color_distiller(palette = "RdYlBu", limits = c(-0.001,1.001))
ggsave(p1 + p2, width = 14, height = 8, 
       file = paste0("outputs/1_atlas/2B_RefNDis/inteMapq/mapq_", iStudy, ".png"))
saveRDS(seu, file = paste0("outputs/1_atlas/2B_RefNDis/inteMapq/mapq_", iStudy, ".rds"))



for(iStudy in c("VanGalen19","Jung22","Ferrall22","Penter23","Lasry23")){
  seu <- readRDS(paste0("outputs/1_atlas/2B_RefNDis/inteMapq/mapq_", iStudy,".rds"))
  p1 <- DimPlot(seu, group.by = "predicted.l3_celltype", raster=F, label=T, 
                reduction = "ref.umap", cols = seuRef@misc$colL3) + NoLegend()
  p2 <- FeaturePlot(seu, features = "predicted.l3_celltype.score", raster=F,
                    reduction = "ref.umap") + 
    scale_color_distiller(palette = "RdYlBu", limits = c(-0.001,1.001))
  ggsave(p1 + p2, width = 14, height = 8, 
         file = paste0("outputs/1_atlas/2B_RefNDis/inteMapq/mapq_", iStudy, ".png"))
}
