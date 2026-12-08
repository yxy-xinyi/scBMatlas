# This file is for benchmarking R-based integration methods 
# Methods to benchmark are: 
# "Regress by study"
# "Seurat RPCA integration"
# "Seurat CCA integration",
# "Fast MNN integration"
# "Harmony integration"

# Luecken21b is removed in this version of the benchmarking!!

rm(list=ls())
library(Seurat)
library(SeuratWrappers)
library(harmony)
library(RColorBrewer)
library(data.table)
library(Matrix)
library(ggplot2)
library(patchwork)
library(reticulate)


os <- import("os")
py_run_string("r.os.environ['OMP_NUM_THREADS'] = '20'")

source("scripts/helper.R")

print(Sys.time())

# 0. IO ----
## A. Prepare the data sets ----

# Remove unknown from those who has unknown
Hay_seu <- readRDS("outputs/1_atlas/1A_SeuObj/Hay18_seu.rds")
Oet_seu <- readRDS("outputs/1_atlas/1A_SeuObj/Oetjen18_seu.rds")
LueA_seu <- readRDS("outputs/1_atlas/1A_SeuObj/Luecken21a_seu.rds")
#LueB_seu <- readRDS("outputs/1_atlas/1A_SeuObj/Luecken21b_seu.rds")
Idents(Hay_seu) <- factor(Hay_seu$l2_celltype)
Idents(Oet_seu) <- factor(Oet_seu$l2_celltype)
Idents(LueA_seu) <- factor(LueA_seu$l2_celltype)
#Idents(LueB_seu) <- factor(LueB_seu$l2_celltype)

Oet_seu <- subset(Oet_seu, idents = "unknown", invert = TRUE)
#LueB_seu <- subset(LueB_seu, idents = "unknown", invert = TRUE)

Hay_seu$study <- "Hay18"
Oet_seu$study <- "Oetjen18"
LueA_seu$study <- "Luecken21a"
#LueB_seu$study <- "Luecken21b"

# Remove the non-coding slot
Hay_seu@assays[["ncRNA"]] = NULL
Oet_seu@assays[["ncRNA"]] = NULL
LueA_seu@assays[["ncRNA"]] = NULL
#LueB_seu@assays[["ncRNA"]] = NULL


## B. Combine all seurat objects ----
# B1 Merging the raw spares matrix
# B2 Directing using seurat's merge function

#all_ds <-  merge(Hay_seu, y=c(Oet_seu, LueA_seu, LueB_seu))
all_ds <-  merge(Hay_seu, y=c(Oet_seu, LueA_seu))


saveRDS(all_ds, file = "outputs/1_atlas/1B_preIntBenchmark/seu_unint.rds")

# 0. IO John's version ----
## A1. processed data 
inpParams = data.table(
  study = c("Hay18","Oetjen18","Luecken21a"),
  assay = rep("RNA",3)
)

# A2. Merge input files
# inpMeta = fread("")
# inpGexp = fread("")
# inpMeta = data.frame(inpMeta[, -1], row.names = inpMeta$cellID)
# inpGexp = as(as.matrix(data.frame(inpGexp[, -1], row.names = inpGexp$geneID, 
#                                   check.names = FALSE)), "CsparseMatrix")

## B. Create seurat object 
# inpSeu = CreateSeuratObject(counts = inpGexp, meta.data = inpMeta)
inpSeu = all_ds
inpSeu$l2_celltype = factor(inpSeu$l2_celltype)

# clear env to save memory
rm(all_ds,Hay_seu,Oet_seu,LueA_seu);gc()

## C. Get a list of marker genes (not required for this current script) ----
## D. Generate feature genes ----
seu.list <- SplitObject(inpSeu, split.by = "study")
tmpG <- SelectIntegrationFeatures(object.list = seu.list)
seu.feat <- list("2k" = tmpG)

# 1. R-based Integration ----
options(future.globals.maxSize = 100000 * 1024^2)

# Set R to use only 10 hours: options(future ... = 10)

inpTitle = c("Regress by study",
             "Seurat RPCA integration", "Seurat CCA integration",
             "Fast MNN integration", "Harmony integration")
names(inpTitle) = c("regress","rpca","cca","fastmnn","harmony")
ndim <- 50
for(i in c("regress","rpca","cca","fastmnn","harmony")){
  for(j in names(seu.feat)){
    ## Regression
    if(i == "regress"){
      seu <- NormalizeData(inpSeu, verbose = FALSE)
      seu <- FindVariableFeatures(seu, verbose = FALSE)
      seu <- ScaleData(seu, features = seu.feat[[j]], verbose = FALSE, 
                       vars.to.regress = "study")
      seu <- RunPCA(seu, verbose = FALSE)
      seu <- RunUMAP(seu, dims = 1:ndim, verbose = FALSE)
    }
    ## Seurat3 RPCA
    if(i == "rpca"){
      seu.list <- SplitObject(inpSeu, split.by = "study")
      seu.list <- lapply(X = seu.list, FUN = function(x) {
        x <- NormalizeData(x, verbose = FALSE)
        x <- FindVariableFeatures(x, verbose = FALSE)
        x <- ScaleData(x, features = seu.feat[[j]], verbose = FALSE)
        x <- RunPCA(x, features = seu.feat[[j]], verbose = FALSE)
      })
      seu.anch <- FindIntegrationAnchors(
        object.list = seu.list, 
        anchor.features = seu.feat[[j]], reduction = "rpca", verbose = FALSE)
      seu <- IntegrateData(anchorset = seu.anch,  verbose = FALSE)
      seu <- ScaleData(seu, verbose = FALSE)
      seu <- RunPCA(seu, verbose = FALSE)
      seu <- RunUMAP(seu, dims = 1:ndim, verbose = FALSE)
    }
    ## Seurat3 CCA
    if(i == "cca"){
      seu.list <- SplitObject(inpSeu, split.by = "study")
      seu.list <- lapply(X = seu.list, FUN = function(x) {
        x <- NormalizeData(x, verbose = FALSE)
        x <- FindVariableFeatures(x, verbose = FALSE)
      })
      seu.anch <- FindIntegrationAnchors(
        object.list = seu.list, 
        anchor.features = seu.feat[[j]], verbose = FALSE)
      seu <- IntegrateData(anchorset = seu.anch,  verbose = FALSE)
      seu <- ScaleData(seu, verbose = FALSE)
      seu <- RunPCA(seu, verbose = FALSE)
      seu <- RunUMAP(seu, dims = 1:ndim, verbose = FALSE)
    }
    ## fastMNN
    if(i == "fastmnn"){
      seu.list <- SplitObject(inpSeu, split.by = "study")
      seu.list <- lapply(X = seu.list, FUN = function(x) {
        x <- NormalizeData(x)
        x <- FindVariableFeatures(x, verbose = FALSE)
      })
      seu <- RunFastMNN(object.list = seu.list, features = seu.feat[[j]])
      seu <- RunUMAP(seu, dims = 1:ndim, verbose = FALSE, reduction = "mnn")
    }
    ## Harmony (does not generate GEX)
    if(i == "harmony"){
      seu <- NormalizeData(inpSeu, verbose = FALSE)
      seu <- FindVariableFeatures(seu, verbose = FALSE)
      seu <- ScaleData(seu, verbose = FALSE)
      seu <- RunPCA(seu, verbose = FALSE)
      seu <- RunHarmony(seu, "study")
      seu <- RunUMAP(seu, dims = 1:ndim, verbose = FALSE, reduction = "harmony")
    }
    
    ## Post-integration
    seu$study           <- factor(seu$study, levels = inpParams$study)
    
    ## C. Plot
    ggRatio = diff(range(seu@reductions$umap@cell.embeddings[,1])) /
      diff(range(seu@reductions$umap@cell.embeddings[,2])); ggOut = list()
    ggOut[[1]] = DimPlot(seu, cols=brewer.pal(n=5, "Set1"), pt.size=0.5, group.by="study")
    ggOut[[2]] = DimPlot(seu, cols=colorRampPalette(brewer.pal(n=8, "Dark2"))(35), 
                         pt.size=0.5, group.by="l2_celltype", label = T) + NoLegend()
    
    ggsave(wrap_plots(ggOut) + plot_annotation(title = inpTitle[i]) & 
             coord_fixed(ratio=ggRatio) & theme_classic(base_size=16), height=8, width=18, 
           filename = paste0("outputs/1_atlas/1B_preIntBenchmark/", i, "_", j, ".png"))
    seu$l2_celltype <- factor(seu$l2_celltype)
    saveRDS(seu, file = paste0("outputs/1_atlas/1B_preIntBenchmark/seu_", i, "_", j, ".rds"))
    
  }
}

# 2. Prepare for Python packages 
## A. Convert Seurat to scanpy object and export
sc <- import("scanpy", convert = FALSE)
j <- "2k"
## Seurat pipeline
seu <- NormalizeData(inpSeu, verbose = FALSE)
seu <- FindVariableFeatures(seu, verbose = FALSE)
seu <- ScaleData(seu, features = seu.feat[[j]], verbose = FALSE)
seu <- RunPCA(seu, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:ndim, verbose = FALSE)

## Output adata
# re-writing to AnnData
adata = sc$AnnData(X   = as(t(GetAssayData(seu)[seu.feat[[j]], ]), "RsparseMatrix"),
                   obs = seu@meta.data,
                   var = data.frame(geneName = seu.feat[[j]]))

adata$obsm$update(X_pca = Embeddings(seu, "pca"))
adata$obsm$update(X_umap = Embeddings(seu, "umap"))
adata$layers$update(counts = as(
  t(GetAssayData(seu, slot = "counts")[seu.feat[[j]], ]), "RsparseMatrix"))

# adata$obsm[["X_pca"]] <- Embeddings(seu, "pca")
# adata$obsm[["X_umap"]] <- Embeddings(seu, "umap")
# adata$layers[["counts"]] <- as(t(GetAssayData(seu, slot = "counts")[seu.feat[[j]], ]), "RsparseMatrix")


adata$write_h5ad("outputs/1_atlas/1B_preIntBenchmark/spy_unint_2k.h5ad")

print(Sys.time())


# Alternative H5ad saving methods
# an <- import("anndata")
# an$AnnData$write(adata, filename = "outputs/1_atlas/1B_preIntBenchmark/spy_unint_2k.h5ad")
# 
# # Convert to h5ad with seurat disk
# library(SeuratData)
# library(SeuratDisk)
# SaveH5Seurat(seu, filename = "outputs/1_atlas/1B_preIntBenchmark/spy_unint_2k.h5Seurat")
# Convert("outputs/1_atlas/1B_preIntBenchmark/spy_unint_2k.h5Seurat", dest = "h5ad")


