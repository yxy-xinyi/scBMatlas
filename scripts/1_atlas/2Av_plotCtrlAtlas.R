rm(list = ls())
library(data.table)
library(stringr)
library(Matrix)
library(Seurat)
library(reticulate)
library(ggplot2)
library(patchwork)
library(RColorBrewer)

seuCtrl <- readRDS("outputs/1_atlas/2A_refatlas/atlasHealthyRef_L3annot.rds")


custom_clr = function(x) {
  return(log1p(x =  x / (expm1(x = sum(log1p(x = x[x > 0]), na.rm = TRUE) / length(x = x)))))
}

# Plot Each compartment

# Define cell type for each compartment 
compart_lst = list(hspc = levels(seuCtrl$l3_celltype)[1:8],
          lyb = levels(seuCtrl$l3_celltype)[19:22],
          lyt = levels(seuCtrl$l3_celltype)[23:33],
          mer = levels(seuCtrl$l3_celltype)[16:18],
          mye = levels(seuCtrl$l3_celltype)[9:15])
ggOut = list()


# the actual plotting in a loop
for(iComp in c("hspc","lyb","lyt","mer","mye")){
  ## Subset first
  print(iComp)
  seuSub <- subset(seuCtrl, subset = l3_celltype %in% compart_lst[[iComp]])
  print("Runnning PCA...")
  seuSub <- RunPCA(seuSub, verbose = F)
  print("Runnning UMAP...")
  seuSub <- RunUMAP(seuSub, dims = 1:50, verbose = FALSE)
  print("Saving Object...")
  saveRDS(seuSub, file = paste0("outputs/1_atlas/2A_refatlas/seu_",iComp,".rds"))
  ggOut[[iComp]]  <- DimPlot(seuSub, group.by = "l2plus_celltype", label=T, raster=F)
}



# Plot cell type composition 
## l2plus_celltype ----
ggData = data.table(seuCtrl@meta.data)
#ggData = ggData[l2plus_celltype %in% names(seuCtrl@misc$colL2)]
ggData$l2plus_celltype = factor(ggData$l2plus_celltype)
ggData = prop.table(table(ggData$orig.ident, ggData$l2plus_celltype), margin = 1) # use counts 

clr_ggData = apply(ggData, MARGIN = 1, FUN= custom_clr) # normalize within a sample

celltypeMeta  <- data.frame(row.names = colnames(ggData))
celltypeMeta$celltype = colnames(ggData)
celltypeMeta$celltype = factor(celltypeMeta$celltype, levels = levels(seu$l2plus_celltype))

p <- pheatmap(clr_ggData, show_rownames = T, #angle_col = 45,
              color = colorRampPalette(brewer.pal(n = 7, name = "BuPu")[c(1:7,7)])(100),
              annotation_row = celltypeMeta, cluster_rows=FALSE,
              annotation_colors = list(celltype = seuCtrl@misc$colL2plus),
              #clustering_method = "ward.D2", 
              #clustering_distance_cols = "correlation",
              #cutree_cols = 7, #cutree_rows = 12,
              fontsize_col = 6, height = 10, width = 10, filename = "outputs/1_atlas/2A_refatlas/PropPlot_l2plus_celltype.png"
)
# For HSPC ----
ggData = data.table(seuCtrl@meta.data)
ggData = ggData[l2plus_celltype %in% names(seuCtrl@misc$colL2)[1:17]]
ggData$l2plus_celltype = factor(ggData$l2plus_celltype)
ggData = prop.table(table(ggData$orig.ident, ggData$l2plus_celltype), margin = 1) # use counts 

clr_ggData = apply(ggData, MARGIN = 1, FUN= custom_clr) # normalize within a sample

celltypeMeta  <- data.frame(row.names = colnames(ggData))
celltypeMeta$celltype = colnames(ggData)
celltypeMeta$celltype = factor(celltypeMeta$celltype, levels = levels(seu$l2plus_celltype))

p <- pheatmap(clr_ggData, show_rownames = T, #angle_col = 45,
              color = colorRampPalette(brewer.pal(n = 7, name = "BuPu")[c(1:7,7)])(100),
              annotation_row = celltypeMeta, cluster_rows=FALSE,
              annotation_colors = list(celltype = seuCtrl@misc$colL2plus),
              #clustering_method = "ward.D2", 
              #clustering_distance_cols = "correlation",
              #cutree_cols = 7, #cutree_rows = 12,
              fontsize_col = 6, height = 10, width = 10, filename = "outputs/1_atlas/2A_refatlas/PropPlot_l2plus_celltype_HSPC.png"
)

# Pre-T may just be a bad sample in Lasry...

## l3_celltype ----
# Plot cell type composition 
ggData = data.table(seuCtrl@meta.data)
ggData$l3_celltype = factor(ggData$l3_celltype)
ggData = prop.table(table(ggData$orig.ident, ggData$l3_celltype), margin = 1) # use counts 

clr_ggData = apply(ggData, MARGIN = 1, FUN= custom_clr) # normalize within a sample

celltypeMeta  <- data.frame(row.names = colnames(ggData))
celltypeMeta$celltype = colnames(ggData)
celltypeMeta$celltype = factor(celltypeMeta$celltype, levels = levels(seu$l3_celltype))

p <- pheatmap(clr_ggData, show_rownames = T, #angle_col = 45,
              color = colorRampPalette(brewer.pal(n = 7, name = "BuPu")[c(1:7,7)])(100),
              annotation_row = celltypeMeta, cluster_rows=FALSE,
              annotation_colors = list(celltype = seuCtrl@misc$colL3),
              #clustering_method = "ward.D2", 
              #clustering_distance_cols = "correlation",
              #cutree_cols = 7, #cutree_rows = 12,
              fontsize_col = 6, height = 10, width = 10, filename = "outputs/1_atlas/2A_refatlas/PropPlot_l3_celltype.png"
)
# For HSPC ----
ggData = data.table(seuCtrl@meta.data)
ggData = ggData[l3_celltype %in% names(seuCtrl@misc$colL3)[1:8]]
ggData$l3_celltype = factor(ggData$l3_celltype)
ggData = prop.table(table(ggData$orig.ident, ggData$l3_celltype), margin = 1) # use counts 

clr_ggData = apply(ggData, MARGIN = 1, FUN= custom_clr) # normalize within a sample

celltypeMeta  <- data.frame(row.names = colnames(ggData))
celltypeMeta$celltype = colnames(ggData)
celltypeMeta$celltype = factor(celltypeMeta$celltype, levels = levels(seu$l3_celltype))

p <- pheatmap(clr_ggData, show_rownames = T, #angle_col = 45,
              color = colorRampPalette(brewer.pal(n = 7, name = "BuPu")[c(1:7,7)])(100),
              annotation_row = celltypeMeta, cluster_rows=FALSE,
              annotation_colors = list(celltype = seuCtrl@misc$colL3[1:8]),
              #clustering_method = "ward.D2", 
              #clustering_distance_cols = "correlation",
              #cutree_cols = 7, #cutree_rows = 12,
              fontsize_col = 6, height = 6, width = 10, filename = "outputs/1_atlas/2A_refatlas/PropPlot_l3_celltype_HSPC.png"
)


