library(Seurat)
library(data.table)
library(dplyr)
library(scater)
library(MAST)

# Lineage 
seuCtrl <- readRDS("outputs/1_atlas/2A_refatlas/atlasHealthyRef_L3annot.rds")

seuCtrl$LIN = NA
seuCtrl$LIN[which(seuCtrl$l3_celltype %in% names(seuCtrl@misc$colL3)[1:8])] = "HSPC"
seuCtrl$LIN[which(seuCtrl$l3_celltype %in% names(seuCtrl@misc$colL3)[9:15])] = "Myeloid"
seuCtrl$LIN[which(seuCtrl$l3_celltype %in% names(seuCtrl@misc$colL3)[16:18])] = "Erythroid"
seuCtrl$LIN[which(seuCtrl$l3_celltype %in% names(seuCtrl@misc$colL3)[20:22])] = "B_cell"
seuCtrl$LIN[which(seuCtrl$l3_celltype %in% names(seuCtrl@misc$colL3)[23:33])] = "T_NK"

seuCtrl <- subset(seuCtrl, LIN %in% c("HSPC","Myeloid","Erythroid","B_cell","T_NK"))

Idents(seuCtrl) <- seuCtrl$LIN
# higher cutoff for easier computation
res_MAST <- FindAllMarkers(seuCtrl,logfc.threshold = 1,
                      test.use = "MAST",
                      min.pct = 0.1, assay = "RNA")
fwrite(res_MAST, "outputs/1_atlas/2A_refatlas/Lin_refatlas_CTmarker_MAST_res.txt")

rm(res_MAST);gc()

res_wilcox <- FindAllMarkers(seuCtrl,logfc.threshold = 0.1,
                             test.use = "wilcox",
                             min.pct = 0.01, assay = "RNA")
fwrite(res_wilcox, "outputs/1_atlas/2A_refatlas/Lin_refatlas_CTmarker_wilcox_res.txt")
rm(res_wilcox);gc()

# # L3
# seuCtrl <- readRDS("outputs/1_atlas/2A_refatlas/atlasHealthyRef_L3annot.rds")
# library(MAST)
# Idents(seuCtrl) <- seuCtrl$l3_celltype
# # higher cutoff for easier computation
# res_MAST <- FindAllMarkers(seuCtrl,logfc.threshold = 1,
#                       test.use = "MAST",
#                       min.pct = 0.1, assay = "RNA")
# fwrite(res_MAST, "outputs/1_atlas/2A_refatlas/L3_refatlas_CTmarker_MAST_res.txt")
# 
# rm(res_MAST);gc()
# 
# res_wilcox <- FindAllMarkers(seuCtrl,logfc.threshold = 0.1,
#                              test.use = "wilcox",
#                              min.pct = 0.01, assay = "RNA")
# fwrite(res_wilcox, "outputs/1_atlas/2A_refatlas/L3_refatlas_CTmarker_wilcox_res.txt")
# rm(res_wilcox);gc()
# 
# 
# 
# # L2
# Idents(seuCtrl) <- seuCtrl$l2plus_celltype
# # higher cutoff for easier computation
# res_MAST <- FindAllMarkers(seuCtrl,logfc.threshold = 1,
#                            test.use = "MAST",
#                            min.pct = 0.1, assay = "RNA")
# fwrite(res_MAST, "outputs/1_atlas/2A_refatlas/L2plus_refatlas_CTmarker_MAST_res.txt")
# 
# rm(res_MAST);gc()
# 
# res_wilcox <- FindAllMarkers(seuCtrl,logfc.threshold = 0.1,
#                              test.use = "wilcox",
#                              min.pct = 0.01, assay = "RNA")
# fwrite(res_wilcox, "outputs/1_atlas/2A_refatlas/L2plus_refatlas_CTmarker_wilcox_res.txt")
# rm(res_wilcox);gc()
# 
# 
# # END OF MARKER GENE FILE ----
