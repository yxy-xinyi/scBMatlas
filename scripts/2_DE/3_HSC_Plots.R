library(Seurat)
library(ggplot2)
library(dplyr)
library(ggsignif)

seuHSPC <- readRDS("outputs/2_DE/seuHSPC_processed.rds")

seuHSC = subset(seuHSPC, l3_celltype == "HSC")
seuHSC$SIG_sigHSC_AUCell
seuHSC$moldis
seuHSC@misc$orderMolDis

set.seed(42)
seuHSC <- RunUMAP(seuHSC, reduction = "pca", min.dist = 0.3, spread = 1.2, n.neighbors = 50, seed.use = 42, dims = 1:10)
seuHSC_sub <- subset(seuHSC, moldis %in% c("EOBM.AML","Lym.CML","Mye.CMML","Ery.MDS","Ery.CMML"), invert = T)

seuHSC_sub$moldis = factor(seuHSC_sub$moldis, levels = c("ctrl",seuHSC@misc$orderMolDis[-17]))
seuHSC$is_ctrl = "disease"; seuHSC$is_ctrl[seuHSC$moldis == "ctrl"] = "ctrl"
seuHSC$is_ctrl = factor(seuHSC$is_ctrl, levels = c("disease","ctrl"))
DimPlot(seuHSC, group.by = "moldis", split.by = "is_ctrl", pt.size = 0.8, shuffle = T, cols = seuHSC@misc$colMolDis, raster = F) & coord_fixed()
saveRDS(seuHSC, file = "outputs/2_DE/seuHSC_processed.rds")
