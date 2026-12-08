rm(list = ls())
library(Seurat)
library(ggplot2)
library(data.table)
seu <- readRDS("outputs/1_atlas/1A_SeuObj/Hay18_seu.rds")
table(seu$l2_celltype)

# single out the HSPC compartment 
Idents(seu) <- factor(seu$l1_celltype_manual)
seu_HSPC <- subset(seu, idents = "HSPC")
seu_rest <- subset(seu, idents = "HSPC", invert = T)

# Downsample the non-HSPCs with Leverage score
seu <- LeverageScore(seu, seed = 42, verbose = TRUE, nsketch = 5000)
seu_HSPC <- subset(seu, idents = "HSPC")
seu_rest <- subset(seu, idents = "HSPC", invert = T)
tmp = sample(colnames(seu_rest), size = 70000, prob = seu_rest$leverage.score)
seu_subrest <- seu_rest[,tmp]

# combine back the HSPCs and the downsampled cells
seu_final <- seu[,c(colnames(seu_HSPC), tmp)]

saveRDS(seu_final, file = "outputs/1_atlas/1A_SeuObj/Hay18_seu_trimmed.rds")

# https://github.com/satijalab/seurat/blob/seurat5/R/sketching.R


tmp1 = table(seu@meta.data[tmp,"l2_celltype"]) # count nCell for leverage sampling 
tmp2 = table(seu$l2_celltype)
#tmp2 = table(seu_final@meta.data[tmp,"l2_celltype"])
tmp3 = table(seu_HSPC$l2_celltype)
tmp1 = c(tmp1,tmp3) # add back HSPC counts to trimmed/leverage sampled data

tmp = cbind(tmp1, tmp2[names(tmp1)])
colnames(tmp) = c("subsetted","og")
tmp
