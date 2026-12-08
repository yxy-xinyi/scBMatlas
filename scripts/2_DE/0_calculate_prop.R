# This script attempts to understand cell type proportion differences
# Raw proportion is not used as it is bounded by 1 and does not capture non-linear pattern well.
# CLR normalization is applied before lineage score calculations.

# Prepare packages 
library(Seurat)
library(data.table)
library(compositions)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# Prepare Inputs ----
# the full atlas with all cell types and ambiguously annotated samples removed 
seu <- readRDS("outputs/1_atlas/2B_RefNDis/seuMerge_DN.rds")
# More visually pleasing disease color palette!!!
colDisease = c("#E8D4C0", "#58D858", "#88A040", "#D8A0D8", 
               "#FF8C00",   "#C84090", "#E04040",  "#C85858",
               "#E6C820", "#4090E6", "#5070D8", "#3850C8", 
               "#00B8C8", "#303080", "#206880")
names(colDisease) = c("ctrl","BALLdn","MM","CMML",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")
seu@misc$colDisease = colDisease


### Remove samples that do not have clinical annotations 
noClinAnnot = c("Krishnan23-mbcCML-F39-P763",# fake mbc, blast due to non-compliance 
                # Lasry samples without clinical annotation from the paper
                "Lasry23-AML-M67-AML0102","Lasry23-AML-M42-AML0134","Lasry23-AML-F78-AML1133","Lasry23-AML-F74-AML2975"
) 
seu = subset(seu, orig.ident %in% noClinAnnot, invert = T)
# One Lasry sample with weird naming due to some unknown reason
seu$orig.ident[which(seu$orig.ident == "Lasry23-pedAML-M-AML073")] = "Lasry23-pedAML-MNA-AML073"

seuDis = subset(seu, disease != "ctrl")
seuHSPC = subset(seu, l3_celltype %in% levels(seu$l3_celltype)[c(1:8)])
seuHSPC_Dis = subset(seuHSPC, disease != "ctrl")

custom_clr = function(x) {
  return(log1p(x =  x / (expm1(x = sum(log1p(x = x[x > 0]), na.rm = TRUE) / length(x = x)))))
}

# Cell Type Proportion Plots ----
## Just prop plots ----
# generate base data seuHSPC for proportion stack plot
tmp = unique(paste0(seuHSPC$orig.ident,"_", seuHSPC$disease))
sample_disease_map = tstrsplit(tmp,"_")[[2]]; names(sample_disease_map) = tstrsplit(tmp,"_")[[1]]
sample_disease_map = sample_disease_map[unique(seuHSPC$orig.ident)]

ggData = data.table(seuHSPC@meta.data)
ggData$l3_celltype = factor(ggData$l3_celltype)
ggData = prop.table(table(ggData$orig.ident, ggData$l3_celltype), margin = 1) # use counts
outDT1 <- as.data.table(ggData)
colnames(outDT1) = c("sample","celltype","raw_prop")

clr_ggData = apply(ggData, MARGIN = 1, FUN= custom_clr)
outDT2 = as.data.table(t(clr_ggData), keep.rownames = "sample")
outDT2 <- melt(outDT2, id.vars = "sample", variable.name = "celltype", value.name = "clr_prop")
outDT = merge(outDT1, outDT2, by = c("sample", "celltype"))
outDT$disease = sample_disease_map[outDT$sample]

fwrite(outDT, file = "outputs/2_DE/seuHSPC_prop.txt")
