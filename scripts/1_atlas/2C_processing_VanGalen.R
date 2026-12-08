library(Seurat)
library(AUCell)
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

seuVG <- readRDS("outputs/1_atlas/2B_RefNDis/inteMapq/mapq_VanGalen19.rds")
marker_res <- fread("outputs/1_atlas/2A_refatlas/L3_refatlas_CTmarker_MAST_res.txt")
colL3 <- c(
  "#dda0dd","#4682b4","#556b2f","#7b68ee",
  "#87cefa","#D85D7E","#f4a460",
  "#008080","#00fa9a","#FF7900", "#48B789","#9D4C8F",
  "#F4C542","#E35A5A","#A34F6B","#ffc0cb",
  "#dc143c","#800080","#0000ff","#3cb371","#1e90ff","#9acd32",
  "#00ff00","#ffa07a","#7453AB","#AA6D8E","#57A361","#cb16ff",
  "#964B02","#6CB0B7","#5283B1","#7fffd4","#8fbc8f")



DimPlot(seuVG, group.by = "CellType")
DimPlot(seuVG, group.by = "predicted.l3_celltype")

topX_gene = marker_res[p_val_adj < 0.05][order(-avg_log2FC)][,.SD[1:50], by = "cluster"]

gene_list <- split(topX_gene[["gene"]], topX_gene[["cluster"]])

# Module Score
seuVG = AddModuleScore(seuVG, features = gene_list, name = "MAST_ModuleScore_")
names(seuVG@meta.data)[grep("MAST_ModuleScore_", names(seuVG@meta.data))] <- paste0(names(gene_list),"_MAST_ModuleScore")
# AUCell
cells_rankings <- AUCell_buildRankings(seuVG@assays$RNA$counts)
AUCell = AUCell_calcAUC(gene_list, cells_rankings)

for(i in names(gene_list)){
  seuVG[[paste0(i,"_MAST_AUCell")]]= AUCell@assays@data$AUC[i,]
}

saveRDS(seuVG, file ="outputs/1_atlas/2C_validations/seuVG.rds")

impGenes    <- c("CD34","MKI67","TOP2A")
impGeneHspc <- c("CRHBP","AVP","C1QTNF4","MPO","AZU1","ELANE",
                 "ACY3","PRSS2","DNTT","JCHAIN","VPREB1","CD3E","CD7",
                 "MYCT1","APOC1","GP9","ITGA2B","CSF2RA","HDC","CLC")
impGeneLyb  <- c("VPREB1","MME","CD69","CD19","MS4A1",
                 "TCL1A","FCER2","TNFRSF13B","ARHGAP24","TNFRSF17")
impGeneLyt  <- c("CD3E","CD4","CCR7","LEF1",# "IL17RA",
                 "FOXP3","TNFRSF4","CCR6","KLRB1",
                 "CD8A","CD8B","GZMK","GZMB","IFIT1","IFIT3","ISG15",
                 "GNLY","SPINK2","KIT","XCL1","TNFRSF18","AREG",
                 "KLRC1","NCAM1","FCGR3A","KLRC2")
impGeneMer  <- c("APOC1","MIF","CNRIP1","CTSE","RHCE","TSPO",
                 "HBG1","HBG2","PPBP","GP1BA","PBX1")
impGeneMye  <- c("IRF7","JCHAIN","STMN1","AXL","CD1C","ENHO",
                 "FCER1A","CLEC9A","BATF3","CLEC10A",
                 "ITGAM","CD14","FCGR3A","CX3CR1",
                 "CD93","CP","SPP1","RNASE1","MARCO")

DotPlot(seuVG, group.by = "predicted.l3_celltype", features = unique(c(
  impGenes,impGeneHspc,impGeneMye,impGeneMer,impGeneLyb,impGeneLyt))) + 
  #geom_hline(yintercept = c(24.5,42.5,64.5,88.5), color = "blue") + 
  geom_vline(xintercept = c(3.5,23.5,41.5,51.5,60.5), color = "blue") + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) + 
  scale_color_distiller(palette = "RdYlBu")


p1 = DimPlot(seuVG, group.by = "predicted.l3_celltype", cols = colL3, label = F)  + 
  guides(color = guide_legend(override.aes = list(size=4), ncol=2)) + coord_fixed()
p2 = FeaturePlot(seuVG, features = "predicted.l3_celltype.score") + scale_color_distiller(palette = "RdYlBu") + coord_fixed()
p1+p2


p3 = DimPlot(seuVG, group.by = "PredictionRF2", label = F)  + 
  guides(color = guide_legend(override.aes = list(size=4), ncol=2)) + coord_fixed()
p4 = DimPlot(seuVG, group.by = "orig.ident", label = F)  + 
  guides(color = guide_legend(override.aes = list(size=4), ncol=2)) + coord_fixed()
p3+p4


p5 = DimPlot(seuVG, group.by = "CellType", cols = colL3, label = F)  + 
  guides(color = guide_legend(override.aes = list(size=4), ncol=2)) + coord_fixed()
p1+p5


DotPlot(seuVG, group.by = "predicted.l3_celltype", features = paste0(levels(seuVG$predicted.l3_celltype),"_MAST_ModuleScore"))+
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
DotPlot(seuVG, group.by = "CellType", features = paste0(levels(seuVG$predicted.l3_celltype),"_MAST_ModuleScore"))+
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

seuVG$og_celltype = seuVG$CellType
seuVG$og_celltype[seuVG$og_celltype == ""] = "Unknown"
seuVG$og_celltype = factor(seuVG$og_celltype, levels = c("HSC","HSC-like","Prog","Prog-like","GMP","GMP-like",
                                                         "ProMono","ProMono-like", "pDC", "cDC","cDC-like", "Mono", "Mono-like",
                                                         "earlyEry", "lateEry","ProB", "B", "Plasma", 
                                                         "CTL","T","NK","Unknown"))

DotPlot(seuVG, group.by = "og_celltype", features = paste0(levels(seuVG$predicted.l3_celltype),"_MAST_ModuleScore"))+
  scale_x_discrete(labels = function(x) gsub("_MAST_ModuleScore", "_Score", x))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) & scale_color_distiller(palette = "RdYlBu")


DotPlot(seuVG, group.by = "og_celltype", features = paste0(levels(seuVG$predicted.l3_celltype),"_MAST_AUCell"))+
  scale_x_discrete(labels = function(x) gsub("_MAST_AUCell", "_AUCell", x))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) & scale_color_distiller(palette = "RdYlBu")



ggOut = list()
for(ct in names(seuMerge@misc$colL3)){
  seu_VGctrl = AddModuleScore(seu_VGctrl, features = list(topX_gene[cluster == ct]$gene), name = paste0(ct,"_MAST"))
  p = FeaturePlot(seu_VGctrl, features = paste0(ct,"_MAST1"), order = T) & scale_color_distiller(palette = "RdYlBu")
  ggOut[[ct]] = p
}
ggsave(wrap_plots(ggOut, ncol = 7, guides = 'collect'), width=30, height=30, limitsize = FALSE,
       file="outputs/1_atlas/dev/L3_MAST_ModuleScore_allcells_VGctrl.png")

## VG disease only object ----
seu_VGdis <- subset(seuMerge, disease == "AML" & study == "VanGalen19")
seu_VGdis <- RunUMAP(seu_VGdis, dims = 1:50)
p1 = DimPlot(seu_VGdis, group.by = "l3_celltype", cols = colL3, label = F)  + 
  guides(color = guide_legend(override.aes = list(size=4), ncol=2)) + coord_fixed()
p2 = FeaturePlot(seu_VGdis, features = "predicted.l3_celltype.score") + scale_color_distiller(palette = "RdYlBu") + coord_fixed()
p1+p2

ggOut = list()
for(ct in names(seuMerge@misc$colL3)){
  seu_VGdis = AddModuleScore(seu_VGdis, features = list(topX_gene[cluster == ct]$gene), name = paste0(ct,"_MAST"))
  p = FeaturePlot(seu_VGdis, features = paste0(ct,"_MAST1"), order = T) & scale_color_distiller(palette = "RdYlBu")
  ggOut[[ct]] = p
}
#ggsave(wrap_plots(ggOut, ncol = 7, guides = 'collect'), width=30, height=30, limitsize = FALSE, file="outputs/1_atlas/dev/L3_MAST_ModuleScore_allcells_VGdis.png")