# 2024 Sep 12
rm(list = ls())
library(data.table)
library(stringr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(Seurat)
#library(reticulate)
#os <- import("os")
#py_run_string("r.os.environ['OMP_NUM_THREADS'] = '4'")
#plan("sequential")
options(future.globals.maxSize = 50000 * 1024^2)
if(!dir.exists("outputs/1_atlas/2A_refatlas/annotCtrlPlot")){dir.create("outputs/1_atlas/2A_refatlas/annotCtrlPlot")}



### Start IO ######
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

seu <- readRDS("outputs/1_atlas/2A_refatlas/atlasHealthyRef.rds")
assignL1 = fread("inputs/ctrlAtlasL1annot.txt")
assignL2 = fread("inputs/ctrlAtlasL2annot.txt")
seu$seurat_clusters = NULL
seu$full_res.2 = seu$integrated_snn_res.2
seu$full_res.2 = factor(paste0("full", str_pad(as.character(
  seu$full_res.2), width = 2, pad = "0")))
seu$integrated_snn_res.2 = NULL; seu$integrated_snn_res.5 = NULL
# prevMeta <- readRDS("~/projects/scBMrebuild/0procData/prevAtlasMeta.rds")
# remap = rep("nil", ncol(seu)); names(remap) = colnames(seu)
# remap[rownames(prevMeta)] = as.character(prevMeta$l2plus_celltype)
# seu$prevL2 <- factor(remap, levels = c(levels(prevMeta$l2plus_celltype),"nil"))



### Further subcluster full41,full47,full49,full50 #####
seu$full_res.2.split = as.character(seu$full_res.2)
for(i in c("full36","full41","full47","full49","full50")){
  seuSub <- subset(seu, subset = full_res.2 == i)
  # seuSub <- RunPCA(seuSub, verbose = F)
  seuSub <- FindNeighbors(seuSub, dims = 1:50, verbose = F)
  seuSub <- FindClusters(seuSub, res = 2, verbose = F)
  seuSub$integrated_snn_res.2 = letters[as.numeric(seuSub$integrated_snn_res.2)]
  for(iSubClust in sort(unique(seuSub$integrated_snn_res.2))){
    tmpIdx = colnames(seuSub[,seuSub$integrated_snn_res.2 == iSubClust])
    seu@meta.data[tmpIdx,"full_res.2.split"] = paste0(i, iSubClust)
  }
}

print("Assign L1 starts -----")

# DELETE ----
# seuNew <- readRDS("outputs/1_atlas/2A_refatlas/atlasHealthyRef.rds")
# setdiff(seuNew$integrated_snn_res.2, seuOld$integrated_snn_res.2) # character(0)
# 
# 
# identical(seuNew@assays$integrated$data,seuOld@assays$integrated$data) # FALSE
# all.equal(seuNew@assays$integrated$data,seuOld@assays$integrated$data) # TRUE
# 
# na_cells <- names(which(is.na(seu_xy$full_res.2.split) == TRUE))
# p1 <- DimPlot(seuNew, cells.highlight = na_cells, raster = FALSE)
# p2 <- DimPlot(seuOld, cells.highlight = na_cells, raster = FALSE)
# p1+p2



### Assign L1: full / hspc / lyb / lyt / mer / mye #####
# Auto annot using prevL2, delete in final manuscript
# oupAuto <- data.table(prop.table(table(seu$prevL2, seu$full_res.2.split)[-55,], margin = 2))
# oupAuto <- oupAuto[, .SD[which.max(N)], by = "V2"]
# oupAuto$V1 <- factor(oupAuto$V1, levels = levels(seu$prevL2))
# oupAuto[order(V1)]
remap = assignL1$full_res.2.l1annot
names(remap) = assignL1$full_res.2.split
seu$full_res.2.l1annot <- as.character(remap[seu$full_res.2.split])
seu$full_res.2.split   <- factor(seu$full_res.2.split, levels = 
                                   assignL1[order(order)]$full_res.2.split)
p1 <- DotPlot(seu, group.by = "full_res.2.split", features = unique(c(
  impGenes,impGeneHspc,impGeneMye,impGeneMer,impGeneLyb,impGeneLyt))) + 
  geom_hline(yintercept = c(24.5,42.5,64.5,88.5), color = "blue") + 
  geom_vline(xintercept = c(3.5,23.5,41.5,51.5,60.5), color = "blue") + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) + 
  scale_color_distiller(palette = "RdYlBu")
ggsave(p1, height = 16, width = 20, 
       file = "outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL1_annotDotPlot.png")
p2 <- DimPlot(seu, group.by = "full_res.2.l1annot", raster = F, label = T,
              cols = brewer.pal(8, "Set1")) + NoLegend()
p3 <- DimPlot(seu, group.by = "full_res.2.split", raster = F, label = T) + NoLegend()
ggsave(p2 + p3, height = 8, width = 14, 
       file = "outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL1_annotUMAP.png")



### Subcluster each compartment #####
# oupAutoAll = data.table()
oupClustL2 = data.table()
subclustL2 = c("hspc22","hspc25","lyb31","lyb14","mer12",
               "lyt42","lyt19","lyt25","lyt16")
for(iComp in c("hspc","lyb","lyt","mer","mye")){
  ## Subset first
  seuSub <- subset(seu, subset = full_res.2.l1annot == iComp)
  seuSub <- RunPCA(seuSub, verbose = F)
  seuSub <- RunUMAP(seuSub, dims = 1:50, verbose = FALSE)
  seuSub <- FindNeighbors(seuSub, dims = 1:50, verbose = F)
  seuSub <- FindClusters(seuSub, res = 2, verbose = F)
  ## Update cluster names
  seuSub$comp_res.2 = seuSub$integrated_snn_res.2
  seuSub$comp_res.2 = factor(paste0(iComp, str_pad(as.character(
    seuSub$comp_res.2), width = 2, pad = "0")))
  ## Further subcluster
  tmpSub <- subclustL2[subclustL2 %in% unique(seuSub$comp_res.2)]
  seuSub$comp_res.2.split = as.character(seuSub$comp_res.2)
  if(length(tmpSub) > 0){
    for(i in tmpSub){
      seuSubSub <- subset(seuSub, subset = comp_res.2 == i)
      seuSubSub <- FindNeighbors(seuSubSub, dims = 1:50, verbose = F)
      seuSubSub <- FindClusters(seuSubSub, res = 2, verbose = F)
      seuSubSub$integrated_snn_res.2 = letters[as.numeric(seuSubSub$integrated_snn_res.2)]
      for(iSubClust in sort(unique(seuSubSub$integrated_snn_res.2))){
        tmpIdx = colnames(seuSubSub[,seuSubSub$integrated_snn_res.2 == iSubClust])
        seuSub@meta.data[tmpIdx,"comp_res.2.split"] = paste0(i, iSubClust)
      }
    }
  }
  ## Auto annot L2
  # seuSub@meta.data[seuSub$prevL2 %in% names(which(table(seuSub$prevL2) <= 10)), "prevL2"] = "nil"
  # p1 <- DimPlot(seuSub, group.by = "comp_res.2.split", label = T, raster = F) + NoLegend()
  # p2 <- DimPlot(seuSub, group.by = "prevL2", label = T, raster = F) + NoLegend()
  # ggsave(p1 + p2, width = 18, height = 10, 
  #        file = paste0("outputs/1_atlas/2B_annotCtrlPlot/atlasL1_", iComp, "_umap.png"))
  # oupAuto <- data.table(prop.table(table(seuSub$prevL2, seuSub$comp_res.2.split)[-55,], margin = 2))
  # oupAuto <- oupAuto[, .SD[which.max(N)], by = "V2"]
  # oupAuto$V1 <- factor(oupAuto$V1, levels = levels(seu$prevL2)); oupAuto$comp = iComp
  # oupAutoAll = rbindlist(list(oupAutoAll, oupAuto[order(V1)]))
  # seuSub$comp_res.2.split <- factor(seuSub$comp_res.2.split, levels = c(
  #   oupAuto[order(V1)]$V2, setdiff(unique(seuSub$comp_res.2.split),oupAuto[order(V1)]$V2)))
  
  ## Append oupClustL2
  remap = assignL2$l2plus_celltype; names(remap) = assignL2$comp_res.2.split
  seuSub$l2plus_celltype <- as.character(remap[seuSub$comp_res.2.split])
  remap = assignL2$l1_celltype; names(remap) = assignL2$comp_res.2.split
  seuSub$l1_celltype <- as.character(remap[seuSub$comp_res.2.split])
  seuSub$comp_res.2.split <- factor(seuSub$comp_res.2.split, levels = assignL2[
    grep(iComp, comp_res.2.split)][order(order)]$comp_res.2.split)
  tmpOut = data.table(cellID = rownames(seuSub@meta.data),
                      comp_res.2.split = seuSub$comp_res.2.split,
                      l2plus_celltype  = seuSub$l2plus_celltype,
                      l1_celltype      = seuSub$l1_celltype)
  oupClustL2 = rbindlist(list(oupClustL2, tmpOut))
  
  p1 <- DimPlot(seuSub, group.by = "comp_res.2.split", label=T, raster=F)
  p2 <- DimPlot(seuSub, group.by = "l2plus_celltype",  label=T, raster=F)
  ggsave(p1 + p2 & NoLegend(), width = 18, height = 10, 
         file = paste0("outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL1_", iComp, "_umap.png"))
  p3 <- DotPlot(seuSub, group.by = "comp_res.2.split", features = unique(c(
    impGenes,impGeneHspc,impGeneMye,impGeneMer,impGeneLyb,impGeneLyt))) + 
    geom_vline(xintercept = c(3.5,23.5,41.5,51.5,60.5), color = "blue") + 
    scale_color_distiller(palette = "RdYlBu") + theme_linedraw(base_size = 12) + 
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
  ggsave(p3, width = 18, height = 14, file = 
           paste0("outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL1_", iComp, "_dotplot.png"))
}
# fwrite(oupAutoAll, file = "outputs/oupAutoL2.txt")
### EXTRA CODE FOR VISUALISATION
# idx <- rownames(seuSub@meta.data)[seuSub$comp_res.2.split == "lyt42j"]
# p3 <- DimPlot(seu, cells.highlight = idx, raster = F)
# DimPlot(seu, group.by = "prevL2", raster = F, label = T) + NoLegend()



### Apply l2plus_celltype annotation to full atlas
oupClustL2$cellID = factor(oupClustL2$cellID, levels = colnames(seu))
oupClustL2 <- oupClustL2[order(cellID)]
if(all.equal(as.character(oupClustL2$cellID), colnames(seu))){
  seu$l2plus_celltype <- factor(oupClustL2$l2plus_celltype, levels = 
                                  unique(assignL2[order(order)]$l2plus_celltype))
  seu$l1_celltype     <- factor(oupClustL2$l1_celltype, levels = c(
    "HSPC","Myeloid","MegaEry","LympB","LympTNK"))
  seu$study <- factor(seu$study, levels = unique(seu$study))
}
seu@misc$colStudy = c(brewer.pal(3,"Pastel2"), brewer.pal(3, "Dark2"))
names(seu@misc$colStudy) = levels(seu$study)
seu@misc$colL2plus = c(
  "#dda0dd","#00ced1","#4682b4","#556b2f","#7b68ee","#9E7C5A","#f0e68c",
  "#d4af37","#87cefa","#FF5733","#D85D7E","#228b22","#9C6FA4","#f4a460",
  "#8b4513","#008080","#808000","#FF7900","#00fa9a","#ba55d3","#48B789",
  "#deb887","#9D4C8F","#F4C542","#E35A5A","#A34F6B","#ffc0cb","#b03060",
  "#dc143c","#800080","#0000ff","#483d8b","#3cb371","#1e90ff","#f4B942",
  "#9acd32","#00ff00","#ffa07a","#7453AB","#AA6D8E","#57A361","#cb16ff",
  "#964B02","#6CB0B7","#5283B1","#7fffd4","#C691D0","#8fbc8f","#EFAF4E")
names(seu@misc$colL2plus) = levels(seu$l2plus_celltype)
seu@misc$colL1 = c("#dda0dd","#4682b4","#556b2f","#cd5c5c","#7b68ee")
names(seu@misc$colL1) = levels(seu$l1_celltype)

p1 <- DimPlot(seu, group.by="l2plus_celltype", label=T, raster=F, cols=seu@misc$colL2plus)
p2 <- DimPlot(seu, group.by="study",           label=T, raster=F, cols=seu@misc$colStudy)
ggsave(p1 + p2 & NoLegend(), width = 18, height = 10, 
       file = "outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL2annot_umap.png")

p <- DotPlot(seu, group.by = "l2plus_celltype", features = unique(c(
  impGenes,impGeneHspc,impGeneMye,impGeneMer,impGeneLyb,impGeneLyt))) + 
  geom_vline(xintercept = c(3.5,23.5,41.5,51.5,60.5), color = "blue") + 
  scale_color_distiller(palette = "RdYlBu") + theme_linedraw(base_size = 12) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
ggsave(p, width = 18, height = 10, 
       file = "outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL2annot_DotPlot.png")

### Save RDS object
Idents(seu) <- seu$l2plus_celltype
saveRDS(seu, file = "outputs/1_atlas/2A_refatlas/atlasHealthyRef_L2annot.rds")



#### Creating l3 celltype for label transfer 
seu$l3_celltype = as.character(seu$l2plus_celltype)
seu$l3_celltype[which(seu$l3_celltype %in% c("HSC","HSC-LMPP", "HSC-MEP"))] = "HSC"
seu$l3_celltype[which(seu$l3_celltype %in% c("LMPP","CDP"))] = "LMPP" 
seu$l3_celltype[which(seu$l3_celltype %in% c("MEP","MKP","ERP"))] = "MEP"
seu$l3_celltype[which(seu$l3_celltype %in% c("ProB", "ProBcycling","PreB"))] = "ProB"
seu$l3_celltype[which(seu$l3_celltype %in% c("CLP", "PreT","PreProB"))] = "CLP"
seu$l3_celltype[which(seu$l3_celltype %in% c("GMP", "GMPcycling"))] = "GMP"

seu$l3_celltype[which(seu$l3_celltype %in% c("ASDC", "pDC"))] = "pDC"
seu$l3_celltype[which(seu$l3_celltype %in% c("cDC1", "cDC2"))] = "cDC"
seu$l3_celltype[which(seu$l3_celltype %in% c("CD56NK","KIT+NK"))] = "CD56NK"
seu$l3_celltype[which(seu$l3_celltype %in% c("MidEry", "LateEry"))] = "Ery"
seu$l3_celltype[which(seu$l3_celltype %in% c("NaiveB", "MemB"))] = "B"
seu$l3_celltype[which(seu$l3_celltype %in% c("CD16NK", "NKadaptive"))] = "CD16NK"




seu@misc$colL3 = c(
  "#dda0dd","#4682b4","#556b2f","#7b68ee",
  "#87cefa","#D85D7E","#f4a460",
  "#008080","#00fa9a","#FF7900", "#48B789","#9D4C8F",
  "#F4C542","#E35A5A","#A34F6B","#ffc0cb",
  "#dc143c","#800080","#0000ff","#3cb371","#1e90ff","#9acd32",
  "#00ff00","#ffa07a","#7453AB","#AA6D8E","#57A361","#cb16ff",
  "#964B02","#6CB0B7","#5283B1","#7fffd4","#8fbc8f")
names(seu@misc$colL3) = c("HSC"       , "LMPP"  , "CMP"     , "CLP"       , 
                          "ProB"      , "MEP"   , "EOBM"    ,   
                          "GMP"       , "pre-pDC", "pre-mDC", "pDC"   , "cDC"     , 
                          "CD14Mono"  , "CD16Mono", "Macrophage", "EarlyEry"  ,
                          "Ery"       , "Platelet"  , "Stromal"   , "TransB"    , "B" , "PlasmaB"    ,
                          "CD4Naive"  , "CD4Mem"      , "CD4Treg" , "gdT"       , "MAIT"      ,"CD8Naive",   
                          "GZMK+CD8Eff", "GZMB+CD8Eff", "CD56NK"  , "CD16NK" ,  "NKcycling")

seu$l3_celltype = factor(seu$l3_celltype, levels = names(seu@misc$colL3) )

p1 <- DimPlot(seu, group.by="l3_celltype", label=T, raster=F, cols=seu@misc$colL3) + coord_fixed()
ggsave(p1 , width = 12, height = 10, 
       file = "outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL3_umap.png")

saveRDS(seu, file = "outputs/1_atlas/2A_refatlas/atlasHealthyRef_L3annot.rds")








# ### Additional subsetting and plot UMAP
# # Subset HSPC
# seuSub <- subset(seu, subset = l1_celltype == "HSPC")
# seuSub <- RunPCA(seuSub, verbose = FALSE)
# seuSub <- RunUMAP(seuSub, dims = 1:50, n.neighbors = 50, 
#                   verbose = FALSE, return.model = TRUE)
# p1 <- DimPlot(seuSub, group.by="l2plus_celltype", label=T, raster=F, 
#               cols=seu@misc$colL2plus) + ggtitle("HSPC compartment")
# seuSub$l2plus_celltype <- factor(seuSub$l2plus_celltype)
# Idents(seuSub) <- seuSub$l2plus_celltype
# saveRDS(seuSub, file = "outputs/1_atlas/2A_refatlas/atlasL2hspc.rds")
# # Subset HSPC-ProB+Myeloid
# seuSub <- subset(seu, subset = l1_celltype %in% c("HSPC","Myeloid"))
# seuSub <- subset(seuSub, subset = l2plus_celltype %in% c("PreProB","ProBcycling","ProB"), invert = T)
# seuSub <- subset(seuSub, subset = l2plus_celltype %in% c("HSC-MEP","MEP","MKP","ERP","EOBM"), invert = T)
# seuSub <- RunPCA(seuSub, verbose = F)
# seuSub <- RunUMAP(seuSub, dims = 1:50, n.neighbors = 50, 
#                   verbose = FALSE, return.model = TRUE)
# p2 <- DimPlot(seuSub, group.by="l2plus_celltype", label=T, raster=F, 
#               cols=seu@misc$colL2plus) + ggtitle("HSPC + Myeloid")
# ggsave(p1 + p2 & NoLegend(), width = 18, height = 10, 
#        file = "outputs/1_atlas/2A_refatlas/annotCtrlPlot/atlasL2annot_umap_extra.png")
# 
# 
# ### Make subcompartment
# # Subset Non-T
# seuSub <- subset(seu, subset = l1_celltype != "LympTNK")
# seuSub <- RunPCA(seuSub, verbose = FALSE)
# seuSub <- RunUMAP(seuSub, dims = 1:50, n.neighbors = 50, 
#                   verbose = FALSE, return.model = TRUE)
# p1 <- DimPlot(seuSub, group.by="l2plus_celltype", label=T, raster=F, 
#               cols=seu@misc$colL2plus) + ggtitle("Non-T compartment")
# seuSub$l2plus_celltype <- factor(seuSub$l2plus_celltype)
# Idents(seuSub) <- seuSub$l2plus_celltype
# saveRDS(seuSub, file = "outputs/1_atlas/2A_refatlas/atlasL2nonT.rds")
# # Subset T&NK
# seuSub <- subset(seu, subset = l1_celltype == "LympTNK")
# seuSub <- RunPCA(seuSub, verbose = FALSE)
# seuSub <- RunUMAP(seuSub, dims = 1:50, n.neighbors = 50, 
#                   verbose = FALSE, return.model = TRUE)
# p2 <- DimPlot(seuSub, group.by="l2plus_celltype", label=T, raster=F, 
#               cols=seu@misc$colL2plus) + ggtitle("Non-T compartment")
# seuSub$l2plus_celltype <- factor(seuSub$l2plus_celltype)
# Idents(seuSub) <- seuSub$l2plus_celltype
# saveRDS(seuSub, file = "outputs/1_atlas/2A_refatlas/atlasL2tnk.rds")
# ggsave(p1 + p2 & NoLegend(), width = 18, height = 10, 
#        file = "outputs/1_atlas/2A_refatlas/atlasL2annot_umap_nonTnk.png")
# 
# 
# 
# ### Calculate marker genes
# DefaultAssay(seu) <- "RNA"
# res <- FindAllMarkers(seu, logfc.threshold = 1, min.pct = 0.1, only.pos = TRUE,
#                       assay = "RNA", test.use = "wilcox")
# resDT <- data.table(res)
# resDT <- resDT[p_val_adj<0.05][order(cluster, -avg_log2FC)]
# fwrite(resDT, file = "outputs/1_atlas/2A_refatlas/atlasL2annot_markers.txt")
