rm(list=ls())
library(Seurat)
library(data.table)
library(Matrix)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(viridis)
library(reticulate)
options(future.globals.maxSize = 4000 * 1024^2)
os <- import("os")
py_run_string("r.os.environ['OMP_NUM_THREADS'] = '20'")

# setwd() removed: run all scripts from the scBMatlas root

### Setup color palette and plot positions
inpSCIB = fread("inputs/scib.txt")
inpStudy = c("Hay18","Oetjen18","Luecken21a","Luecken21b")


if(!dir.exists("outputs/1_atlas/1B_preIntBenchmark"))
  dir.create("outputs/1_atlas/1B_preIntBenchmark")



### 1. Plot python based methods
seu <- readRDS("outputs/1_atlas/1B_preIntBenchmark/seu_harmony_2k.rds")
sc <- import("scanpy")

## Start looping
inpTitle = c("Scanaroma integration", "scVI integration")
names(inpTitle) = c("scana","scvi")
for(i in c("scana","scvi")){
  ## scanaroma
  if(i == "scana"){
    adata <- sc$read_h5ad(paste0("outputs/1_atlas/1B_preIntBenchmark/spy_", i, "_2k.h5ad"))
    oupDR = adata$obsm['X_scanorama']
    rownames(oupDR) = colnames(seu); colnames(oupDR) = paste0("scanaroma_",1:50)
    seu[["scanaroma"]] <- CreateDimReducObject(
      embeddings = oupDR, key = "scanaroma_", assay = DefaultAssay(seu))
    seu <- RunUMAP(seu, dims = 1:50, verbose = FALSE, reduction = "scanaroma")}
  ## scvi
  if(i == "scvi"){
    adata <- sc$read_h5ad(paste0("outputs/1_atlas/1B_preIntBenchmark/spy_", i, "_2k.h5ad"))
    oupDR = adata$obsm['X_scVI']
    rownames(oupDR) = colnames(seu); colnames(oupDR) = paste0("scvi_",1:30)
    seu[["scvi"]] <- CreateDimReducObject(
      embeddings = oupDR, key = "scvi_", assay = DefaultAssay(seu))
    seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE, reduction = "scvi")}
  
  ## Post-integration
  seu$study <- factor(seu$study, levels = inpStudy)
  #seu$l2_celltype <- factor(seu$l2_celltype, levels = names(colCelltype))

  ## C. Plot
  ggRatio = diff(range(seu@reductions$umap@cell.embeddings[,1])) /
    diff(range(seu@reductions$umap@cell.embeddings[,2])); ggOut = list()
  ggOut[[1]] = DimPlot(seu, cols=brewer.pal(n=5, "Set1"), pt.size=0.5, group.by="study")
  ggOut[[2]] = DimPlot(seu, label=T, pt.size=0.5, group.by="l2_celltype") + NoLegend()
  ggsave(wrap_plots(ggOut) + plot_annotation(title = inpTitle[i]) & 
           coord_fixed(ratio=ggRatio) & theme_classic(base_size=16), height=8, width=18, 
         filename = paste0("outputs/1_atlas/1B_preIntBenchmark/seuUmap/spy_", i, "_2k.png"))
}



### 2. Rank Methods
# SKIP KBET running
# Dun min-max scale



## A. Read in metrics
remap = c("Regression","Seurat RPCA","Seurat CCA","fastMNN","Harmony","Scanorama","scVI")
names(remap) = c("regress","rpca","cca","fastmnn","harmony","scana","scvi")
ggData1 = fread("outputs/1_atlas/1B_preIntBenchmark/tallyScib/scib_regress_2k.txt")
ggData1 = data.table(metric = ggData1$V1)
for(i in list.files(path = "outputs/1_atlas/1B_preIntBenchmark/tallyScib/")){
  tmp = fread(paste0("outputs/1_atlas/1B_preIntBenchmark/tallyScib/", i))
  ggData1[[gsub("scib_|\\.txt", "", i)]] = tmp$V2
}
ggData1 = melt.data.table(ggData1[-c(1,14,15)], id.vars = "metric", 
                          variable.name = "method", value.name = "rawScore")
ggData1$feature = tstrsplit(ggData1$method, "_")[[2]]
ggData1$method  = tstrsplit(ggData1$method, "_")[[1]]
ggData1$method  = remap[ggData1$method]
ggData1$method  = factor(ggData1$method, levels = as.character(remap))
ggData1$method2 = ggData1$method
ggData1$method  = paste(ggData1$method, ggData1$feature)
ggData1 = ggData1[, c("method","method2","feature","metric","rawScore")]
ggData1 = ggData1[order(method2, feature)]
ggData1 = ggData1[feature != "2kM100"]
ggData1$method = gsub("2kM050", "2kM", ggData1$method)
# min-max scaling of score
#ggData1 = ggData1[metric != "kBET"]
ggData1[, score := (rawScore - min(rawScore)) / 
          (max(rawScore) - min(rawScore)), by = "metric"]
#ggData1$score = ggData1$rawScore
fwrite(ggData1, sep = "\t", file = "outputs/1_atlas/1B_preIntBenchmark/tallyScibScore_indi.txt")


## B. Plot overall scores
nStudy = uniqueN(ggData1$method)
colBatchC = colorRampPalette(brewer.pal(9, "OrRd"))(nStudy)
colBioCon = colorRampPalette(brewer.pal(9, "GnBu"))(nStudy)
colDevCon = colorRampPalette(brewer.pal(9, "PuBu"))(nStudy)
colOverall = rev(viridis(nStudy))

# Add colours
ggData1 = inpSCIB[ggData1, on = "metric"]
ggData1$method = gsub(" 2k","",ggData1$method)

ggData1[, rank := frank(-score), by = "metric"]
ggData1$color = colBatchC[ggData1$rank]
ggData1[type == "Total Bio-cons."]$color = colBioCon[ggData1[type == "Total Bio-cons."]$rank]
ggData1[type == "Total Dev-cons."]$color = colDevCon[ggData1[type == "Total Dev-cons."]$rank]
# Calc type specific scores
ggData2 = ggData1[, .(mSc = mean(score)), by = c("method", "type")]
ggData2$wgt = 0.4; ggData2[type == "Total Bio-cons."]$wgt = 0.6
ggData2[type == "Total Dev-cons."]$wgt = 0.0
tmp = ggData2[, .(mSc = sum(wgt * mSc)), by = c("method", "method")]
colnames(ggData2)[2] = "metric"; colnames(tmp)[2] = "metric"; tmp$metric = "Overall Score"
ggData2 = rbindlist(list(ggData2[, -"wgt"], tmp)); ggData2 = inpSCIB[ggData2, on = "metric"]
ggData2[, rank := frank(-mSc), by = "metric"]; ggData2$color = colBatchC[ggData2$rank]
ggData2[type == "Total Bio-cons."]$color = colBioCon[ggData2[type == "Total Bio-cons."]$rank]
ggData2[type == "Total Dev-cons."]$color = colDevCon[ggData2[type == "Total Dev-cons."]$rank]
ggData2[type == "overall"]$color = colOverall[ggData2[type == "overall"]$rank]
# Scale scores by 2x and label top3
ggData2$mSc = ggData2$mSc * 2
ggData2$text = ggData2$rank; ggData2[rank > 8]$text = NA
tmp = tmp[order(mSc)]$method
ggData1$method = factor(ggData1$method, levels = tmp)
ggData2$method = factor(ggData2$method, levels = tmp)

fwrite(ggData1, file = "outputs/1_atlas/1B_preIntBenchmark/Individual_metrics_ggData.txt")
fwrite(ggData2, file = "outputs/1_atlas/1B_preIntBenchmark/Overall_metrics_ggData.txt")
# Final ggplot
p1 = ggplot() + 
  geom_point(data = ggData1, aes(pos, method, size = score), 
             fill = ggData1$color, shape = 21) +
  geom_segment(data = ggData2, linewidth = 8, color = "black", 
               aes(x = pos-0.52, xend = pos+mSc-0.48, y = method, yend = method)) +
  geom_segment(data = ggData2, linewidth = 7, color = ggData2$color,
               aes(x = pos-0.5, xend = pos+mSc-0.5, y = method, yend = method)) +
  geom_text(data = ggData2, aes(x = pos-0.2, y = method, label = text)) + 
  theme_minimal(base_size = 16) + coord_fixed() + 
  scale_x_continuous(breaks = inpSCIB$pos, labels = inpSCIB$label,
                     guide = guide_axis(angle = 45)) + 
  scale_size_continuous(limits = c(0,1)) + 
  theme(axis.title.x = element_blank(), axis.ticks.x=element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())
ggsave(p1, height = 5, width = 8,
       filename = "outputs/1_atlas/1B_preIntBenchmark/tallyScibRank.png")




