library(data.table)
library(ggplot2)
library(DESeq2)
source("scripts/helper_plot.R")

seuHSPC = readRDS("outputs/2_DE/seuHSPC_processed.rds")
seuHSC = subset(seuHSPC, l3_celltype == "HSC")

# Plot nDEG ----
ct_de_res = fread("outputs/2_DE/ct_moldis_DE.txt")
ct_de_res$disease = gsub("Lym.BALLdn","Lym.BALL",ct_de_res$disease)

ct_de_res[, lineage := tstrsplit(disease, "\\.", keep = 1)]
# Group mbc into Prim lineage
ct_de_res$lineage[which(ct_de_res$lineage == "mbc")] = "Prim"

# Define signature ----
resHSC = ct_de_res[celltype == "HSC"][log2FoldChange > 0.25][padj < 0.05]
sigHSC = resHSC[, .(n_disease = uniqueN(disease)), by = gene][n_disease >= 7]
saveRDS(sigHSC, file = "outputs/2_DE/FindSig/HSC_sig_98.rds")

## Plot LFC ----
# Figure out what to save for the plotting

source("scripts/helper_plot.R")
de_res = ct_de_res[gene %in% sigHSC$gene][celltype == "HSC"]

lfc_mtx = dcast(de_res, gene ~ disease, value.var = "log2FoldChange")
lfc_mtx <- as.matrix(data.frame(lfc_mtx[, -1], row.names = lfc_mtx$gene, check.names = FALSE))
lfc_mtx = lfc_mtx[,intersect(seuHSPC@misc$orderMolDis,colnames(lfc_mtx))]
colDisease = seuHSPC@misc$colMolDis

lfc_mtx_toplot = lfc_mtx # plot NA as NA, but set NA=0 for clustering
lfc_mtx[is.na(lfc_mtx)] = 0

# padj matrix (gene x disease)
padj_mtx <- dcast(de_res, gene ~ disease, value.var = "padj")
padj_mtx <- as.matrix(data.frame(padj_mtx[, -1], row.names = padj_mtx$gene, check.names = FALSE))
# align to plotted matrix (same row/col order)
padj_mtx <- padj_mtx[rownames(lfc_mtx_toplot), colnames(lfc_mtx_toplot), drop = FALSE]
padj_to_stars <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01,  "**",
                       ifelse(p < 0.05,  "*", ""))))
}
star_mtx <- padj_to_stars(padj_mtx)


annot_col = data.frame(disease = colnames(lfc_mtx))
rownames(annot_col) = colnames(lfc_mtx)

cutoff = 3
if(is.numeric(cutoff)){
  lfc_mtx[lfc_mtx >  cutoff] <-  cutoff
  lfc_mtx[lfc_mtx < -cutoff] <- -cutoff
  lfc_mtx_toplot[!is.na(lfc_mtx_toplot) & lfc_mtx_toplot >  cutoff] <-  cutoff
  lfc_mtx_toplot[!is.na(lfc_mtx_toplot) & lfc_mtx_toplot < -cutoff] <- -cutoff
  col_fun <- colorRamp2(c(-cutoff, 0, cutoff), c("#2166AC", "#FFFFFF", "#F47B20")) #pal1 = c("#2C7BB6","#FCFBFD", "#FDAE61")
}else{
  col_fun <- colorRamp2(c(min(lfc_mtx), median(lfc_mtx), max(lfc_mtx)), c("#2166AC", "#FFFFFF", "#F47B20"))
}

# check total columns
stopifnot(ncol(lfc_mtx) == 11)

col_split <- c(rep("Prim", 4), rep("Ery",  2), rep("Mye",  2), rep("Lym",  3))
col_split <- factor(col_split, levels = c("Prim", "Ery", "Mye", "Lym"))

## 5) Annotations
top_anno <- HeatmapAnnotation(
  df = annot_col,
  col = list(
    disease = colDisease  # named vector: names = disease levels, values = colors
  ),
  #annotation_name_side = "left"
  show_legend = FALSE
)

## 6) Clustering: rows Ward.D2; columns fixed order (no clustering)
row_d <- dist(lfc_mtx, method = "euclidean")
row_hc <- hclust(row_d, method = "ward.D2")

## 7) Show numbers like pheatmap::display_numbers = round(lfc_mtx, 3)
ht <- Heatmap(
  lfc_mtx_toplot,
  name = "LFC",
  col = col_fun,
  na_col = "grey70",
  cluster_rows = row_hc,           # Ward.D2 on rows
  cluster_columns = FALSE,         # no column clustering
  column_split = col_split,        # creates a visible gap after the 10th column
  column_gap = unit(2, "mm"),
  top_annotation = top_anno,
  show_row_names = TRUE,
  show_column_names = TRUE,
  use_raster = FALSE,
  raster_quality = 2,
  # cell_fun = function(j, i, x, y, w, h, fill) {
  #   s <- star_mtx[i, j]
  #   if (nzchar(s)) {
  #     grid.text(s, x, y, gp = gpar(fontsize = 10))  # tweak fontsize if crowded
  #   }
  # }
)
ht
png("outputs/2_DE/FindSig/sigHSC_LFC_byMolDis.png", width = 3000, height = 5000, res = 300)
draw(ht)
dev.off()

ht <- Heatmap(
  lfc_mtx_toplot,
  name = "LFC",
  col = col_fun,
  na_col = "grey70",
  cluster_rows = row_hc,           # Ward.D2 on rows
  cluster_columns = FALSE,         # no column clustering
  column_split = col_split,        # creates a visible gap after the 10th column
  column_gap = unit(2, "mm"),
  top_annotation = top_anno,
  show_row_names = TRUE,
  show_column_names = TRUE,
  use_raster = FALSE,
  raster_quality = 2,
  cell_fun = function(j, i, x, y, w, h, fill) {
    s <- star_mtx[i, j]
    if (nzchar(s)) {
      grid.text(s, x, y, gp = gpar(fontsize = 10))  # tweak fontsize if crowded
    }
  }
)
png("outputs/2_DE/FindSig/sigHSC_LFC_wStars_byMolDis.png", width = 3000, height = 5000, res = 300)
draw(ht)
dev.off()

save(lfc_mtx_toplot, col_fun, row_hc, col_split, top_anno,star_mtx, file = "outputs/2_DE/FindSig/LFC_Heatmap.RData")
