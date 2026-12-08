library(Seurat)
library(data.table)
library(DESeq2)

seuHSPC <- readRDS("outputs/3_TF/SCENIC_outputs/seuHSPC_base.rds")
inpProp <- fread("outputs/2_DE/MolSubMap_Prop.txt")

# Process MBC for inpProp - make it its own group
inpProp$molgrp_dis5[which(inpProp$disease == "mbcCML")] = "mbc.CML"
prop_summary <- inpProp[, .(
  mean_prop = mean(raw_prop)   # equal sample weighting
), by = .(molgrp_dis5, celltype)]
prop_summary <- prop_summary[
  order(molgrp_dis5, -mean_prop)
]
prop_summary[, rank := seq_len(.N), by = molgrp_dis5]

# add moldis into metadata
tmp = unique(inpProp[,.(sample, molgrp_dis5)])
molgrp_dis5_map <- tmp$molgrp_dis5
names(molgrp_dis5_map) <- tmp$sample
seuHSPC$moldis = seuHSPC$disease
seuHSPC$moldis[which(seuHSPC$orig.ident %in% names(molgrp_dis5_map))] = molgrp_dis5_map[seuHSPC$orig.ident[which(seuHSPC$orig.ident %in% names(molgrp_dis5_map))]]


# singleton
singleton_sample = "Lasry23-pedAML-F13-AML055" # remove highly EOBM sample
seuHSPC = subset(seuHSPC, orig.ident != singleton_sample)
singleton_grp = c("Ery.CMML","Ery.MDS","Mye.CMML")
# Note singleton Prim-CML is MBC, it will be merges back with the other MBC and follow that naming instead of cell prop lineage
molDisOfInterest = c("Ery.AML","Ery.CML","Lym.AML","Lym.BALLdn","Lym.CML","Lym.CMML",
                     "Mye.AML","Mye.MDS","Prim.AML","Prim.CMML","Prim.MDS","mbc.CML")

# HSC-only subset, used purely to determine which samples passed the
# HSC-specific >=5-cell filter in MolSub/2_TopCT_DE.R (celltype == "HSC").
# This matches the sample set used in the HSC-level DE, so the HSPC-level
# DE here is run on the same patients, not just a larger/looser set.
seuHSC <- subset(seuHSPC, l3_celltype == "HSC")

# Run the damn DE ----
dir.create("outputs/2_DE/HSPC_DE_matched/DE_dds", showWarnings = FALSE)
full_deseq_res = NULL
for(iDisease in molDisOfInterest){
  print(paste("Processing:", iDisease))

  # Determine the HSC-matched sample set for this disease (same filter as
  # 2_TopCT_DE.R: subset to HSC cells, ctrl + iDisease, keep samples with >=5 HSC cells)
  seuSub_HSC <- subset(seuHSC, moldis %in% c("ctrl", iDisease))
  keep_samples_HSC <- names(table(seuSub_HSC$orig.ident)[table(seuSub_HSC$orig.ident) >= 5])

  seuSub = subset(seuHSPC, moldis %in% c("ctrl",iDisease))

  # Apply Filtering
  # keep only samples that passed the HSC-specific >=5-cell filter above
  seuSub = subset(seuSub, subset = orig.ident %in% keep_samples_HSC)

  # keep track of how many samples are left after the filtering
  # No. of control samples left
  nCtrl = uniqueN(seuSub$orig.ident[which(seuSub$moldis == "ctrl")])
  # No. of diseased samples left
  nDis = uniqueN(seuSub$orig.ident[which(seuSub$moldis == iDisease)])

  if(nDis < 2){
    print(paste("No enough samples for HSPC", iDisease))
    next
  }

  if (!is.null(seuSub@assays[["prediction.score.l3_celltype"]]))
    seuSub@assays[["prediction.score.l3_celltype"]] = NULL

  # Aggregating the counts (across ALL HSPC cell types, for the HSC-matched samples)
  inpCounts <- AggregateExpression(seuSub, return.seurat = F, group.by = c("orig.ident","moldis"))
  inpCounts <- inpCounts$RNA
  inpCounts <- round(inpCounts)

  # Keep genes in at least 3 samples in each group with >1 count (for those disease group with 3 samples)
  inpCounts_ctrl <- inpCounts[,grep("ctrl", colnames(inpCounts))]
  inpCounts_dis <- inpCounts[,grep(iDisease, colnames(inpCounts))]

  ctrl_gene <- rownames(inpCounts_ctrl[apply(inpCounts_ctrl, 1, function(row) sum(row >=1) >= min(3, nCtrl)),])
  dis_gene <- rownames(inpCounts_dis[apply(inpCounts_dis, 1, function(row) sum(row >=1) >= min(3, nDis)),])

  keep_genes <- union(ctrl_gene, dis_gene)
  inpCounts <- inpCounts[keep_genes,]

  inpColData = data.frame(row.names = colnames(inpCounts),
                          disease = as.character(tstrsplit(colnames(inpCounts),"_")[[2]]))

  dds <- DESeqDataSetFromMatrix(countData = inpCounts,
                                colData = inpColData,
                                design = ~ disease) # + ageBand + sex)

  dds <- DESeq(dds)
  # save dds
  saveRDS(dds, file = paste0("outputs/2_DE/HSPC_DE_matched/DE_dds/",iDisease,".rds"))
  dds_res = results(dds, contrast = c("disease",iDisease, "ctrl"))
  deseq_res = data.table(gene = rownames(dds_res), celltype = "HSPC",
                         disease = iDisease, data.frame(dds_res))

  if(is.null(full_deseq_res)){
    full_deseq_res = deseq_res
  }else{
    full_deseq_res = rbindlist(list(full_deseq_res,deseq_res))
  }
}

fwrite(full_deseq_res, file = "outputs/2_DE/HSPC_DE_matched/HSPC_moldis_DE_matched.txt")



# Investigate Shared DE ----
full_deseq_res = fread("outputs/2_DE/HSPC_DE_matched/HSPC_moldis_DE_matched.txt")

full_deseq_res$molgrp = tstrsplit(full_deseq_res$disease, "\\.")[[1]]
de_top1_sig <- full_deseq_res[celltype == "HSPC"][padj < 0.05][log2FoldChange>0.5]
de_top1_sig_match <- de_top1_sig[disease != "Lym.CML"]
# genes occurring > 7 times
genes_keep <- de_top1_sig_match[, .N, by = gene][N >= 7, gene]; length(genes_keep)

sigHSC = readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
sig20_matched = intersect(genes_keep, sigHSC$gene)
saveRDS(sig20_matched, "outputs/2_DE/HSPC_DE_matched/sig20_matched.rds")


# Plot HSC98 in HSPC ----
source("scripts/helper_plot.R")
seuHSPC = readRDS("outputs/2_DE/seuHSPC_processed.rds")
de_res = full_deseq_res[gene %in% sig20_matched]

lfc_mtx = dcast(de_res, gene ~ disease, value.var = "log2FoldChange")
lfc_mtx$Lym.BALL = lfc_mtx$Lym.BALLdn
lfc_mtx <- as.matrix(data.frame(lfc_mtx[, -1], row.names = lfc_mtx$gene, check.names = FALSE))
lfc_mtx = lfc_mtx[,intersect(seuHSPC@misc$orderMolDis,colnames(lfc_mtx))]
colDisease = seuHSPC@misc$colMolDis

lfc_mtx_toplot = lfc_mtx # plot NA as NA, but set NA=0 for clustering
lfc_mtx[is.na(lfc_mtx)] = 0

# padj matrix (gene x disease)
padj_mtx <- dcast(de_res, gene ~ disease, value.var = "padj")
padj_mtx$Lym.BALL = padj_mtx$Lym.BALLdn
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
# stopifnot(ncol(lfc_mtx) == 11)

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

## 6b) Row annotation: functional module (same 4-group scheme + color map as
#      HSPC_DE_survival_crosscheck.R's HSC98 heatmap, sourced from the
#      HSC98_annotated.csv gene->module mapping)
MOD_COLS <- c(
  Myelopoiesis    = "#2F5D8A",
  Stress_Response = "#C96C12",
  TypeI_IFN       = "#B63A44",
  Stemness        = "#4E8F8A",
  Unassigned      = "grey70"
)
sigHSC_map <- fread("outputs/2_DE/FindSig/HSC98_annotated.csv") # gene, TF, module
gene_module_all <- setNames(sigHSC_map$module, sigHSC_map$gene)[rownames(lfc_mtx_toplot)]
gene_module_all[is.na(gene_module_all)] <- "Unassigned"
gene_module <- factor(gene_module_all, levels = names(MOD_COLS))

row_anno <- rowAnnotation(
  Module = gene_module,
  col = list(Module = MOD_COLS),
  annotation_name_side = "top",
  simple_anno_size = unit(4, "mm")
)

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
  left_annotation = row_anno,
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
png("outputs/2_DE/HSPC_DE_matched/20gene_inHSPC_LFC_byMolDis.png", width = 3000, height = 3000, res = 300)
draw(ht)
dev.off()
pdf("outputs/2_DE/HSPC_DE_matched/20gene_inHSPC_LFC_byMolDis.pdf", width = 5, height = 5)
draw(ht)
dev.off()

## 7b) Same heatmap, no Module row annotation
ht_noanno <- Heatmap(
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
  raster_quality = 2
)
ht_noanno
png("outputs/2_DE/HSPC_DE_matched/20gene_inHSPC_LFC_byMolDis_noAnno.png", width = 3000, height = 3000, res = 300)
draw(ht_noanno)
dev.off()
pdf("outputs/2_DE/HSPC_DE_matched/20gene_inHSPC_LFC_byMolDis_noAnno.pdf", width = 5, height = 5)
draw(ht_noanno)
dev.off()

## 7c) Same annotated heatmap, rows ordered by functional module
#      (Myelopoiesis -> Stress_Response -> TypeI_IFN -> Stemness -> Unassigned),
#      Ward.D2 clustering only within each module
gene_module_used <- droplevels(gene_module)
row_ord_mod <- unlist(lapply(levels(gene_module_used), function(m) {
  idx <- which(gene_module_used == m)
  if (length(idx) < 2) return(idx)
  idx[hclust(dist(lfc_mtx[idx, , drop = FALSE], method = "euclidean"), method = "ward.D2")$order]
}))

ht_mod <- Heatmap(
  lfc_mtx_toplot,
  name = "LFC",
  col = col_fun,
  na_col = "grey70",
  cluster_rows = FALSE,
  row_order = row_ord_mod,         # module order, Ward.D2 within module
  row_split = gene_module_used,
  cluster_row_slices = FALSE,
  row_title = NULL,
  row_gap = unit(1.5, "mm"),
  cluster_columns = FALSE,         # no column clustering
  column_split = col_split,
  column_gap = unit(2, "mm"),
  top_annotation = top_anno,
  left_annotation = row_anno,
  show_row_names = TRUE,
  show_column_names = TRUE,
  use_raster = FALSE,
  raster_quality = 2
)
ht_mod
png("outputs/2_DE/HSPC_DE_matched/20gene_inHSPC_LFC_byMolDis_byModule.png", width = 3000, height = 3000, res = 300)
draw(ht_mod)
dev.off()
pdf("outputs/2_DE/HSPC_DE_matched/20gene_inHSPC_LFC_byMolDis_byModule.pdf", width = 5, height = 5)
draw(ht_mod)
dev.off()
