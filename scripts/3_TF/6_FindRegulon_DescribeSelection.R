rm(list = ls())
library(data.table)
library(Matrix)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(ggplotify)
library(patchwork)
library(cowplot)
library(grid)
library(randomcoloR)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(Seurat)
library(SeuratWrappers)
library(reticulate)
library(pheatmap)
library(clusterProfiler)
library(msigdbr)
library(igraph) # df to graph
library(ggraph) # create layouts
source("scripts/helper.R")# Prepare Inputs ----
## Prepare Seurat object ----
seuHSPC <- readRDS("outputs/2_DE/seuHSPC_processed.rds")

moldis_order <- c("Prim.AML", "Prim.CMML", "Prim.MDS", "mbc.CML",
                  "Mye.AML" , "Mye.CMML" , "Mye.MDS" , 
                  "Ery.AML" , "Ery.CML"  , "Ery.CMML", "Ery.MDS",
                  "Lym.AML" , "Lym.BALLdn", "Lym.CML",  "Lym.CMML")

moldis_order <- c("Prim.AML", "Mye.AML" ,"Ery.AML" ,"Lym.AML" ,
                  "Prim.CMML", "Mye.CMML", "Ery.CMML", "Lym.CMML",
                  "Prim.MDS", "Mye.MDS",  "Ery.MDS",
                  "mbc.CML","Ery.CML"  , "Lym.CML", 
                  "Lym.BALLdn")

### IO
inpSig <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
regMap <- fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10.txt")
de_res = fread("outputs/2_DE/ct_moldis_DE.txt")
HSC_sig_com <- readRDS(file = "outputs/2_DE/FindSig/HSC_TFtargets_Sig_network_community.rds")
### Identify overrep TFs
inpGS = unique(regMap)
oupEnrich <- enricher(gene = inpSig$gene, universe = unique(regMap$targets), 
                      TERM2GENE = inpGS, maxGSSize = 2000, minGSSize = 20,
                      pvalueCutoff = 0.05)
oupEnrich <- data.table(data.frame(oupEnrich))
oupEnrich <- oupEnrich[Count >= 10 | ID == "ELF4"]


sel_reg = oupEnrich$ID
reg_gene_list <- lapply(sel_reg, function(r) {
  unlist(regMap[TF == r]$targets)
})
names(reg_gene_list) = sel_reg

oupEnrich 
# Get TFs in 98sig
intersect(inpSig$gene, regMap$TF)

# ── Unified TF order: by enrichment p-value ──────────────────────────────────
oupEnrich[, regSize   := as.integer(tstrsplit(BgRatio, "/")[[1]])]
oupEnrich[, minusLogP := -log10(p.adjust)]
oupEnrich[, sig := fifelse(p.adjust < 0.001, "***",
                           fifelse(p.adjust < 0.01, "**",
                                   fifelse(p.adjust < 0.05, "*", "ns")))]

enr       <- oupEnrich[order(pvalue)]   # most significant first
TF_LEVELS <- enr$ID                     # top-to-bottom display order
enr       <- enr[match(TF_LEVELS, ID)]

# ── Per-gene DE across diseases ─────────────────────────────────────────────
out_list <- lapply(TF_LEVELS, function(iReg) {
  targetGenes <- reg_gene_list[[iReg]]
  if (is.null(targetGenes)) return(NULL)
  tmpDE <- de_res[gene %in% targetGenes & padj < 0.05 & log2FoldChange > 0]
  if (nrow(tmpDE) == 0) return(NULL)
  tmpDEwide <- dcast(tmpDE, gene ~ disease, value.var = "log2FoldChange",
                     fun.aggregate = function(x)
                       if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  nn <- tmpDEwide[, rowSums(!is.na(as.matrix(.SD))),
                  .SDcols = setdiff(names(tmpDEwide), "gene")]
  data.table(TF = iReg, gene = tmpDEwide$gene, nDis = nn)
})
dt_de   <- rbindlist(out_list, use.names = TRUE, fill = TRUE)
df_mean <- dt_de[, .(mean_nDis = mean(nDis, na.rm = TRUE)), by = TF]

df_mean_ord <- df_mean[match(TF_LEVELS, TF)]
df_mean_ord[is.na(mean_nDis), mean_nDis := 0]

# ── Matrices (rows locked to TF_LEVELS) ─────────────────────────────────────
fe_mat   <- matrix(enr$FoldEnrichment,  ncol = 1, dimnames = list(TF_LEVELS, "FE"))
cnt_mat  <- matrix(enr$Count,           ncol = 1, dimnames = list(TF_LEVELS, "Count"))
mlp_mat  <- matrix(enr$minusLogP,       ncol = 1, dimnames = list(TF_LEVELS, "mlp"))
size_mat <- matrix(enr$regSize,         ncol = 1, dimnames = list(TF_LEVELS, "Size"))
sig_or   <- matrix(enr$sig,             ncol = 1, dimnames = list(TF_LEVELS, ""))
mn_mat   <- matrix(df_mean_ord$mean_nDis, ncol = 1, dimnames = list(TF_LEVELS, "Mean\nnDis"))

# ── Colour functions ────────────────────────────────────────────────────────
col_mlp <- colorRamp2(c(0, max(mlp_mat)), c("#CAE4E4", "#1A6B8A"))
col_mn  <- colorRamp2(c(0, max(mn_mat)),  c("#FFE19C", "#C0543C"))

# Bubble radius from FoldEnrichment
fe_rng <- range(fe_mat)
r_cm   <- function(fe) 0.10 + 0.22 * (fe - fe_rng[1]) / diff(fe_rng)

# ── HT1: bubble = FoldEnrichment (size) x -log10(adj.p) (fill) ──────────────
ht1 <- Heatmap(
  mlp_mat,
  name = "-log10(adj.p)", col = col_mlp,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = TRUE, show_column_names = FALSE,
  top_annotation = HeatmapAnnotation(
    text = anno_text("Fold\nEnrich", gp = gpar(fontsize = 8),
                     rot = 0, just = "centre", location = 0.5)),
  width   = unit(1.0, "cm"),
  rect_gp = gpar(type = "none"),
  heatmap_legend_param = list(title_gp  = gpar(fontsize = 8, fontface = "bold"),
                              labels_gp = gpar(fontsize = 7),
                              legend_height = unit(2, "cm")),
  layer_fun = function(j, i, x, y, w, h, fill) {
    grid.circle(x, y, r = unit(r_cm(fe_mat[i, 1]), "cm"),
                gp = gpar(fill = col_mlp(mlp_mat[i, 1]), col = "white", lwd = 0.4))
    grid.text(sig_or[i, 1], x, y, gp = gpar(fontsize = 7, col = "black"))
  }
)

# ── HT2: Count as barplot ───────────────────────────────────────────────────
ht2 <- rowAnnotation(
  `Overlap Counts` = anno_barplot(
    as.vector(cnt_mat), border = FALSE,
    gp = gpar(fill = "#C0543C", col = NA),
    axis_param = list(gp = gpar(fontsize = 6.5)),
    width = unit(1.8, "cm")),
  annotation_name_gp   = gpar(fontsize = 8),
  annotation_name_side = "top",
  annotation_name_rot  = 0
)

# ── HT3: regulon size as exact number ───────────────────────────────────────
ht3 <- Heatmap(
  size_mat,
  name = "size_txt",
  col  = colorRamp2(c(0, 1), c("white", "white")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = FALSE, show_column_names = FALSE,
  show_heatmap_legend = FALSE,
  top_annotation = HeatmapAnnotation(
    text = anno_text("Regulon\nsize", gp = gpar(fontsize = 8),
                     rot = 0, just = "centre", location = 0.5)),
  width   = unit(1.1, "cm"),
  rect_gp = gpar(type = "none"),
  layer_fun = function(j, i, x, y, w, h, fill) {
    grid.text(sprintf("%d", size_mat[i, 1]), x, y,
              gp = gpar(fontsize = 7, col = "grey15"))
  }
)

# ── HT4: mean nDis ──────────────────────────────────────────────────────────
ht4 <- Heatmap(
  mn_mat, name = "Mean nDis", col = col_mn,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = FALSE, show_column_names = FALSE,
  top_annotation = HeatmapAnnotation(
    text = anno_text("Mean\nnDis", gp = gpar(fontsize = 8),
                     rot = 0, just = "centre", location = 0.5)),
  width   = unit(0.8, "cm"),
  rect_gp = gpar(type = "none"),
  heatmap_legend_param = list(title_gp  = gpar(fontsize = 8, fontface = "bold"),
                              labels_gp = gpar(fontsize = 7),
                              legend_height = unit(2, "cm")),
  layer_fun = function(j, i, x, y, w, h, fill) {
    grid.rect(x, y, w * 0.85, h * 0.85,
              gp = gpar(fill = col_mn(mn_mat[i, 1]), col = NA))
    grid.text(sprintf("%.1f", mn_mat[i, 1]), x, y,
              gp = gpar(fontsize = 7, col = "grey15"))
  }
)

# ── HT5: per-TF DE histogram ────────────────────────────────────────────────
max_dis    <- max(dt_de$nDis, na.rm = TRUE)
dis_levels <- seq_len(max_dis)
hist_list  <- setNames(
  lapply(TF_LEVELS, function(tf)
    as.integer(table(factor(dt_de[TF == tf, nDis], levels = dis_levels)))),
  TF_LEVELS)
global_max_count <- max(sapply(hist_list, max))

hist_anno <- AnnotationFunction(
  fun = function(index, k, n) {
    n_tf <- length(index); h_each <- 1 / n_tf
    for (rank in seq_along(index)) {
      counts   <- hist_list[[TF_LEVELS[index[rank]]]]
      y_top    <- 1 - (rank - 1) * h_each
      y_bot    <- 1 -  rank      * h_each
      y_pad    <- h_each * 0.08
      plot_top <- y_top - y_pad
      plot_bot <- y_bot + y_pad
      plot_h   <- plot_top - plot_bot
      bin_w    <- 1 / max_dis
      grid.lines(unit(c(0, 1), "npc"), unit(rep(plot_bot, 2), "npc"),
                 gp = gpar(col = "grey80", lwd = 0.4))
      for (d in dis_levels) {
        cnt <- counts[d]
        if (cnt > 0) {
          bar_h <- (cnt / global_max_count) * plot_h
          grid.rect(x      = unit(((d - 1) + 0.5) * bin_w, "npc"),
                    y      = unit(plot_bot + bar_h / 2, "npc"),
                    width  = unit(bin_w * 0.85, "npc"),
                    height = unit(bar_h, "npc"),
                    just   = "centre",
                    gp     = gpar(fill = "#403D58", col = NA))
        }
      }
    }
    if (k == n) {
      for (d in dis_levels)
        grid.text(as.character(d), unit(((d - 1) + 0.5) / max_dis, "npc"),
                  unit(-1, "mm"), just = "top",
                  gp = gpar(fontsize = 6.5, col = "grey30"))
      grid.text("Disease count", unit(0.5, "npc"), unit(-5, "mm"), just = "top",
                gp = gpar(fontsize = 7.5, col = "grey20"))
    }
  },
  width      = unit(4, "cm"),
  which      = "row",
  var_import = list(TF_LEVELS, hist_list, max_dis, dis_levels, global_max_count)
)

ht5 <- rowAnnotation(
  `DE for each target gene` = hist_anno,
  annotation_name_gp   = gpar(fontsize = 8),
  annotation_name_side = "top",
  annotation_name_rot  = 0
)

# ── TF name column ──────────────────────────────────────────────────────────
name_anno <- rowAnnotation(
  ` ` = anno_text(TF_LEVELS, gp = gpar(fontsize = 8,fontface = "bold"), location = 0, just = "right"),
  width = unit(0.5, "cm")
)

# ── Fold-enrichment size legend ─────────────────────────────────────────────
fe_brk <- signif(seq(fe_rng[1], fe_rng[2], length.out = 4), 2)
lgd_fe <- Legend(
  labels    = sprintf("%.1f", fe_brk),
  title     = "Fold\nEnrichment",
  grid_width  = unit(2 * max(r_cm(fe_brk)), "cm"),
  grid_height = unit(2 * max(r_cm(fe_brk)), "cm"),
  graphics = lapply(fe_brk, function(fe) {
    force(fe)
    function(x, y, w, h) {
      grid.circle(x, y, r = unit(r_cm(fe), "cm"),
                  gp = gpar(fill = NA, col = "grey40", lwd = 0.4))
    }
  }),
  title_gp  = gpar(fontsize = 8, fontface = "bold"),
  labels_gp = gpar(fontsize = 7)
)

# ── Assemble & draw ─────────────────────────────────────────────────────────
ht_list <- name_anno + ht1 + ht2 + ht3  + ht5

png("outputs/3_TF/FunctionalAnnot/Regulon/sel_regulon_panel.png",
    width  = 6,
    height = 0.25 * length(TF_LEVELS) + 1.5,
    units  = "in", res = 300)

draw(ht_list,
     ht_gap                 = unit(c(3, 3, 3, 1), "mm"),
     heatmap_legend_list    = list(lgd_fe),
     #heatmap_legend_side    = "bottom",
     #annotation_legend_side = "bottom",
     merge_legend           = TRUE,
     #padding                = unit(c(1, 1, 1, 1), "mm"),
     column_title    = "TF Regulon Enrichment of the HSC Signature",
     column_title_gp = gpar(fontsize = 11, fontface = "bold"))

dev.off()

pdf("outputs/3_TF/FunctionalAnnot/Regulon/sel_regulon_panel.pdf",
    width = 6, height = 0.25 * length(TF_LEVELS) + 1, useDingbats = FALSE)
draw(ht_list,
     ht_gap                 = unit(c(3, 3, 3, 0), "mm"),
     heatmap_legend_list    = list(lgd_fe),
     merge_legend           = TRUE,
     padding             = unit(c(5.5, 2, 2, 0), "mm"),
     column_title    = "TF Regulon Enrichment of the HSC Signature",
     column_title_gp = gpar(fontsize = 11, fontface = "bold"))
dev.off()

