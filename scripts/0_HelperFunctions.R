library(Seurat)
library(ggplot2)
library(data.table)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(ggplotify)

# Diverging palette shared by the brolly plotting functions below (blue -> red).
# 7 stops hand-picked from ColorBrewer's 11-class "RdYlBu" (skipping the
# lighter mid-transition shades) so the dark blue/dark red extremes are more
# saturated than the stock 7-class "RdYlBu" palette.
BROLLY_DIVERGING_PALETTE <- c("#313695", "#4575B4", "#ABD9E9", "#FFFFBF", "#FDAE61", "#D73027", "#A50026")

# ══════════════════════════════════════════════════════════════════════════════
# plot_brolly_grid()
# Generates a brolly plot grid across disease subtypes for a given HSPC module
# score signature, saves to PNG and returns the plot invisibly.
#
# Args:
#   seuHSPC     : Seurat object with AUCell scores in meta.data
#   inpProp     : data.table with columns: molgrp_dis5, celltype, raw_prop, disease
#   sig_name    : signature name used to build the AUCell column "SIG_<sig_name>_AUCell"
#   output_path : file path for PNG output
#   width       : plot width in inches (default 16)
#   height      : plot height in inches (default 10)avgExpr
#   dpi         : resolution (default 300)
#   cap_quantile: quantile used to cap avg_score (default 0.95)
# ══════════════════════════════════════════════════════════════════════════════
plot_brolly_grid <- function(
    seuHSPC,
    inpProp,
    sig_name     = "sigHSC",
    output_path  = "outputs/2_DE/FindSig/brolly_disease_grid.png",
    width        = 16,
    height       = 10,
    dpi          = 300,
    cap_quantile = 0.95
) {
  
  # ── 0. Packages ─────────────────────────────────────────────────────────────
  requireNamespace("data.table", quietly = TRUE)
  requireNamespace("ggplot2",    quietly = TRUE)
  requireNamespace("cowplot",    quietly = TRUE)
  requireNamespace("RColorBrewer", quietly = TRUE)
  library(data.table); library(ggplot2); library(cowplot); library(RColorBrewer)
  
  # ── 1. Extract metadata ──────────────────────────────────────────────────────
  meta     <- as.data.table(seuHSPC@meta.data, keep.rownames = FALSE)
  col_name <- paste0("SIG_", sig_name, "_AUCell")
  
  # ── 2. Fix mbc.CML label ─────────────────────────────────────────────────────
  inpProp <- copy(inpProp)
  inpProp$molgrp_dis5[which(inpProp$disease == "mbcCML")] <- "mbc.CML"
  
  # ── 3. Average module score per disease × cell type (capped) ─────────────────
  #cap_value <- quantile(meta[[col_name]], cap_quantile, na.rm = TRUE)
  avgExpr   <- meta[, .(
    avg_score = mean(get(col_name), na.rm = TRUE)
      #pmin(mean(get(col_name), na.rm = TRUE), cap_value)
  ), by = .(moldis, celltype = l3_celltype)]
  
  # ── 3b. Rebase scores relative to ctrl HSC ───────────────────────────────────
  baseline <- avgExpr[moldis == "ctrl" & celltype == "HSC", avg_score]
  avgExpr[, avg_score := avg_score - baseline]
  
  # ── 4. Average proportion per disease × cell type ────────────────────────────
  avgProp <- inpProp[, .(avg_prop = mean(raw_prop, na.rm = TRUE)),
                     by = .(moldis = molgrp_dis5, celltype)]
  
  # ── 5. Global colour scale limits ────────────────────────────────────────────
  #hsc_max <- avgExpr[celltype == "HSC", max(avg_score, na.rm = TRUE),]
  #score_limits <- c(min(avgExpr$avg_score, na.rm = TRUE), cap_value)
  #score_limits <- c(max(0, mean(meta[[col_name]]) - 3*sd(meta[[col_name]])), mean(meta[[col_name]]) + 3*sd(meta[[col_name]]))
  score_limits <- c(-1, 1) * (mean(avgExpr$avg_score) + 2* sd(avgExpr$avg_score))
  prop_limits  <- c(0, max(avgProp$avg_prop, na.rm = TRUE))
  
  # ── 6. Node and segment layouts ──────────────────────────────────────────────
  nodeLayout <- data.table(
    celltype = c("HSC",  "LMPP", "MEP",  "CLP",  "CMP",  "ProB", "GMP",  "EOBM"),
    X        = c( 0.00, -0.60,   0.60,  -0.90,  -0.20,  -0.90,  -0.20,   0.40),
    Y        = c( 1.25,  0.75,   0.75,   0.25,   0.25,  -0.25,  -0.25,  -0.25)
  )
  
  segLayout <- data.table(
    X1   = c( 0.00,  0.00,  0.00, -0.60, -0.60, -0.90, -0.20),
    Y1   = c( 1.25,  1.25,  1.25,  0.75,  0.75,  0.25,  0.25),
    X2   = c(-0.60,  0.60,  0.40, -0.90, -0.20, -0.90, -0.20),
    Y2   = c( 0.75,  0.75, -0.25,  0.25,  0.25, -0.25, -0.25),
    curv = c(-0.20,  0.20,  0.15, -0.20,  0.20,  0.00,  0.00)
  )
  
  # ── 7. Disease grid ───────────────────────────────────────────────────────────
  disease_grid <- data.table(
    moldis = c(
      "ctrl",      "Prim.AML",  "Mye.AML",  "Ery.AML",   "Lym.AML",
      NA,          "Prim.MDS",  "Mye.MDS",  "Prim.CMML", "Lym.CMML",
      NA,          "mbc.CML",   "Ery.CML",  "Lym.CML",   "Lym.BALL"
    ),
    row = c(1,1,1,1,1, 2,2,2,2,2, 3,3,3,3,3),
    col = c(1,2,3,4,5, 1,2,3,4,5, 1,2,3,4,5)
  )
  
  # ── 8. Colour helpers ─────────────────────────────────────────────────────────
  col_fills <- c(
    "ctrl" = "#E8D4C0",
    "Prim" = "#9291C9",
    "Mye"  = "#44A1A0",
    "Ery"  = "#B56576",
    "Lym"  = "#7392B7"
  )
  
  get_title_colour <- function(dis) {
    if (grepl("^Prim|^mbc", dis)) return(col_fills["Prim"])
    if (grepl("^Mye",        dis)) return(col_fills["Mye"])
    if (grepl("^Ery",        dis)) return(col_fills["Ery"])
    if (grepl("^Lym",        dis)) return(col_fills["Lym"])
    return(col_fills["ctrl"])
  }
  
  # ── 9. Inner plot builders ───────────────────────────────────────────────────
  make_brolly <- function(dis, show_legend = FALSE) {
    expr_dis <- avgExpr[moldis == dis]
    prop_dis <- avgProp[moldis == dis]
    
    ggData <- copy(nodeLayout)
    ggData <- expr_dis[, .(celltype, avg_score)][ggData, on = "celltype"]
    ggData <- prop_dis[, .(celltype, avg_prop)][ggData, on = "celltype"]
    ggData[is.na(avg_prop), avg_prop := 0.01]
    ggData[, labelY_plot := Y - avg_prop * 0.002 - 0.10]
    
    ggData <- ggData[order(-avg_prop)] 
    ggData <- as.data.frame(ggData)
    
    p <- ggplot(ggData, aes(X, Y))
    
    # Add each curved segment individually to honour per-row curvature
    for (k in seq_len(nrow(segLayout))) {
      p <- p + geom_curve(
        aes(x = X1, y = Y1, xend = X2, yend = Y2),
        color     = "grey40",
        curvature = segLayout$curv[k],
        data      = segLayout[k]
      )
    }
    
    p <- p +
      geom_point(aes(size = avg_prop, fill = avg_score), pch = 21, color = "grey20") +
      geom_text(aes(X, labelY_plot, label = celltype), size = 2.8) +
      scale_fill_gradientn(
        colors   = BROLLY_DIVERGING_PALETTE,
        limits   = score_limits,
        oob      = scales::squish, 
        na.value = "grey80",
        name     = "Module\nScore\n(ref: ctrl HSC)"
      ) +
      scale_size_continuous(
        limits = c(0, prop_limits[2]),
        range  = c(1, 12),
        name   = "Proportion\n(%)"
      ) +
      xlim(c(-1.05, 1.05)) +
      ylim(c(-0.40,  1.40)) +
      theme_void() +
      theme(
        plot.background = element_rect(fill = "white", color = NA),
        legend.position = if (show_legend) "right" else "none"
      )
    p
  }
  
  make_title_bar <- function(dis) {
    fill_col <- get_title_colour(dis)
    ggplot() +
      theme_void() +
      theme(
        plot.background = element_rect(fill = fill_col, color = NA),
        plot.margin     = margin(0, 0, 0, 0)
      ) +
      annotate("text", x = 0.5, y = 0.5,
               label    = dis,
               fontface = "bold",
               size     = 3.2,
               color    = "black")
  }
  
  make_titled_brolly <- function(dis, show_legend = FALSE) {
    plot_grid(
      make_title_bar(dis),
      make_brolly(dis, show_legend = show_legend),
      ncol        = 1,
      rel_heights = c(0.1, 1),
      align       = "v",
      axis        = "lr"
    )
  }
  
  # ── 10. Build grid ────────────────────────────────────────────────────────────
  blank_plot  <- ggplot() + theme_void()
  legend_grob <- get_legend(make_brolly("ctrl", show_legend = TRUE))
  
  plot_list <- lapply(seq_len(nrow(disease_grid)), function(i) {
    dis <- disease_grid$moldis[i]
    if (is.na(dis)) blank_plot else make_titled_brolly(dis)
  })
  
  plot_matrix <- lapply(1:3, function(r) {
    plot_grid(
      plotlist = plot_list[((r - 1) * 5 + 1):(r * 5)],
      nrow     = 1,
      align    = "hv",
      axis     = "tblr"
    )
  })
  
  main_grid  <- plot_grid(plotlist = plot_matrix, ncol = 1, align = "hv", axis = "tblr")
  final_plot <- plot_grid(main_grid, legend_grob, nrow = 1, rel_widths = c(1, 0.10))
  
  # ── 11. Save ──────────────────────────────────────────────────────────────────
  ggsave(
    final_plot,
    filename = output_path,
    width    = width,
    height   = height,
    dpi      = dpi,
    bg       = "white"
  )
  message("Saved: ", output_path)

  return(final_plot)
}

# ══════════════════════════════════════════════════════════════════════════════
# plot_pb_brolly()
# Pseudobulk variant of plot_brolly_grid(): instead of averaging the raw
# per-cell score directly over all cells pooled within a (moldis, celltype)
# group, this first averages the raw score across cells WITHIN EACH SAMPLE
# (orig.ident) to get one pseudobulk value per (sample, celltype), then
# averages those sample-level pseudobulk values across samples within each
# disease condition. This gives every sample equal weight regardless of how
# many cells it contributed, rather than every cell equal weight (which lets
# high-cell-count samples dominate the pooled average used by
# plot_brolly_grid()). Everything else (proportion input, node/segment
# layout, disease grid, plotting) is identical to plot_brolly_grid().
#
# Args: same as plot_brolly_grid(), plus:
#   sample_col  : metadata column identifying the sample for pseudobulking
#                 (default "orig.ident")
#   rebase_ctrl : if TRUE (default), subtract the ctrl-HSC baseline as
#                 plot_brolly_grid() does; if FALSE, plot the absolute
#                 pseudobulk score with no rebasing.
# ══════════════════════════════════════════════════════════════════════════════
plot_pb_brolly <- function(
    seuHSPC,
    inpProp,
    sig_name     = "sigHSC",
    output_path  = "outputs/2_DE/FindSig/brolly_disease_grid_pb.png",
    width        = 16,
    height       = 10,
    dpi          = 300,
    cap_quantile = 0.95,
    sample_col   = "orig.ident",
    rebase_ctrl  = TRUE
) {

  # ── 0. Packages ─────────────────────────────────────────────────────────────
  requireNamespace("data.table", quietly = TRUE)
  requireNamespace("ggplot2",    quietly = TRUE)
  requireNamespace("cowplot",    quietly = TRUE)
  requireNamespace("RColorBrewer", quietly = TRUE)
  library(data.table); library(ggplot2); library(cowplot); library(RColorBrewer)

  # ── 1. Extract metadata ──────────────────────────────────────────────────────
  meta     <- as.data.table(seuHSPC@meta.data, keep.rownames = FALSE)
  col_name <- paste0("SIG_", sig_name, "_AUCell")

  # ── 2. Fix mbc.CML label ─────────────────────────────────────────────────────
  inpProp <- copy(inpProp)
  inpProp$molgrp_dis5[which(inpProp$disease == "mbcCML")] <- "mbc.CML"

  # ── 3. Pseudobulk: raw score averaged per sample, then averaged across
  #       samples within each disease x celltype group ────────────────────────
  meta[, .sample_id := get(sample_col)]
  sample_avg <- meta[, .(
    sample_score = mean(get(col_name), na.rm = TRUE)
  ), by = .(moldis, celltype = l3_celltype, sample_id = .sample_id)]

  avgExpr <- sample_avg[, .(
    avg_score = mean(sample_score, na.rm = TRUE),
    n_samples = .N
  ), by = .(moldis, celltype)]

  # ── 3b. Rebase scores relative to ctrl HSC (optional) ────────────────────────
  if (rebase_ctrl) {
    baseline <- avgExpr[moldis == "ctrl" & celltype == "HSC", avg_score]
    avgExpr[, avg_score := avg_score - baseline]
  }

  # ── 4. Average proportion per disease × cell type ────────────────────────────
  avgProp <- inpProp[, .(avg_prop = mean(raw_prop, na.rm = TRUE)),
                     by = .(moldis = molgrp_dis5, celltype)]

  # ── 5. Global colour scale limits ────────────────────────────────────────────
  score_limits <- if (rebase_ctrl) {
    c(-1, 1) * (mean(avgExpr$avg_score) + 2 * sd(avgExpr$avg_score))
  } else {
    range(avgExpr$avg_score, na.rm = TRUE)
  }
  prop_limits  <- c(0, max(avgProp$avg_prop, na.rm = TRUE))

  # ── 6. Node and segment layouts ──────────────────────────────────────────────
  nodeLayout <- data.table(
    celltype = c("HSC",  "LMPP", "MEP",  "CLP",  "CMP",  "ProB", "GMP",  "EOBM"),
    X        = c( 0.00, -0.60,   0.60,  -0.90,  -0.20,  -0.90,  -0.20,   0.40),
    Y        = c( 1.25,  0.75,   0.75,   0.25,   0.25,  -0.25,  -0.25,  -0.25)
  )

  segLayout <- data.table(
    X1   = c( 0.00,  0.00,  0.00, -0.60, -0.60, -0.90, -0.20),
    Y1   = c( 1.25,  1.25,  1.25,  0.75,  0.75,  0.25,  0.25),
    X2   = c(-0.60,  0.60,  0.40, -0.90, -0.20, -0.90, -0.20),
    Y2   = c( 0.75,  0.75, -0.25,  0.25,  0.25, -0.25, -0.25),
    curv = c(-0.20,  0.20,  0.15, -0.20,  0.20,  0.00,  0.00)
  )

  # ── 7. Disease grid ───────────────────────────────────────────────────────────
  disease_grid <- data.table(
    moldis = c(
      "ctrl",      "Prim.AML",  "Mye.AML",  "Ery.AML",   "Lym.AML",
      NA,          "Prim.MDS",  "Mye.MDS",  "Prim.CMML", "Lym.CMML",
      NA,          "mbc.CML",   "Ery.CML",  "Lym.CML",   "Lym.BALL"
    ),
    row = c(1,1,1,1,1, 2,2,2,2,2, 3,3,3,3,3),
    col = c(1,2,3,4,5, 1,2,3,4,5, 1,2,3,4,5)
  )

  # ── 8. Colour helpers ─────────────────────────────────────────────────────────
  col_fills <- c(
    "ctrl" = "#E8D4C0",
    "Prim" = "#9291C9",
    "Mye"  = "#44A1A0",
    "Ery"  = "#B56576",
    "Lym"  = "#7392B7"
  )

  get_title_colour <- function(dis) {
    if (grepl("^Prim|^mbc", dis)) return(col_fills["Prim"])
    if (grepl("^Mye",        dis)) return(col_fills["Mye"])
    if (grepl("^Ery",        dis)) return(col_fills["Ery"])
    if (grepl("^Lym",        dis)) return(col_fills["Lym"])
    return(col_fills["ctrl"])
  }

  # ── 9. Inner plot builders ───────────────────────────────────────────────────
  make_brolly <- function(dis, show_legend = FALSE) {
    expr_dis <- avgExpr[moldis == dis]
    prop_dis <- avgProp[moldis == dis]

    ggData <- copy(nodeLayout)
    ggData <- expr_dis[, .(celltype, avg_score)][ggData, on = "celltype"]
    ggData <- prop_dis[, .(celltype, avg_prop)][ggData, on = "celltype"]
    ggData[is.na(avg_prop), avg_prop := 0.01]
    ggData[, labelY_plot := Y - avg_prop * 0.002 - 0.10]

    ggData <- ggData[order(-avg_prop)]
    ggData <- as.data.frame(ggData)

    p <- ggplot(ggData, aes(X, Y))

    # Add each curved segment individually to honour per-row curvature
    for (k in seq_len(nrow(segLayout))) {
      p <- p + geom_curve(
        aes(x = X1, y = Y1, xend = X2, yend = Y2),
        color     = "grey40",
        curvature = segLayout$curv[k],
        data      = segLayout[k]
      )
    }

    p <- p +
      geom_point(aes(size = avg_prop, fill = avg_score), pch = 21, color = "grey20") +
      geom_text(aes(X, labelY_plot, label = celltype), size = 2.8) +
      scale_fill_gradientn(
        colors   = BROLLY_DIVERGING_PALETTE,
        limits   = score_limits,
        oob      = scales::squish,
        na.value = "grey80",
        name     = if (rebase_ctrl) "Pseudobulk\nScore\n(ref: ctrl HSC)" else "Pseudobulk\nScore\n(absolute)"
      ) +
      scale_size_continuous(
        limits = c(0, prop_limits[2]),
        range  = c(1, 12),
        name   = "Proportion\n(%)"
      ) +
      xlim(c(-1.05, 1.05)) +
      ylim(c(-0.40,  1.40)) +
      theme_void() +
      theme(
        plot.background = element_rect(fill = "white", color = NA),
        legend.position = if (show_legend) "right" else "none"
      )
    p
  }

  make_title_bar <- function(dis) {
    fill_col <- get_title_colour(dis)
    ggplot() +
      theme_void() +
      theme(
        plot.background = element_rect(fill = fill_col, color = NA),
        plot.margin     = margin(0, 0, 0, 0)
      ) +
      annotate("text", x = 0.5, y = 0.5,
               label    = dis,
               fontface = "bold",
               size     = 3.2,
               color    = "black")
  }

  make_titled_brolly <- function(dis, show_legend = FALSE) {
    plot_grid(
      make_title_bar(dis),
      make_brolly(dis, show_legend = show_legend),
      ncol        = 1,
      rel_heights = c(0.1, 1),
      align       = "v",
      axis        = "lr"
    )
  }

  # ── 10. Build grid ────────────────────────────────────────────────────────────
  blank_plot  <- ggplot() + theme_void()
  legend_grob <- get_legend(make_brolly("ctrl", show_legend = TRUE))

  plot_list <- lapply(seq_len(nrow(disease_grid)), function(i) {
    dis <- disease_grid$moldis[i]
    if (is.na(dis)) blank_plot else make_titled_brolly(dis)
  })

  plot_matrix <- lapply(1:3, function(r) {
    plot_grid(
      plotlist = plot_list[((r - 1) * 5 + 1):(r * 5)],
      nrow     = 1,
      align    = "hv",
      axis     = "tblr"
    )
  })

  main_grid  <- plot_grid(plotlist = plot_matrix, ncol = 1, align = "hv", axis = "tblr")
  final_plot <- plot_grid(main_grid, legend_grob, nrow = 1, rel_widths = c(1, 0.10))

  # ── 11. Save ──────────────────────────────────────────────────────────────────
  ggsave(
    final_plot,
    filename = output_path,
    width    = width,
    height   = height,
    dpi      = dpi,
    bg       = "white"
  )
  message("Saved: ", output_path)

  return(final_plot)
}

# ══════════════════════════════════════════════════════════════════════════════
# compute_pb_vst_expr()
# Preprocessing step for plot_expr_pb_brolly() - the expensive, GENE-SET-
# INDEPENDENT part of the pseudobulk-expression pipeline: group cells by
# (sample, celltype), sum raw counts per group via AggregateExpression, then
# DESeq2::vst-normalize the whole pseudobulk count matrix. This does NOT
# depend on which signature you're scoring, so run it ONCE per Seurat
# object/sample_col/min_cells combination, cache the result (e.g. via
# saveRDS), and reuse it across any number of gene sets - vst's fitting cost
# scales with the full gene set and the number of pseudobulk columns, so this
# step dominates total runtime and shouldn't be repeated per signature.
#
# Args:
#   seuHSPC    : Seurat object (raw counts needed, not just meta.data)
#   sample_col : metadata column identifying the sample for pseudobulking
#                (default "orig.ident")
#   min_cells  : minimum cells required for a (sample, celltype) pseudobulk
#                group to be kept (default 10) - avoids noisy low-count
#                pseudobulk profiles dominated by 1-2 cells.
#
# Returns a list:
#   pb_expr  : genes x pseudobulk-group matrix of vst-normalized expression
#   grp_meta : data.table (.pb_group, sample_id, celltype, moldis) - one row
#              per pseudobulk group, for mapping scores back to disease/celltype
# ══════════════════════════════════════════════════════════════════════════════
compute_pb_vst_expr <- function(
    seuHSPC,
    sample_col = "orig.ident",
    min_cells  = 10
) {
  requireNamespace("data.table", quietly = TRUE)
  requireNamespace("DESeq2",     quietly = TRUE)
  requireNamespace("SummarizedExperiment", quietly = TRUE)
  library(data.table)

  # ── 1. Pseudobulk grouping key: sample x celltype ────────────────────────────
  meta <- as.data.table(seuHSPC@meta.data, keep.rownames = FALSE)
  meta[, .sample_id := get(sample_col)]
  meta[, .pb_group := paste(.sample_id, l3_celltype, sep = "...")]
  seuHSPC$.pb_group <- meta$.pb_group

  grp_n       <- meta[, .N, by = .pb_group]
  keep_groups <- grp_n[N >= min_cells, .pb_group]
  message("compute_pb_vst_expr: ", length(keep_groups), " of ", nrow(grp_n),
          " (sample x celltype) pseudobulk groups kept (>= ", min_cells, " cells)")

  # ── 2. Aggregate raw counts per pseudobulk group ──────────────────────────────
  pb_counts <- Seurat::AggregateExpression(
    seuHSPC, assays = "RNA", group.by = ".pb_group", return.seurat = FALSE
  )$RNA
  pb_counts <- round(pb_counts[, intersect(colnames(pb_counts), keep_groups), drop = FALSE])

  # ── 3. DESeq2 vst normalization (the dominant cost in this pipeline) ─────────
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData   = data.frame(row.names = colnames(pb_counts)),
    design    = ~1
  )
  dds <- DESeq2::estimateSizeFactors(dds)
  vsd <- DESeq2::vst(dds)
  pb_expr <- SummarizedExperiment::assay(vsd)

  grp_meta <- unique(meta[, .(.pb_group, sample_id = .sample_id, celltype = l3_celltype, moldis)])
  grp_meta <- grp_meta[.pb_group %in% colnames(pb_expr)]

  list(pb_expr = pb_expr, grp_meta = grp_meta)
}

# ══════════════════════════════════════════════════════════════════════════════
# plot_expr_pb_brolly()
# Pseudobulk-EXPRESSION variant: unlike plot_pb_brolly() (which pseudobulks a
# per-cell AUCell statistic - itself a rank-based score that compresses badly
# toward zero for small gene sets, since it needs most of the gene set to
# land in a cell's top-ranked genes despite dropout), this scores a signature
# against ALREADY-PSEUDOBULKED, vst-normalized expression (see
# compute_pb_vst_expr() above, which must be run first and passed in as
# `pb_data`). Each gene is z-scored across all pseudobulk profiles, then each
# profile is scored as the simple mean z-score across the gene set
# (unweighted module score - no AUCell/per-cell rank statistic involved
# anywhere). Sample-level pseudobulk scores are then averaged across samples
# within each disease condition, same two-step equal-sample-weighting as
# plot_pb_brolly(). Everything else (proportion input, node/segment layout,
# disease grid, plotting) is identical to plot_brolly_grid()/plot_pb_brolly().
#
# Args:
#   pb_data     : list(pb_expr=, grp_meta=) as returned by compute_pb_vst_expr()
#   inpProp     : data.table with columns: molgrp_dis5, celltype, raw_prop, disease
#   genes       : character vector of gene symbols defining the signature
#                 (scored fresh against pb_data$pb_expr - no recomputation of
#                 the pseudobulk/vst step needed for a new gene set)
#   output_path : file path for PNG output
#   width/height/dpi : plot dimensions/resolution
#   rebase_ctrl : if TRUE (default), subtract the ctrl-HSC baseline as
#                 plot_brolly_grid() does; if FALSE, plot the absolute score.
# ══════════════════════════════════════════════════════════════════════════════
plot_expr_pb_brolly <- function(
    pb_data,
    inpProp,
    genes,
    output_path  = "outputs/2_DE/FindSig/brolly_disease_grid_exprpb.png",
    width        = 16,
    height       = 10,
    dpi          = 300,
    rebase_ctrl  = TRUE
) {

  # ── 0. Packages ─────────────────────────────────────────────────────────────
  requireNamespace("data.table", quietly = TRUE)
  requireNamespace("ggplot2",    quietly = TRUE)
  requireNamespace("cowplot",    quietly = TRUE)
  requireNamespace("RColorBrewer", quietly = TRUE)
  library(data.table); library(ggplot2); library(cowplot); library(RColorBrewer)

  pb_expr  <- pb_data$pb_expr
  grp_meta <- pb_data$grp_meta

  # ── 4. Z-score each gene across pseudobulk profiles; mean score over gene set ─
  genes_use <- intersect(genes, rownames(pb_expr))
  if (length(genes_use) < length(genes))
    warning(length(genes) - length(genes_use), " of ", length(genes),
            " genes missing from the pseudobulk expression matrix")
  pb_z     <- t(scale(t(pb_expr[genes_use, , drop = FALSE])))
  pb_score <- colMeans(pb_z, na.rm = TRUE)

  # ── 5. Map pseudobulk groups back to (sample, celltype, moldis), average
  #       sample-level scores within each disease x celltype group ────────────
  score_dt <- data.table(.pb_group = names(pb_score), pb_score = as.numeric(pb_score))
  score_dt <- merge(score_dt, grp_meta, by = ".pb_group")

  avgExpr <- score_dt[, .(
    avg_score = mean(pb_score, na.rm = TRUE),
    n_samples = .N
  ), by = .(moldis, celltype)]

  # ── 5b. Fix mbc.CML label ─────────────────────────────────────────────────────
  inpProp <- copy(inpProp)
  inpProp$molgrp_dis5[which(inpProp$disease == "mbcCML")] <- "mbc.CML"

  # ── 5c. Rebase scores relative to ctrl HSC (optional) ────────────────────────
  if (rebase_ctrl) {
    baseline <- avgExpr[moldis == "ctrl" & celltype == "HSC", avg_score]
    avgExpr[, avg_score := avg_score - baseline]
  }

  # ── 6. Average proportion per disease × cell type ────────────────────────────
  avgProp <- inpProp[, .(avg_prop = mean(raw_prop, na.rm = TRUE)),
                     by = .(moldis = molgrp_dis5, celltype)]

  # ── 7. Global colour scale limits ────────────────────────────────────────────
  score_limits <- if (rebase_ctrl) {
    c(-1, 1) * (mean(avgExpr$avg_score) + 2 * sd(avgExpr$avg_score))
  } else {
    range(avgExpr$avg_score, na.rm = TRUE)
  }
  prop_limits  <- c(0, max(avgProp$avg_prop, na.rm = TRUE))

  # ── 8. Node and segment layouts ──────────────────────────────────────────────
  nodeLayout <- data.table(
    celltype = c("HSC",  "LMPP", "MEP",  "CLP",  "CMP",  "ProB", "GMP",  "EOBM"),
    X        = c( 0.00, -0.60,   0.60,  -0.90,  -0.20,  -0.90,  -0.20,   0.40),
    Y        = c( 1.25,  0.75,   0.75,   0.25,   0.25,  -0.25,  -0.25,  -0.25)
  )

  segLayout <- data.table(
    X1   = c( 0.00,  0.00,  0.00, -0.60, -0.60, -0.90, -0.20),
    Y1   = c( 1.25,  1.25,  1.25,  0.75,  0.75,  0.25,  0.25),
    X2   = c(-0.60,  0.60,  0.40, -0.90, -0.20, -0.90, -0.20),
    Y2   = c( 0.75,  0.75, -0.25,  0.25,  0.25, -0.25, -0.25),
    curv = c(-0.20,  0.20,  0.15, -0.20,  0.20,  0.00,  0.00)
  )

  # ── 9. Disease grid ───────────────────────────────────────────────────────────
  disease_grid <- data.table(
    moldis = c(
      "ctrl",      "Prim.AML",  "Mye.AML",  "Ery.AML",   "Lym.AML",
      NA,          "Prim.MDS",  "Mye.MDS",  "Prim.CMML", "Lym.CMML",
      NA,          "mbc.CML",   "Ery.CML",  "Lym.CML",   "Lym.BALL"
    ),
    row = c(1,1,1,1,1, 2,2,2,2,2, 3,3,3,3,3),
    col = c(1,2,3,4,5, 1,2,3,4,5, 1,2,3,4,5)
  )

  # ── 10. Colour helpers ────────────────────────────────────────────────────────
  col_fills <- c(
    "ctrl" = "#E8D4C0",
    "Prim" = "#9291C9",
    "Mye"  = "#44A1A0",
    "Ery"  = "#B56576",
    "Lym"  = "#7392B7"
  )

  get_title_colour <- function(dis) {
    if (grepl("^Prim|^mbc", dis)) return(col_fills["Prim"])
    if (grepl("^Mye",        dis)) return(col_fills["Mye"])
    if (grepl("^Ery",        dis)) return(col_fills["Ery"])
    if (grepl("^Lym",        dis)) return(col_fills["Lym"])
    return(col_fills["ctrl"])
  }

  # ── 11. Inner plot builders ───────────────────────────────────────────────────
  make_brolly <- function(dis, show_legend = FALSE) {
    expr_dis <- avgExpr[moldis == dis]
    prop_dis <- avgProp[moldis == dis]

    ggData <- copy(nodeLayout)
    ggData <- expr_dis[, .(celltype, avg_score)][ggData, on = "celltype"]
    ggData <- prop_dis[, .(celltype, avg_prop)][ggData, on = "celltype"]
    ggData[is.na(avg_prop), avg_prop := 0.01]
    ggData[, labelY_plot := Y - avg_prop * 0.002 - 0.10]

    ggData <- ggData[order(-avg_prop)]
    ggData <- as.data.frame(ggData)

    p <- ggplot(ggData, aes(X, Y))

    for (k in seq_len(nrow(segLayout))) {
      p <- p + geom_curve(
        aes(x = X1, y = Y1, xend = X2, yend = Y2),
        color     = "grey40",
        curvature = segLayout$curv[k],
        data      = segLayout[k]
      )
    }

    p <- p +
      geom_point(aes(size = avg_prop, fill = avg_score), pch = 21, color = "grey20") +
      geom_text(aes(X, labelY_plot, label = celltype), size = 4.9) +
      scale_fill_gradientn(
        colors   = BROLLY_DIVERGING_PALETTE,
        limits   = score_limits,
        oob      = scales::squish,
        na.value = "grey80",
        name     = if (rebase_ctrl) "Average\nPseudobulk\nExpr. Score\n(ref: ctrl HSC)" else "Average\nPseudobulk\nExpr. Score"
      ) +
      scale_size_continuous(
        limits = c(0, prop_limits[2]),
        range  = c(1.3, 15.6),
        name   = "Proportion\n(%)"
      ) +
      xlim(c(-1.05, 1.05)) +
      ylim(c(-0.40,  1.40)) +
      theme_void() +
      theme(
        plot.background = element_rect(fill = "white", color = NA),
        legend.position = if (show_legend) "right" else "none",
        legend.title     = element_text(size = 15),
        legend.text      = element_text(size = 13)
      )
    p
  }

  make_title_bar <- function(dis) {
    fill_col <- get_title_colour(dis)
    ggplot() +
      theme_void() +
      theme(
        plot.background = element_rect(fill = fill_col, color = NA),
        plot.margin     = margin(0, 0, 0, 0)
      ) +
      annotate("text", x = 0.5, y = 0.5,
               label    = dis,
               fontface = "bold",
               size     = 5.6,
               color    = "black")
  }

  make_titled_brolly <- function(dis, show_legend = FALSE) {
    plot_grid(
      make_title_bar(dis),
      make_brolly(dis, show_legend = show_legend),
      ncol        = 1,
      rel_heights = c(0.1, 1),
      align       = "v",
      axis        = "lr"
    )
  }

  # ── 12. Build grid ────────────────────────────────────────────────────────────
  blank_plot  <- ggplot() + theme_void()
  legend_grob <- get_legend(make_brolly("ctrl", show_legend = TRUE))

  plot_list <- lapply(seq_len(nrow(disease_grid)), function(i) {
    dis <- disease_grid$moldis[i]
    if (is.na(dis)) blank_plot else make_titled_brolly(dis)
  })

  plot_matrix <- lapply(1:3, function(r) {
    plot_grid(
      plotlist = plot_list[((r - 1) * 5 + 1):(r * 5)],
      nrow     = 1,
      align    = "hv",
      axis     = "tblr"
    )
  })

  main_grid  <- plot_grid(plotlist = plot_matrix, ncol = 1, align = "hv", axis = "tblr")
  final_plot <- plot_grid(main_grid, legend_grob, nrow = 1, rel_widths = c(1, 0.10))

  # ── 13. Save ──────────────────────────────────────────────────────────────────
  ggsave(
    final_plot,
    filename = output_path,
    width    = width,
    height   = height,
    dpi      = dpi,
    bg       = "white"
  )
  message("Saved: ", output_path)

  return(final_plot)
}
