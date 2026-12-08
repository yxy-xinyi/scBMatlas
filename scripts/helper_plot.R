library(data.table)
library(stringr)
library(Matrix)
library(Seurat)
library(msigdbr)
library(reticulate)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(patchwork)
library(pheatmap)
library(UCell)
library(ComplexHeatmap)
library(circlize)
library(stats)
library(dplyr)
library(tidyr)
library(patchwork)

# Shared plotting helpers ----
.build_plot_df <- function(seu,
                           celltype_genes,
                           moldis_order = NULL,
                           assay        = "RNA",
                           slot_use     = "data") {
  
  # ── validate metadata columns ──────────────────────────────────────────────
  stopifnot("orig.ident not found"  = "orig.ident"  %in% colnames(seu@meta.data))
  stopifnot("l3_celltype not found" = "l3_celltype" %in% colnames(seu@meta.data))
  stopifnot("moldis not found"      = "moldis"      %in% colnames(seu@meta.data))
  
  all_celltypes <- sort(unique(seu@meta.data$l3_celltype))
  
  # ── validate cell types ────────────────────────────────────────────────────
  missing_ct <- setdiff(names(celltype_genes), all_celltypes)
  if (length(missing_ct))
    message("Cell types not in object, skipped: ", paste(missing_ct, collapse = ", "))
  celltype_genes <- celltype_genes[intersect(names(celltype_genes), all_celltypes)]
  if (!length(celltype_genes)) stop("None of the specified cell types were found.")
  
  # ── validate genes ─────────────────────────────────────────────────────────
  all_genes_req <- unique(unlist(celltype_genes))
  all_genes_ok  <- intersect(all_genes_req, rownames(seu))
  missing_genes <- setdiff(all_genes_req, rownames(seu))
  if (length(missing_genes))
    message("Genes not in object, skipped: ", paste(missing_genes, collapse = ", "))
  celltype_genes <- lapply(celltype_genes, function(g) intersect(g, all_genes_ok))
  celltype_genes <- Filter(function(g) length(g) > 0, celltype_genes)
  if (!length(celltype_genes)) stop("No valid gene-cell type combinations remain.")
  
  # ── ordered patient factor ─────────────────────────────────────────────────
  patient_meta <- seu@meta.data %>%
    select(orig.ident, moldis) %>%
    distinct()
  
  if (!is.null(moldis_order)) {
    patient_meta <- patient_meta %>%
      mutate(moldis = factor(moldis, levels = moldis_order)) %>%
      arrange(moldis, orig.ident)
  } else {
    patient_meta <- patient_meta %>% arrange(moldis, orig.ident)
  }
  
  unlabelled <- patient_meta %>% filter(is.na(moldis)) %>% pull(orig.ident)
  if (length(unlabelled))
    message("Patients with moldis not in moldis_order (appended at end): ",
            paste(unlabelled, collapse = ", "))
  
  patient_levels <- patient_meta$orig.ident
  
  # ── extract expression ─────────────────────────────────────────────────────
  seu_sub  <- subset(seu, subset = l3_celltype %in% names(celltype_genes))
  expr_mat <- as.data.frame(t(
    GetAssayData(seu_sub, assay = assay, layer = slot_use)[all_genes_ok, , drop = FALSE]
  ))
  meta_df <- seu_sub@meta.data[, c("orig.ident", "l3_celltype", "moldis"), drop = FALSE]
  
  plot_df <- cbind(meta_df, expr_mat) %>%
    pivot_longer(cols = all_of(all_genes_ok),
                 names_to  = "gene",
                 values_to = "expression") %>%
    mutate(orig.ident = factor(orig.ident, levels = patient_levels))
  
  # ── filter to valid gene-cell type pairs ───────────────────────────────────
  valid_pairs <- bind_rows(lapply(names(celltype_genes), function(ct)
    data.frame(l3_celltype = ct, gene = celltype_genes[[ct]], stringsAsFactors = FALSE)
  ))
  
  plot_df_filtered <- plot_df %>%
    inner_join(valid_pairs, by = c("l3_celltype", "gene"))
  
  list(
    plot_df        = plot_df_filtered,
    celltype_genes = celltype_genes,
    patient_levels = patient_levels,
    patient_meta   = patient_meta
  )
}


# Plottinh functions ----
# PlotLFC_perDisease: 
# Purpose: Plot LFC of gene sets of interest for each disease, provide list of genes to be annotated to compare with the plotted signature  
# Requires input: 
#   - lfc_mtx: An LFC matrix where rows are genes of interest and columns are diseases
#   - colDisease: color for all the diseases to be plotted (this function plots both myeloid and lymphoid diseases)
#   - annot_lst: List of genes to be annotated on the heatmap
#   - cutoff: LogFoldChange cutoff
PlotLFC_perDisease <- function(lfc_mtx, colDisease, annot_lst = NULL, cutoff = 3, gapcol = 10, show_row_names = TRUE){

  if(is.null(annot_lst))
    annot_lst = list(genes = rownames(lfc_mtx))
  
  lfc_mtx_toplot = lfc_mtx # plot NA as NA, but set NA=0 for clustering
  lfc_mtx[is.na(lfc_mtx)] = 0
  
  annot_col = data.frame(disease = colnames(lfc_mtx))
  rownames(annot_col) = colnames(lfc_mtx)
  
  if(is.numeric(cutoff)){
    lfc_mtx[lfc_mtx >  cutoff] <-  cutoff
    lfc_mtx[lfc_mtx < -cutoff] <- -cutoff
    col_fun <- colorRamp2(c(-cutoff, 0, cutoff), c("#2166AC", "#FFFFFF", "#F47B20")) #pal1 = c("#2C7BB6","#FCFBFD", "#FDAE61")
  }else{
    col_fun <- colorRamp2(c(min(lfc_mtx), median(lfc_mtx), max(lfc_mtx)), c("#2166AC", "#FFFFFF", "#F47B20"))
  }
  
  ## 4) Column “gap after 10th” → use a split to create a separator
  if (ncol(lfc_mtx) <= gapcol) {
    col_split <- rep("Myeloid", ncol(lfc_mtx))
  } else {
    col_split <- c(rep("Myeloid", gapcol), rep("Lymphoid", ncol(lfc_mtx) - gapcol))
  }
  col_split = factor(col_split, level = c("Myeloid","Lymphoid"))
  
  ## 5) Annotations
  # Accompanying plotting/annotation function
  make_yesno_row_anno <- function(mat, genesets, yes_col = "black", no_col = "white",
                                  width = unit(6, "mm"),
                                  annotation_name_side = "bottom") {
    
    rn <- rownames(mat)
    if (is.null(rn)) {
      stop("Matrix must have rownames for gene-based annotation.")
    }
    # Build a data.frame of Yes/No for each geneset
    annot_row <- as.data.frame(
      lapply(genesets, function(gs) {
        factor(ifelse(rn %in% gs, "Yes", "No"), levels = c("No", "Yes"))
      }),
      row.names = rn,
      check.names = FALSE
    )
    # Same Yes/No colors reused for each track
    rowcols <- c("Yes" = yes_col, "No" = no_col)
    col_list <- setNames(
      replicate(length(genesets), rowcols, simplify = FALSE),
      names(genesets)
    )
    rowAnnotation(
      df  = annot_row,
      col = col_list,
      annotation_name_side = annotation_name_side,
      width = width
    )
  }
  
  top_anno <- HeatmapAnnotation(
    df = annot_col,
    col = list(
      disease = colDisease  # named vector: names = disease levels, values = colors
    ),
    annotation_name_side = "left"
  )

  left_anno <- make_yesno_row_anno(
      mat      = lfc_mtx,
      genesets = annot_lst
    )


  ## 6) Clustering: rows Ward.D2; columns fixed order (no clustering)
  ##    Use Pearson/EUCLIDEAN as you prefer; here we keep Euclidean to mirror pheatmap default
  row_d <- dist(lfc_mtx, method = "euclidean")
  row_hc <- hclust(row_d, method = "ward.D2")
  
  ## 7) Show numbers like pheatmap::display_numbers = round(lfc_mtx, 3)
  #cell_lab <- round(lfc_mtx, 3)
  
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
    left_annotation = left_anno,
    show_row_names = show_row_names,
    show_column_names = TRUE,
    ## cutree_rows equivalent → split dendrogram into 4 groups:
    #row_split = 4,
    ## draw numbers in each cell
    # cell_fun = function(j, i, x, y, w, h, col) {
    #   val <- cell_lab[i, j]
    #   if (is.finite(val)) grid.text(as.character(val), x, y, gp = gpar(fontsize = 6))
    # },
    use_raster = FALSE,
    raster_quality = 2
  )
  return(ht)
}

# PlotGEX_perSample:
# Purpose: Plot expression of genes in given geneset of interest for each sample, provide list of genes to be annotated to compare with the plotted signature  
# Requires input: 
#   - lfc_mtx: An LFC matrix where rows are genes of interest and columns are diseases
#   - colDisease: color for all the diseases to be plotted (this function plots control, myeloid and lymphoid samples)
#   - annot_lst: List of genes to be annotated on the heatmap
#   - cutoff: LogFoldChange cutoff
PlotGEX_perSample <- function(gex_mtx, colDisease, disAnnot = "standard", disMap = NULL, annot_lst = NULL, disease_groups, cutoff = 3, col_split = FALSE, de_tobe_plotted = NULL){
  if(is.null(annot_lst))
    annot_lst = list(genes = rownames(gex_mtx))
  
  if(disAnnot == "standard"){  
    # disease annotation for each patient
    annot_col <- data.frame(
      disease = tstrsplit(colnames(gex_mtx), "-")[[2]],
      row.names = colnames(gex_mtx),
      check.names = FALSE
    )
    annot_col$disease[grep("CMML", annot_col$disease)] <- "CMML"
  }else if(disAnnot == "moldis"){
    annot_col <- data.frame(
      disease = disMap[colnames(gex_mtx)],
      row.names = colnames(gex_mtx),
      check.names = FALSE
    )
  }else{
    print("Which disease group??")
  }

  ## keep myeloid diseases only
  keep_cols <- which(annot_col$disease %in% disease_groups)
  gex_mtx      <- gex_mtx[, keep_cols, drop = FALSE]
  annot_col <- annot_col[keep_cols, , drop = FALSE]
  
  ## --- 2) Row annotations (Yes/No tracks) ---
  make_yesno_row_anno <- function(mat, genesets, yes_col = "black", no_col = "white",
                                  width = unit(6, "mm"),
                                  annotation_name_side = "bottom") {
    rn <- rownames(mat)
    if (is.null(rn)) {
      stop("Matrix must have rownames for gene-based annotation.")
    }
    # Build a data.frame of Yes/No for each geneset
    annot_row <- as.data.frame(
      lapply(genesets, function(gs) {
        factor(ifelse(rn %in% gs, "Yes", "No"), levels = c("No", "Yes"))
      }),
      row.names = rn,
      check.names = FALSE
    )
    # Same Yes/No colors reused for each track
    rowcols <- c("Yes" = yes_col, "No" = no_col)
    col_list <- setNames(
      replicate(length(genesets), rowcols, simplify = FALSE),
      names(genesets)
    )
    rowAnnotation(
      df  = annot_row,
      col = col_list,
      annotation_name_side = annotation_name_side,
      width = width
    )
  }
  
  
  ## --- 3) Cutoff and Colors (same palette, asymmetric handled by data range) ---
  if(is.numeric(cutoff)){
    gex_mtx[gex_mtx >  3] <-  3
    gex_mtx[gex_mtx < -3] <- -3
    col_fun <- colorRamp2(c(-cutoff, 0, cutoff), c("#2166AC", "#FFFFFF", "#F47B20"))
  }else{
    col_fun <- colorRamp2(c(min(gex_mtx), median(gex_mtx), max(gex_mtx)), c("#2166AC", "#FFFFFF", "#F47B20"))
  }
  
  ## --- 4) Annotations ---
  top_anno <- HeatmapAnnotation(
    df  = annot_col,
    col = list(disease = colDisease), # named vector: levels -> colors
    annotation_name_side = "left"
  )
  
  left_anno <- make_yesno_row_anno(
    mat      = gex_mtx,
    genesets = annot_lst
  )
  ## --- 6) Clustering (rows = Ward.D2, columns = fixed order like pheatmap) ---
  # pheatmap with method="ward.D2" implies Euclidean distance then Ward.D2 linkage
  row_d  <- stats::dist(gex_mtx, method = "euclidean")
  row_hc <- stats::hclust(row_d, method = "ward.D2")
  label_genes <- de_tobe_plotted
  
  ## --- 7) Build heatmap (row_split = 4 ≈ cutree_rows = 4) ---
  ht <- Heatmap(
    gex_mtx,
    name = "GEX",
    col = col_fun,
    na_col = "grey",#"#F2F2F2",
    cluster_rows = row_hc,
    cluster_columns = FALSE,
    #row_split = 2,
    column_split = col_split, 
    top_annotation  = top_anno,
    left_annotation = left_anno,
    show_row_names = TRUE,
    show_column_names = TRUE,          # hide all column labels
    column_labels = colnames(gex_mtx),#ifelse(colnames(gex_mtx) %in% "Lasry23-ctrl-M51-Control0182", colnames(gex_mtx), ""), 
    row_labels = ifelse(rownames(gex_mtx) %in% label_genes, rownames(gex_mtx), ""),  # only label selected genes
    row_names_gp = gpar(fontsize = 6),  # control font size
    use_raster = FALSE,
    raster_quality = 3
  )
  return(ht)
}

# Dot plot with disease annotation strip ═══════════════════════
# Args:
#   seu              Seurat object
#   celltype_genes   Named list: cell type → character vector of genes
#   moldis_order     Character vector giving disease-group display order
#   assay            Assay to pull expression from (default "RNA")
#   slot_use         Slot within assay (default "data")
#   add_ctrl_spacer  Insert a blank column gap between ctrl and disease patients
#   annotation_height  Relative height of the geom_tile annotation strip
#                      as a fraction of total plot height (default 0.06)
# Returns: a patchwork object (annotation strip / dot plot)

plot_patient_dots <- function(seu,
                              celltype_genes,
                              moldis_order      = NULL,
                              assay             = "RNA",
                              slot_use          = "data",
                              add_ctrl_spacer   = TRUE,
                              annotation_height = 0.06) {
  
  d <- .build_plot_df(seu, celltype_genes, moldis_order, assay, slot_use)
  plot_df        <- d$plot_df
  celltype_genes <- d$celltype_genes
  patient_levels <- d$patient_levels
  patient_meta   <- d$patient_meta
  
  disease_colours <- seu@misc$colMolDis
  moldis_present  <- if (!is.null(moldis_order))
    intersect(moldis_order, unique(plot_df$moldis))
  else
    sort(unique(plot_df$moldis))
  
  # ── optional ctrl spacer ───────────────────────────────────────────────────
  spacer_label <- "  "
  if (add_ctrl_spacer && "ctrl" %in% moldis_present) {
    ctrl_pts    <- patient_meta %>% filter(moldis == "ctrl")    %>% pull(orig.ident)
    disease_pts <- patient_meta %>% filter(moldis != "ctrl")    %>% pull(orig.ident)
    patient_levels_spaced <- c(as.character(ctrl_pts), spacer_label,
                               as.character(disease_pts))
  } else {
    patient_levels_spaced <- as.character(patient_levels)
  }
  
  # ── summarise for dot plot ─────────────────────────────────────────────────
  dot_df <- plot_df %>%
    group_by(orig.ident, moldis, l3_celltype, gene) %>%
    summarise(
      mean_expr = mean(expression),
      pct_expr    = mean(expression > 0) * 100,
      .groups     = "drop"
    ) %>%
    mutate(
      orig.ident = factor(orig.ident, levels = patient_levels_spaced),
      gene       = factor(gene, levels = rev(unique(unlist(celltype_genes))))
    )
  
  # ── annotation data: one row per patient, mapped to spaced levels ──────────
  annot_df <- patient_meta %>%
    mutate(
      orig.ident = factor(orig.ident, levels = patient_levels_spaced),
      moldis     = factor(moldis, levels = moldis_present),
      y          = 1L
    )
  
  # Spacer row (no fill — transparent)
  if (add_ctrl_spacer && "ctrl" %in% moldis_present) {
    annot_df <- bind_rows(
      annot_df,
      data.frame(orig.ident = factor(spacer_label, levels = patient_levels_spaced),
                 moldis     = NA_character_,
                 y          = 1L)
    )
  }
  
  # ── annotation strip ──────────────────────────────────────────────────────
  annot_strip <- ggplot(annot_df, aes(x = orig.ident, y = y, fill = moldis)) +
    geom_tile(colour = "white", linewidth = 0.3, na.rm = TRUE) +
    scale_fill_manual(values  = disease_colours,
                      limits  = moldis_present,
                      name    = "Disease",
                      na.value = "transparent") +
    scale_x_discrete(drop = FALSE) +
    theme_void() +
    theme(
      legend.position = "none",  # legend comes from dot plot
      plot.margin     = margin(0, 0, 0, 0)
    )
  
  # ── dot plot ───────────────────────────────────────────────────────────────
  n_ct <- length(celltype_genes)
  
  dot_plot <- ggplot(dot_df, aes(x = orig.ident, y = gene)) +
    geom_point(aes(size = pct_expr, colour = mean_expr)) +
    # dummy layer — invisible, exists only to generate the disease fill legend
    geom_point(aes(fill = moldis), shape = 22, size = 0, stroke = 0) +
    
    facet_wrap(~ l3_celltype, scales = "free_y", ncol = 2) +
    scale_colour_gradientn(
      colours = c("#FFFACD", "#FEC44F", "#D95F0E", "#7B2D8B", "#2D004B"),
      name    = "mean\nexpression"
    ) +
    scale_size_continuous(range = c(1, 8), name = "% expressing") +
    scale_x_discrete(drop = FALSE) +
    # disease colour legend shared with annotation strip
    scale_fill_manual(values  = disease_colours,
                      limits  = moldis_present,
                      name    = "Disease",
                      na.value = "transparent",
                      guide    = guide_legend(
                        override.aes = list(size = 4, shape = 22, stroke = 0.3)
                      )) +
    labs(x = "Patient (ordered by disease group)", y = NULL) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 7),
      strip.text       = element_text(size = 9, face = "bold"),
      panel.grid.major = element_line(colour = "grey92")
    )
  
  # ── combine: thin annotation strip on top, dot plot below ─────────────────
  annot_strip / dot_plot +
    plot_layout(heights = c(annotation_height, 1 - annotation_height))
}



# PlotHeatmap_GSEA: Select a subset of diease, plot the NES heatmap of the specified GSEA result of one given geneset 
# Purpose: Identify which geneset to focus on and find patterns across diseases
# Requires input: 
#   - oupGSEA: the GSEA result table 
#   - gs_cat: specifying the category of the gene set of examination, correspond to the category column in oupGSEA
#   - disease_groups: specifying the subset of disease of interest, the order will be perserved and clustering will not be performed 
#   - clust_disease: weather the heatmap clusters the columns
#   - padj_cutoff: set NES to 0 is padj cutoff is not met. Set to NULL is no filtering to be applied.
#   - outpath: directory to where the plot should be saved
#   - grp_name: name for the file to indicate the specified disease group

PlotHeatmap_GSEA <- function(oupGSEA, gs_cat = "myeleuk",disease_groups, clust_disease = FALSE, colDisease, padj_cutoff, outpath, grp_name){
  if(is.null(padj_cutoff)){
    tmpGSEA = oupGSEA[category == gs_cat][disease %in% disease_groups]
  }else{
    tmpGSEA = oupGSEA[category == gs_cat][disease %in% disease_groups][p.adjust < padj_cutoff]
  }
  
  tmp <- dcast(tmpGSEA, ID ~ disease, value.var = "NES")
  tmp <- as.matrix(data.frame(tmp[, -1], row.names = tmp$ID, check.names = FALSE))
  tmp <- tmp[, disease_groups] # order column by specified order
  tmp[is.na(tmp)] = 0
  annot_col = data.frame(disease = colnames(tmp))
  rownames(annot_col) = colnames(tmp)
  if(gs_cat == "hallmark")
    rownames(tmp) = gsub("HALLMARK_","",rownames(tmp))
  
  p = pheatmap(tmp,
           cluster_rows = TRUE,
           cluster_cols = clust_disease,
           annotation_col =  annot_col,
           annotation_colors = list(disease = colDisease),
           display_numbers = round(tmp,3),
           labels_row = rownames(tmp),
           fontsize = 8,
           height = 10,width = 12,
           filename = paste0(outpath, gs_cat,"_GSEA_",grp_name,"_pcutoff_",padj_cutoff,"heatmap.png")
  )
  return(p)
}


# PlotVolcano_NES: Plot NES against minus log 10 p value. Each disease visualized as a dot.
# Purpose: Examine which diseases has significant enrichemnt of the given signature 
# Requires input: 
#   - oupGSEA: the GSEA result table 
#   - gs_cat: specifying the category of the gene set of examination, correspond to the category column in oupGSEA
#   - colDisease: color code for each disease group included for the GSEA 
#   - outpath: directory to where the plot should be saved
PlotVolcano_NES <- function(oupGSEA, gs_cat = "myeleuk", gs_name , colDisease, outpath){
  tmpGSEA = oupGSEA[category == gs_cat][ID == gs_name]
  ggData = data.table(disease = tmpGSEA$disease, NES = tmpGSEA$NES, padj = tmpGSEA$p.adjust)
  ggData$minuslog10p = -log10(ggData$padj)
  p <- ggplot(ggData, aes(x = NES, y = minuslog10p, label = disease, color = disease)) +
    geom_hline(yintercept = -log10(0.05), color = "#555555", linetype = "dashed")+
    geom_point(size = 3) + 
    scale_color_manual(values = colDisease) +
    geom_text_repel(size = 3) +
    #geom_text(vjust = -1, hjust = 0.5, size = 3) + 
    theme_linedraw() + 
    labs(x = "NES", y = "-log10(adjusted p-value)", title = "Scatter Plot of NES vs logp") +
    theme(plot.title = element_text(hjust = 0.5))  # Center title
  ggsave(p, height = 4.5, width = 6, filename = paste0(outpath, "GSEA_",gs_name,"_NES_volcano.png"))
  return(p)
}


# PlotBox_ModuleScore (by disease): Plot patient level module score for given geneset; grouped by disease; T-test against control 
# Purpose: testing whether the signature expression is higher in disease than ctrl, test disease "specificity"
# Requires input: 
#   - gs_name: name of the geneset of interest
#   - gs_genes: vector of genes in the corresponding geneset 
#   - disease_groups: a vector of diseases to be compared against control
#   - colDisease: color code for each disease group included for the GSEA 
#   - outpath: directory to where the plot should be saved
PlotBox_ModuleScore = function(seu, gs_name, gs_genes, disease_groups, colDisease, outpath){
  #input the object, the geneset (just a name + gs file OR the corresponding genes as well), and the disease groups to be included in the analysis
  
  # current default is to recalculate module score
  # can implement such that if previously calculated than ignore, risk previous calculation being wrong...
  #seu = AddModuleScore(seu, features = list(gs_genes), name = paste0(gs_name, "_"), assay = "RNA")
  
  ### CHANGE TO UCELL
  if(!paste0(gs_name,"_UCell") %in% colnames(seu@meta.data)){
    gene_list = list()
    gene_list[[gs_name]] = gs_genes
    seu = AddModuleScore_UCell(seu, gene_list, name = "_UCell", assay = "RNA")
  } 
  
  # Aggregate module score for each cell type
  ggData = data.table(cellID = rownames(seu@meta.data), seu@meta.data)
  # ggData = ggData[, .(iGS = mean(.SD[[paste0(gs_name,"_1")]], na.rm = TRUE)), 
  #                 by = c("orig.ident","disease")] # "_1" is automatically added to the col for AddModuleScore
  ggData = ggData[, .(iGS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                  by = c("orig.ident","disease")] # "_1" not added for UCell Module score
  ggData$diseaseGrp = ggData$disease
  
  ggData$diseaseGrp = factor(ggData$diseaseGrp, levels = c("ctrl",disease_groups))
  comp_pairs = lapply(disease_groups, function(disease) c("ctrl", disease))
  p <- ggplot(ggData, aes(x = diseaseGrp  , y = iGS, fill = diseaseGrp)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(color="black", size=1, width=0.2, alpha=0.6) +
    theme_minimal() +
    scale_fill_manual(values = colDisease) +
    labs(title = paste("Boxplot of",gs_name,"for disease groups"),
         y = "Module Score",
         x = "Disease Group") + 
    stat_compare_means(comparisons = comp_pairs, method = "wilcox.test", method.args = list(alternative = "less"), label = "p.signif")#"p.format"
  
  ggsave(p, height = 6, width = 10, filename = paste0(outpath, gs_name, "_module_score_boxplot.png"))
  return(p)
}


PlotBox_ModuleScore_byCT = function(seu, gs_name, gs_genes, disease_groups, colDisease, outpath){
  if(!paste0(gs_name,"_UCell") %in% colnames(seu@meta.data)){
    gene_list = list()
    gene_list[[gs_name]] = gs_genes
    seu = AddModuleScore_UCell(seu, gene_list, name = "_UCell", assay = "RNA")
  } 
  
  # Generate BoxPlot #
  # Aggregate module score for each cell type
  ggData = data.table(cellID = rownames(seu@meta.data), seu@meta.data)
  ggData = ggData[, .(iGS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                  by = c("orig.ident", "l3_celltype","disease")] 
  ggData$diseaseGrp = ggData$disease
  ggData$diseaseGrp = factor(ggData$diseaseGrp, levels = c("ctrl",disease_groups))
  
  p = ggplot(ggData, aes(x = diseaseGrp  , y = iGS, fill = l3_celltype)) +
    geom_boxplot(outlier.shape = NA) +
    #geom_jitter(color="black", size=1.5, width=0.1, alpha=0.6) +
    theme_minimal() +
    scale_fill_manual(values = seu@misc$colL3) +
    labs(title = paste("Boxplot of",gs_name,"for disease groups"),
         y = "Module Score",
         x = "Disease Group") 
  # ggsave...
  return(p)
}

# PlotHeatmap_CelltypeSampleMS: plotting the average module score of each cell type in individual patients, 
# ordered by score of one cell type/ compartment average eg. "HSPC"
# Purpose: Understand within disease heterogeneity in signature expression
# Requires input: 
#   - gs_name: name of the geneset of interest
#   - gs_genes: vector of genes in the corresponding geneset 
#   - order_by: the samples will be ordered by the module score of the specified celltype or default HSPC 
#   - celltypes: vector of cell types proportion in HSPC to be plotted at the side bar
#   - disease_groups: a vector of diseases whose module score to be plotted
#   - colDisease: color code for each disease group included for the GSEA 
#   - outpath: directory to where the plot should be saved
#   - grp_name: name for the file to indicate the specified disease group
PlotHeatmap_CelltypeSampleMS = function(seu, gs_name, gs_genes, order_by = "HSPC", celltypes = NULL, disease_groups, colDisease, outpath, grp_name){
  
  #if(!paste0(gs_name,"_1") %in% colnames(seu@meta.data)). # paste0(gs_name,"_UCell")
  #  seu = AddModuleScore(seu, features = list(gs_genes), name = paste0(gs_name, "_"), assay = "RNA")
  if(!paste0(gs_name,"_UCell") %in% colnames(seu@meta.data)){
    gene_list = list()
    gene_list[[gs_name]] = gs_genes
    seu = AddModuleScore_UCell(seu, gene_list, name = "_UCell", assay = "RNA")
  } 
    
  ggData = data.table(cellID = rownames(seu@meta.data), seu@meta.data)
  
  # ggData2 is patient cell type level pseudobulk
  ggData2 = ggData[, .(iGS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                   by = c("orig.ident", "disease","OS", "l3_celltype")] # "_1" is automatically added to the col for AddModuleScore
  # ggData3 is patient sample level pseudobulk
  ggData3 = ggData[, .(iGS_HSPC = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                   by = c("orig.ident","disease","OS")]
  ggData3$l3_celltype = "HSPC"
  ggData3$iGS = ggData3$iGS_HSPC; ggData3$iGS_HSPC = NULL
  ggData2 = rbindlist(list(ggData2, ggData3))
  
  # order by module score of given cell type "order_by" or HSPC
  sample_seq =  ggData2[l3_celltype == order_by][order(-iGS)]$orig.ident # order by HSC module score
  sample_seq = c(sample_seq,setdiff(unique(ggData2$orig.ident),sample_seq)) # add back samples without HSC
  ggData2[, orig.ident := factor(orig.ident, levels = sample_seq)]  # Order factor levels
  
  ggData_plot = ggData2[disease %in% disease_groups]
  if(all(is.na(ggData_plot$OS))) ggData_plot$OS = 0   # check, if OS is all NA set to 0
  ggData_plot[disease == "ctrl", OS := (max(ggData_plot$OS, na.rm = TRUE)+0.5)] # ctrl adpots max OS
  # Comment the line below if you want the NA OS to be black
  ggData_plot[is.na(OS), OS := max(ggData_plot$OS, na.rm = TRUE)] # disease without OS also adopts max OS
  # If none of the samples have an OS: black = diseased, white = control
  # IF any one of the samples have an OS: white = control or those samples without an OS
  
  annotation_data <- unique(ggData_plot[, .(orig.ident, disease, OS)])
  annotation_data$OS[is.na(annotation_data$OS)] = 0
  annotation_data[, orig.ident := factor(orig.ident, levels = sample_seq)]
  
  phmdt = dcast(ggData_plot, orig.ident ~ l3_celltype, value.var = "iGS")
  rn = phmdt$orig.ident; phmdt$orig.ident = NULL
  phmdt = as.matrix(phmdt); rownames(phmdt) = rn 
  
  annot_row = data.frame(disease = annotation_data$disease, OS = annotation_data$OS)
  rownames(annot_row) = annotation_data$orig.ident
  annot_row$OS[is.infinite(annot_row$OS)] = 0 # for those without OS
  # Get celltype proportion
  ggData_iCTprop = prop.table(table(ggData$orig.ident, ggData$l3_celltype), margin = 1) # use counts 
  for (iCT in celltypes){
    annot_row[[(paste0(iCT,"_Prop"))]] = ggData_iCTprop[rownames(annot_row),iCT]
  }
  
  p <- pheatmap(phmdt,
                cluster_rows=FALSE, cluster_cols=FALSE,
                annotation_row = annot_row,
                color = viridis::viridis(500),
                border_color = "NA",
                fontsize = 6,
                annotation_colors = list(disease = colDisease[disease_groups],
                                         OS = colorRampPalette(c("black", "white"))(100)),
                height = 8, width = 6,
                filename = paste0(outpath, gs_name, "_", grp_name,"_by",order_by, "_CtBySamp_heatmap.png"))
  return(p)
}


# Plot_PropRegCheck: plot population module score against cell type module score and cell type proportion, calculate correlation
# Purpose: when a signature is high in HSPC level, check which is the dominating cell type. 
# Is the signature expression high due to high proportion of given cell type (high correlation between pop_MS and prop) or
# Is the signature expression high due to some sort of regulation (high correlation between pop_MS and ct_MS)
# Requires input: 
#   - gs_name: name of the geneset of interest
#   - gs_genes: vector of genes in the corresponding geneset 
#   - disease_groups: a vector of diseases (and or control) whose module score to be plotted
#   - colDisease: color code for each disease group 
#   - iCelltype: selected celltype
#   - outpath: directory to where the plot should be saved
#   - grp_name: name for the file to indicate the specified disease group
Plot_PropRegCheck = function(seu, gs_name, gs_genes, disease_group, colDisease, iCelltype, outpath, grp_name){
  
  #if(!paste0(gs_name,"_1") %in% colnames(seu@meta.data)). # paste0(gs_name,"_UCell")
  #  seu = AddModuleScore(seu, features = list(gs_genes), name = paste0(gs_name, "_"), assay = "RNA")
  if(!paste0(gs_name,"_UCell") %in% colnames(seu@meta.data)){
    gene_list = list()
    gene_list[[gs_name]] = gs_genes
    seu = AddModuleScore_UCell(seu, gene_list, name = "_UCell", assay = "RNA")
  } 
  
  ggData = data.table(cellID = rownames(seu@meta.data), seu@meta.data)
  
  # Obtain population/compartment level module score 
  dt = ggData[, .(HSPC_MS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
              by = c("orig.ident", "disease")] 
  dt = dt[disease %in% disease_group]
  # Obtain cell type level module score 
  dt_iCT = ggData[, .(iCT_MS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                  by = c("orig.ident", "disease", "l3_celltype")] # "_1" is automatically added to the col for AddModuleScore
  dt_iCT = dt_iCT[disease %in% disease_group][l3_celltype == iCelltype]
  dt = merge(dt, dt_iCT[,.(orig.ident,iCT_MS)], by = "orig.ident") # samples without iCelltype is dropped
  # Obtain cell type proportion
  ggData_iCTprop = prop.table(table(ggData$orig.ident, ggData$l3_celltype), margin = 1) # use counts 
  dt[, iCT_Prop := ggData_iCTprop[dt$orig.ident,iCelltype]]
  cor1 = cor(dt$HSPC_MS, dt$iCT_MS , method = "spearman")
  cor2 = cor(dt$HSPC_MS, dt$iCT_Prop , method = "spearman")
  
  p1 = ggplot(dt, aes(x = iCT_MS, y = HSPC_MS, color = disease)) + 
    geom_point() + scale_color_manual(values = colDisease) +
    theme_light() +
    labs(title = paste("Population Score VS Cell Type Score \n Spearman =", round(cor1,4)), 
         x = paste(iCelltype, "Module Score"), y = "Population Module Score") +
    geom_smooth(method = "lm", color = "grey", se = FALSE, linetype = "dashed", alpha = 0.7)  # Trend line
  
  p2 = ggplot(dt, aes(x = iCT_Prop, y = HSPC_MS, color = disease)) + 
    geom_point() + scale_color_manual(values = colDisease) +
    theme_light() +
    labs(title = paste("Population Score VS Cell Type Proportion \n Spearman =", round(cor2,4)), 
         x = paste(iCelltype, "Proportion"), y = "Population Module Score") +
    geom_smooth(method = "lm", color = "grey", se = FALSE, linetype = "dashed", alpha = 0.7)  # Trend line
  
  ggsave(p1+p2, height = 5, width = 10, filename = paste0(outpath, gs_name,"_",grp_name,"_",iCelltype, "_PropRegCheck.png"))
  return(p1+p2)
} 

# Plot_PropRegCheck_SingleDis: plot population module score against cell type module score and cell type proportion, calculate correlation
# Requires input: 
#   - iDisease: selected disease
Plot_PropRegCheck_SingleDis = function(seu, gs_name, gs_genes, iDisease, colDisease, iCelltype, outpath){

  #if(!paste0(gs_name,"_1") %in% colnames(seu@meta.data)). # paste0(gs_name,"_UCell")
  #  seu = AddModuleScore(seu, features = list(gs_genes), name = paste0(gs_name, "_"), assay = "RNA")
  if(!paste0(gs_name,"_UCell") %in% colnames(seu@meta.data)){
    gene_list = list()
    gene_list[[gs_name]] = gs_genes
    seu = AddModuleScore_UCell(seu, gene_list, name = "_UCell", assay = "RNA")
  } 
  
  ggData = data.table(cellID = rownames(seu@meta.data), seu@meta.data)
  
  # Obtain population/compartment level module score 
  dt = ggData[, .(HSPC_MS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
              by = c("orig.ident", "disease")] 
  dt = dt[disease %in% iDisease]
  # Obtain cell type level module score 
  dt_iCT = ggData[, .(iCT_MS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                  by = c("orig.ident", "disease", "l3_celltype")] # "_1" is automatically added to the col for AddModuleScore
  dt_iCT = dt_iCT[disease %in% iDisease][l3_celltype == iCelltype]
  dt = merge(dt, dt_iCT[,.(orig.ident,iCT_MS)], by = "orig.ident") # samples without iCelltype is dropped
  # Obtain cell type proportion
  ggData_iCTprop = prop.table(table(ggData$orig.ident, ggData$l3_celltype), margin = 1) # use counts 
  dt[, iCT_Prop := ggData_iCTprop[dt$orig.ident,iCelltype]]
  cor1 = cor(dt$HSPC_MS, dt$iCT_MS , method = "spearman")
  cor2 = cor(dt$HSPC_MS, dt$iCT_Prop , method = "spearman")
  
  p1 = ggplot(dt, aes(x = iCT_MS, y = HSPC_MS, color = disease)) + 
    geom_point() + scale_color_manual(values = colDisease) +
    theme_light() +
    labs(title = paste("Population Score VS Cell Type Score \n Spearman =", round(cor1,4)), 
         x = paste(iCelltype, "Module Score"), y = "Population Module Score") +
    geom_smooth(method = "lm", color = "grey", se = FALSE, linetype = "dashed", alpha = 0.7)  # Trend line
  
  p2 = ggplot(dt, aes(x = iCT_Prop, y = HSPC_MS, color = disease)) + 
    geom_point() + scale_color_manual(values = colDisease) +
    theme_light() +
    labs(title = paste("Population Score VS Cell Type Proportion \n Spearman =", round(cor2,4)), 
         x = paste(iCelltype, "Proportion"), y = "Population Module Score") +
    geom_smooth(method = "lm", color = "grey", se = FALSE, linetype = "dashed", alpha = 0.7)  # Trend line
  
  ggsave(p1+p2, height = 5, width = 10, filename = paste0(outpath, gs_name,"_",iDisease,"_",iCelltype, "_PropRegCheck.png"))
  return(p1+p2)
} 


# Plot_SigAssociationTest: plot population module score against disease group or overall survival, calculate correlation
# Purpose: test whether the signature segregates the patients within given disease
# Requires input: 
#   - seu: process the metatdata such that "Assoc_group" is how one would like the samples to be grouped into ordinal disease groups
#   - gs_name: name of the geneset of interest
#   - gs_genes: vector of genes in the corresponding geneset 
#   - disease_groups: a vector of diseases whose module score to be plotted, factor level ordered from low severity to high severity
#   - isOrdinal: whether the association test is done on ordinal disease grouping (or continuous variable OS when FALSE)
#   - outpath: directory to where the plot should be saved
#   - grp_name: name for the file to indicate the specified disease group
Plot_SigAssociationTest = function(seu, gs_name, gs_genes, disease_groups, isOrdinal, colDisease, outpath, grp_name){
  
  #if(!paste0(gs_name,"_1") %in% colnames(seu@meta.data)). # paste0(gs_name,"_UCell")
  #  seu = AddModuleScore(seu, features = list(gs_genes), name = paste0(gs_name, "_"), assay = "RNA")
  if(!paste0(gs_name,"_UCell") %in% colnames(seu@meta.data)){
    gene_list = list()
    gene_list[[gs_name]] = gs_genes
    seu = AddModuleScore_UCell(seu, gene_list, name = "_UCell", assay = "RNA")
  } 
  
  ggData = data.table(cellID = rownames(seu@meta.data), seu@meta.data)
  
  if(isOrdinal){
    dt = ggData[, .(iGS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                by = c("orig.ident", "disease", "Assoc_group")] 
    dt = dt[disease %in% disease_groups] # filter for selected disease group, disease group must be ordered from low to high
    dt$Assoc_group_ordinal = as.numeric(factor(dt$Assoc_group, levels = disease_groups))
    #cor.test(dt$Assoc_group_ordinal, dt$iGS ,method = "spearman") 
    kendall = cor.test(dt$Assoc_group_ordinal, dt$iGS ,method = "kendall") 
    p = ggplot(dt, aes(x = disease, y = iGS, color = disease)) + 
      geom_point() + scale_color_manual(values = colDisease) +
      theme_light() +
      geom_smooth(aes(group = 1), method = "lm", color = "red")+
      labs(title = paste0("Population Module Score against Disease Group (",grp_name,") \n Kendall's tau = ", round(kendall$estimate,4)), 
           x = "Disease Group", y = "Population Module Score") 
    ggsave(p, height = 4, width = 6, filename = paste0(outpath, gs_name,"_",grp_name, "_SigAssocTest.png"))
    
    # isOrdinal == F, assume interval variable
  }else{
    dt = ggData[, .(iGS = mean(.SD[[paste0(gs_name,"_UCell")]], na.rm = TRUE)),
                by = c("orig.ident", "disease", "OS")] 
    dt = dt[disease %in% disease_groups] # filter for selected disease group, disease group must be ordered from low to high
    dt = dt[!is.na(OS)] # in case some sample in the given disease category does not  
    #dt = dt[!(orig.ident %in% c("Lasry23-AML-M74-AML0160", "Lasry23-AML-F81-AML3050"))] # remove bugger
    cor = cor(dt$OS, dt$iGS, method = "spearman")
    p = ggplot(dt, aes(x = OS, y = iGS, color = disease)) + 
      geom_point() + scale_color_manual(values = colDisease) +
      #geom_text(aes(label = orig.ident), vjust = -1, hjust = 0.5) +
      theme_light() +
      labs(title = paste0("Population Module Score against OS (",grp_name,") \n Spearman = ", round(cor,4)), 
           x = "Overall Survival", y = "Population Module Score" ) +
      geom_smooth(method = "lm", color = "grey", se = FALSE, linetype = "dashed", alpha = 0.7)  # Trend line
    ggsave(p, height = 5, width = 5, filename = paste0(outpath, gs_name,"_",grp_name,  "_SigAssocTest.png"))
    
  }
}

#
PlotHeatmap_LFC <- function(ds_res, gs_name, gs_genes, clust_disease = FALSE, disease_groups, colDisease,outpath, grp_name){
  
  tmp <- dcast(de_res, gene ~ disease, value.var = "log2FoldChange")
  
  tmp <- as.matrix(data.frame(tmp[, -1], row.names = tmp$gene, check.names = FALSE))
  gs_genes = gs_genes[gs_genes %in% rownames(tmp)] # only keep those genes with a LFC value
  # c("CMML", "MDS", "pedAML", "AML", "sAML", "tAML","mbcCML","cmbcCML","bCML","aCML", "clbcCML", "lbcCML", "BALLdn", "MM")
  tmp <- tmp[gs_genes, disease_groups] # order column by specified order
  tmp[is.na(tmp)] = 0
  
  annot_col = data.frame(disease = colnames(tmp))
  rownames(annot_col) = colnames(tmp)
  
  # clipping performed to make positive and negative LFC more balanced
  clip = min(max(tmp), -min(tmp))
  #clip = 0.8*clip 
  #clip = 4
  tmp[tmp>clip] = clip
  tmp[tmp<(-clip)] = -clip
  
  pheatmap(tmp,
           cluster_rows = TRUE,
           cluster_cols = clust_disease,
           color = colorRampPalette(c("royalblue", "white", "darkorange"))(50),
           annotation_col =  annot_col,
           annotation_colors = list(disease = colDisease),
           display_numbers = round(tmp,2),
           labels_row = rownames(tmp),
           fontsize = 6,# fontsize = 8,
           height = 8, width = 6, # height = 10, width = 8,
           #gaps_col = c(10),
           filename = paste0(outpath, gs_name,"_LFC_",grp_name,"_heatmap.png"))
  
}


# Plotting stat test and pvalue  ----
p_to_asterisks <- function(p) {
  if (p < 0.0001) return("****")
  else if(p<0.001) return ("***")
  else if (p < 0.01) return("**")
  else if (p < 0.05) return("*")
  else return("ns")  # not significant
}
