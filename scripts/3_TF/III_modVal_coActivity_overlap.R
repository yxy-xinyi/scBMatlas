library(Seurat)
library(data.table)
library(AUCell)

gene_module_map = readRDS(file = "outputs/3_TF/RegNet_May/gene_module_map.rds")
sel_reg = unique(gene_module_map$TF)
HSC_sig_com = gene_module_map$module; names(HSC_sig_com) = gene_module_map$gene
TF_info_list <- readRDS("outputs/3_TF/RegNet_May/TF_info_list.rds")
COMM_COLS = TF_info_list$col_code
seuHSPC <- readRDS("outputs/2_DE/seuHSPC_processed.rds")
inpReg = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")
reg_gene_list <- split(gene_module_map$gene, gene_module_map$module)

# Co-activity ---- 
# recalculate AUCell score for each regulon
cells_rankings <- AUCell_buildRankings(seuHSPC@assays$RNA$counts)
AUCell = AUCell_calcAUC(reg_gene_list, cells_rankings)

for(i in names(reg_gene_list)){
  seuHSPC[[paste0("SIG_",i,"_AUCell")]]= AUCell@assays@data$AUC[i,]
}

saveRDS(seuHSPC@meta.data, "outputs/3_TF/RegNet_May/seuHSPC_moduleAUCell_metadata.rds")

#seuHSPC@meta.data = seuHSPC_moduleAUCell_metadata

# Subset and plot co-activity
coi    <- "HSC"
seuSub <- subset(seuHSPC, l3_celltype == coi)
#seuSub <- subset(seuSub, disease == "ctrl") ############ choose population
meta   <- as.data.table(seuSub@meta.data, keep.rownames = "cell")

regulon_cols <- grep("^REGULON_.*_AUCell$", colnames(meta), value = TRUE)
dt_au <- melt(meta[, c("cell", "orig.ident", "moldis", regulon_cols), with = FALSE],
              id.vars = c("cell", "orig.ident", "moldis"),
              variable.name = "Regulon", value.name = "AUCell")

dt_sample    <- dt_au[, .(MeanScore = mean(AUCell, na.rm = TRUE)),
                      by = .(orig.ident, moldis, Regulon)]
# 1. Pivot to wide matrix: rows = samples, cols = regulons (sel_reg only)
#    Strip REGULON_ prefix and _AUCell suffix to get bare TF names for matching
dt_wide <- dcast(
  dt_sample[Regulon %in% paste0("REGULON_", sel_reg, "_AUCell")],
  orig.ident ~ Regulon,
  value.var = "MeanScore"
)
mat <- as.matrix(dt_wide[, -"orig.ident"])
rownames(mat) <- dt_wide$orig.ident

# Clean column names to bare TF names (matching sel_reg / HSC_sig_com names)
colnames(mat) <- gsub("^REGULON_|_AUCell$", "", colnames(mat))

# Keep only regulons present in both the matrix and community vector
shared_regs <- intersect(colnames(mat), names(HSC_sig_com))
mat         <- mat[, shared_regs]

# 2. Pairwise Pearson correlation across samples (regulons as variables)
cor_mat <- cor(mat, use = "pairwise.complete.obs", method = "spearman")

# 3. Order regulons by community membership
com_dt <- data.table(
  TF        = names(HSC_sig_com),
  Module = HSC_sig_com
)[TF %in% shared_regs][order(Module)]

reg_order <- com_dt$TF
cor_mat   <- cor_mat[reg_order, reg_order]

# 4. Build annotation for Module blocks
Module_labels <- setNames(as.character(com_dt$Module), com_dt$TF)
ann_col <- data.frame(
  Module = factor(Module_labels[reg_order]),
  row.names = reg_order
)

# 5. Plot heatmap
library(ComplexHeatmap)
library(circlize)

MOD_COLS <-COMM_COLS
ann_colors <- list(Module = MOD_COLS)

#hc <- hclust(as.dist(1 - pmax(cor_mat, 0)), method = "ward.D2")
hc = TRUE
ht_clust = Heatmap(
  cor_mat,
  name = "Spearman Corr",   # legend title
  col = circlize::colorRamp2(
    c(-1, 0, 1),
    c("#2166AC", "white", "#B2182B")
  ),
  cluster_rows = hc,
  cluster_columns = hc,
  clustering_distance_rows    = "euclidean",
  clustering_distance_columns = "euclidean",
  clustering_method_rows      = "ward.D2",
  clustering_method_columns   = "ward.D2", #
  top_annotation = HeatmapAnnotation(
    df = ann_col,col = ann_colors,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold")),
  left_annotation = rowAnnotation(
    df = ann_col,col = ann_colors,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
    #annotation_name_gp = grid::gpar(fontsize = 8, fontface = "bold"), #legend
    show_legend = FALSE 
  ),
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 8),
  column_title = "Regulon Co-activity in HSC",
  column_title_gp = grid::gpar(fontsize = 12, fontface = "bold")
)
ht_clust


#png("outputs/2_DE/TF_Network/regulon_coactivity_heatmap_spearman_disOnly_clustered.png", width = 1800, height = 1600, res = 300)
#png("outputs/2_DE/TF_Network/regulon_coactivity_heatmap_spearman_ctrl_clustered.png", width = 1800, height = 1600, res = 300)
png("outputs/3_TF/RegNet_May/regulon_coactivity_heatmap_spearman_full_clustered.png", width = 1800, height = 1600, res = 300)
draw(
  ht_clust,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legend = TRUE
)
dev.off()


# Target Overlaps ----
shared_regs <- sel_reg
reg_gene_list <- lapply(sel_reg, function(r) {
  unlist(inpReg[TF == r]$targets)
}); names(reg_gene_list) = sel_reg
reg_gene_list_filt <- reg_gene_list[shared_regs]

n   <- length(shared_regs)
tfs <- shared_regs  # already ordered by module via reg_order above

# Pre-compute set sizes
set_sizes <- sapply(reg_gene_list_filt, length)

# Initialise matrices
jaccard_mat  <- matrix(0, n, n, dimnames = list(tfs, tfs))
overlap_mat  <- matrix(0, n, n, dimnames = list(tfs, tfs))
hyper_pval_mat <- matrix(1, n, n, dimnames = list(tfs, tfs))  # default p-value = 1
N_universe <- uniqueN(inpReg$targets)

for (i in seq_len(n)) {
  for (j in seq_len(n)) {
    if (i == j) {
      jaccard_mat[i, j]  <- 1
      overlap_mat[i, j]  <- 1
      next
    }
    A <- reg_gene_list_filt[[i]]
    B <- reg_gene_list_filt[[j]]
    inter <- length(intersect(A, B))
    uni   <- length(union(A, B))
    jaccard_mat[i, j]  <- if (uni   > 0) inter / uni              else 0
    overlap_mat[i, j]  <- if (min(set_sizes[i], set_sizes[j]) > 0)
      inter / min(set_sizes[i], set_sizes[j]) else 0
    
    hyper_pval_mat[i, j] <- phyper(
      q          = inter - 1,
      m          = set_sizes[i],
      n          = N_universe - set_sizes[i],
      k          = set_sizes[j],
      lower.tail = FALSE)
  }
}

# Flatten, correct, and re-inflate (excluding diagonal)
diag_idx <- which(row(hyper_pval_mat) == col(hyper_pval_mat))
off_diag  <- hyper_pval_mat[-diag_idx]
hyper_padj_mat <- hyper_pval_mat
hyper_padj_mat[-diag_idx] <- p.adjust(off_diag, method = "BH")

hyper_padj_mat_plot <- hyper_padj_mat

# Set diagonal to NA (self-comparison is meaningless for a p-value heatmap)
diag(hyper_padj_mat_plot) <- NA

# Clip p-values to a minimum floor to avoid -Inf after log transform
#    (extremely small p-values like 1e-300 would otherwise dominate the scale)
hyper_padj_mat_plot <- pmax(hyper_padj_mat_plot, 1e-10)

# -log10 transform so that significant pairs (small p) show as HIGH values
#    (more intuitive: dark colour = significant)
hyper_padj_mat_plot <- -log10(hyper_padj_mat_plot)

# Cap the upper end to prevent one extremely significant pair 
#    from washing out all contrast in the rest of the matrix
upper_cap <- quantile(hyper_padj_mat_plot, 0.99, na.rm = TRUE)
hyper_padj_mat_plot <- pmin(hyper_padj_mat_plot, upper_cap)

# Re-order both matrices to match community block order (same as cor_mat)
jaccard_mat <- jaccard_mat[reg_order, reg_order]
overlap_mat <- overlap_mat[reg_order, reg_order]
hyper_padj_mat_plot <- hyper_padj_mat_plot[reg_order, reg_order]

#hc_j <- hclust(as.dist(1 - jaccard_mat), method = "ward.D2")
hc_j = TRUE
ht_jaccard_clust <- Heatmap(
  jaccard_mat,
  name = "Jaccard",
  col = colorRamp2(c(0, 0.5, 1), c("white", "#E8917A", "#B30000")),
  cluster_rows    = hc_j,
  cluster_columns = hc_j,
  clustering_distance_rows    = "euclidean",
  clustering_distance_columns = "euclidean",
  clustering_method_rows      = "ward.D2",
  clustering_method_columns   = "ward.D2",
  top_annotation  = HeatmapAnnotation(
    df  = ann_col, col = ann_colors,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold")
  ),
  left_annotation = rowAnnotation(
    df  = ann_col, col = ann_colors,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
    show_legend = FALSE
  ),
  show_row_names    = TRUE,
  show_column_names = TRUE,
  row_names_gp      = grid::gpar(fontsize = 8),
  column_names_gp   = grid::gpar(fontsize = 8),
  column_title      = "Regulon Target Overlap (Jaccard) — clustered",
  column_title_gp   = grid::gpar(fontsize = 12, fontface = "bold"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    v <- jaccard_mat[i, j]
    if (v > 0.1 & i != j)
      grid.text(sprintf("%.2f", v), x, y, gp = gpar(fontsize = 6))
  }
)

ht_jaccard_clust

png("outputs/3_TF/RegNet_May/regulon_target_overlap_jaccard_clustered.png",
    width = 1800, height = 1600, res = 300)
draw(ht_jaccard_clust,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = TRUE)
dev.off()



ht_hypergeom_clust <- Heatmap(
  hyper_padj_mat_plot,
  name = "Hyper Geom",
  col = colorRamp2(c(0, upper_cap/2, upper_cap), c("white", "#E8917A", "#B30000")),
  cluster_rows    = TRUE,
  cluster_columns = TRUE,
  clustering_distance_rows    = "euclidean",
  clustering_distance_columns = "euclidean",
  clustering_method_rows      = "ward.D2",
  clustering_method_columns   = "ward.D2",
  top_annotation  = HeatmapAnnotation(
    df  = ann_col, col = ann_colors,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold")
  ),
  left_annotation = rowAnnotation(
    df  = ann_col, col = ann_colors,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
    show_legend = FALSE
  ),
  show_row_names    = TRUE,
  show_column_names = TRUE,
  row_names_gp      = grid::gpar(fontsize = 8),
  column_names_gp   = grid::gpar(fontsize = 8),
  column_title      = "Regulon Target Overlap (Hyper Geom) — clustered",
  column_title_gp   = grid::gpar(fontsize = 12, fontface = "bold"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    v <- jaccard_mat[i, j]
    if (v > 5 & i != j)
      grid.text(sprintf("%.2f", v), x, y, gp = gpar(fontsize = 6))
  }
)
ht_hypergeom_clust

png("outputs/3_TF/RegNet_May/regulon_target_overlap_hypergeom_clustered.png",
    width = 1800, height = 1600, res = 300)
draw(ht_hypergeom_clust,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = TRUE)
dev.off()

