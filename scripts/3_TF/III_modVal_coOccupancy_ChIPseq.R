# =============================================================================
# TF Co-occupancy Analysis — Gene-based Jaccard Similarity
# =============================================================================
#
# WHAT THIS SCRIPT DOES:
#   For each pair of TFs, computes Jaccard similarity over the SET of target
#   genes that have promoter ChIP-seq peaks (from ReMap). Produces:
#     - Clustered heatmaps (genome-wide and target-gene-restricted)
#     - Network plots coloured by module
#   All analyses run for: (1) leukemic only, (2) healthy only, (3) pooled.
#
# INPUTS (all inherited from your existing script — run after it):
#   - results        : data.table from your existing script with columns:
#                      TF, target_gene, cell_type, isHeme, isLeuk
#   - pairs          : data.table with columns TF, targets (the regulon)
#   - inpSig         : data.table/list with column `gene` (20 signature genes)
#   - sel_TF         : character vector of TF names
#   - Module assignments defined in this script (edit if needed)
#
# OUTPUTS (saved to OUTPUT_DIR):
#   - Heatmaps: PNG files for each scope x context combination
#   - Network plots: PNG files for each scope x context combination
#
# DEPENDENCIES:
#   install.packages(c("data.table","ggplot2","igraph","ggraph","viridis",
#                      "pheatmap","RColorBrewer","tidyr"))
# =============================================================================

library(data.table)
library(ggplot2)
library(igraph)
library(ggraph)
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(tidyr)


# INPUT -----
inpSig <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
inpReg <- fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")
remap_file <- "inputs/CHIP-seq/remap2022_all_macs2_hg38_v1_0.bed.gz"
sel_TF = c("SPI1","CEBPA","CEBPB","CEBPD","ELF4","ATF4",
           "JUNB","KLF2","KLF6","STAT6",
           "IRF7","STAT1","IRF2","FLI1","GATA2")
inpReg_filt <- inpReg[targets %in% inpSig$gene][TF %in% sel_TF]
pairs <- inpReg_filt[, .(TF, targets)]  # rename if your columns differ
results = fread("outputs/3_TF/CHIP-seq/TF_alltarget_ReMap_overlaps.tsv")


# CONFIG ----
OUTPUT_DIR <- "outputs/3_TF/RegNet_May/CHIP-seq/cooccupancy"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Module assignment — edit to match your final module labels
TF_info_list <- readRDS("outputs/3_TF/RegNet_May/TF_info_list.rds")
MODULE_MAP = TF_info_list$map
MODULE_COLOURS = TF_info_list$col_code

# Jaccard edge threshold for network plot (edges below this are hidden)
EDGE_THRESHOLD <- 0.05

# HELPER: compute gene-based Jaccard matrix ------------------------------------
# Input: data.table with columns TF, target_gene
# Output: symmetric matrix of Jaccard similarities

compute_jaccard_matrix <- function(dt, tfs) {
  # For each TF, get its set of target genes with promoter peaks
  tf_genes <- lapply(tfs, function(tf) unique(dt[TF == tf, target_gene]))
  names(tf_genes) <- tfs
  
  n <- length(tfs)
  mat <- matrix(0, nrow = n, ncol = n, dimnames = list(tfs, tfs))
  diag(mat) <- 1
  
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      a <- tf_genes[[i]]
      b <- tf_genes[[j]]
      intersection <- length(intersect(a, b))
      union_size   <- length(union(a, b))
      jac <- if (union_size == 0) 0 else intersection / union_size
      mat[i, j] <- jac
      mat[j, i] <- jac
    }
  }
  mat
}


# HELPER: clustered heatmap ----------------------------------------------------
library(viridisLite)
plot_jaccard_heatmap <- function(mat, title, filepath) {
  
  tfs      <- rownames(mat)
  modules  <- MODULE_MAP[tfs]
  modules[is.na(modules)] <- "Unknown"
  
  ann_row <- data.frame(Module = modules, row.names = tfs)
  
  mod_cols <- MODULE_COLOURS[unique(modules)]
  mod_cols <- mod_cols[!is.na(mod_cols)]
  ann_colours <- list(Module = mod_cols)
  
  # --- Clustering on full matrix (diagonal = 1) ----------------------------
  # hclust computed on full matrix; passed directly to pheatmap so the
  # dendrogram is drawn from this result, not re-computed on the NA matrix
  hclust_obj <- hclust(as.dist(1 - mat), method = "ward.D2")
  
  # --- Colour scale on off-diagonal values only ----------------------------
  mat_plot <- mat
  diag(mat_plot) <- NA   # NA rendered as grey; does not affect clustering
  
  off_diag_vals <- mat_plot[!is.na(mat_plot)]
  val_min <- floor(min(off_diag_vals)   * 100) / 100
  val_max <- ceiling(max(off_diag_vals) * 100) / 100
  
  pal    <- rev(viridisLite::mako(100)) # "#FDE725", "#F46D43", "#7E03A8"
  breaks <- seq(val_min, val_max, length.out = 101)


  # Pass hclust object directly — pheatmap draws the dendrogram from it
  # and uses its order, while colouring uses mat_plot (diagonal = NA)
  pheatmap(
    mat_plot,
    color             = pal,
    breaks            = breaks,
    na_col            = "grey85",
    annotation_row    = ann_row,
    annotation_col    = ann_row,
    annotation_colors = ann_colours,
    cluster_rows      = hclust_obj,
    cluster_cols      = hclust_obj,
    border_color      = "white",
    fontsize_row      = 10,
    fontsize_col      = 10,
    main              = title,
    filename          = filepath,
    width             = 8,
    height            = 7
  )
}

# HELPER: network plot ---------------------------------------------------------
plot_jaccard_network <- function(mat, title, filepath) {
  
  tfs     <- rownames(mat)
  modules <- MODULE_MAP[tfs]
  modules[is.na(modules)] <- "Unknown"
  
  # Build edge list — upper triangle only, above threshold
  edges <- data.table()
  n <- nrow(mat)
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      if (mat[i, j] >= EDGE_THRESHOLD) {
        edges <- rbindlist(list(edges, data.table(
          from   = tfs[i],
          to     = tfs[j],
          weight = mat[i, j]
        )))
      }
    }
  }
  
  if (nrow(edges) == 0) {
    message("No edges above threshold for: ", title)
    return(invisible(NULL))
  }
  
  g <- graph_from_data_frame(edges, directed = FALSE,
                             vertices = data.frame(name = tfs, module = modules))
  
  p <- ggraph(g, layout = "fr") +
    geom_edge_link(
      aes(width = weight, alpha = weight),
      colour = "grey60"
    ) +
    scale_edge_width(range = c(0.3, 3),  name = "Jaccard") +
    scale_edge_alpha(range = c(0.2, 0.9), guide = "none") +
    geom_node_point(
      aes(colour = module),
      size = 8
    ) +
    geom_node_text(
      aes(label = name),
      repel = TRUE, size = 3.5, fontface = "bold"
    ) +
    scale_colour_manual(values = MODULE_COLOURS, name = "Module",
                        na.value = "grey70") +
    labs(title = title) +
    theme_graph(base_family = "sans") +
    theme(
      plot.title      = element_text(face = "bold", size = 13),
      legend.position = "right"
    )
  
  ggsave(filepath, p, width = 8, height = 6, dpi = 150)
  invisible(p)
}


# HELPER: run one full analysis (heatmap + network) for a given dt + label ----
run_analysis <- function(dt, scope_label, context_label) {
  
  tfs <- intersect(sel_TF, unique(dt$TF))
  
  if (length(tfs) < 2) {
    message("Skipping ", scope_label, " / ", context_label,
            " — fewer than 2 TFs with peaks.")
    return(invisible(NULL))
  }
  
  # Count target genes per TF (for diagnostic)
  n_targets <- dt[TF %in% tfs, .(n_targets = uniqueN(target_gene)), by = TF]
  message("\n--- ", scope_label, " | ", context_label, " ---")
  print(n_targets)
  
  mat <- compute_jaccard_matrix(dt[TF %in% tfs], tfs)
  
  label   <- paste0(scope_label, "_", context_label)
  ht_file <- file.path(OUTPUT_DIR, paste0("heatmap_", label, ".png"))
  nw_file <- file.path(OUTPUT_DIR, paste0("network_", label, ".png"))
  
  plot_jaccard_heatmap(
    mat,
    title    = paste("TF co-occupancy (Jaccard) |", scope_label, "|", context_label),
    filepath = ht_file
  )
  
  plot_jaccard_network(
    mat,
    title    = paste("TF co-occupancy network |", scope_label, "|", context_label),
    filepath = nw_file
  )
  
  # Return matrix invisibly for downstream use if needed
  invisible(mat)
}


# MAIN — iterate over scope x context combinations ----
# --- Define gene sets for the two scopes ------------------------------------

sig_genes    <- inpSig$gene                          # 20 signature genes
regulon_genes <- unique(inpReg[TF %in% sel_TF]$targets)               # all TF targets in regulon

# --- Define context subsets -------------------------------------------------

ctx_list <- list(
  leukemic = results[isLeuk == TRUE],
  healthy  = results[isHeme == TRUE],
  pooled   = results
)

# --- Scope 1: ALL promoter peaks (genome-wide within promoters) -------------
# i.e. no gene-list restriction — use every target_gene that has a peak

message("\n========== SCOPE: Genome-wide promoter peaks ==========")
for (ctx_name in names(ctx_list)) {
  run_analysis(
    dt            = ctx_list[[ctx_name]],
    scope_label   = "GenomeWide",
    context_label = ctx_name
  )
}       

# --- Scope 2a: Restricted to the signature genes -----------------------------

message("\n========== SCOPE: Signature genes (n=", length(sig_genes), ") ==========")
for (ctx_name in names(ctx_list)) {
  run_analysis(
    dt            = ctx_list[[ctx_name]][target_gene %in% sig_genes],
    scope_label   = "SigGenes",
    context_label = ctx_name
  )
}

# --- Scope 2b: Restricted to full regulon target genes ----------------------

message("\n========== SCOPE: Regulon targets (n=", length(regulon_genes), ") ==========")
for (ctx_name in names(ctx_list)) {
  run_analysis(
    dt            = ctx_list[[ctx_name]][target_gene %in% regulon_genes],
    scope_label   = "RegulonTargets",
    context_label = ctx_name
  )
}

message("\nAll outputs written to: ", OUTPUT_DIR)


# OPTIONAL: print a summary table of Jaccard values for inspection ----
# Example: leukemic, genome-wide
mat_leuk <- compute_jaccard_matrix(
  ctx_list$leukemic[TF %in% sel_TF],
  intersect(sel_TF, unique(ctx_list$leukemic$TF))
)

cat("\nJaccard matrix (leukemic, genome-wide):\n")
print(round(mat_leuk, 3))

