library(data.table)
library(ggplot2)
library(stringr)
library(ggrepel)
# data downaloded from: https://depmap.org/portal/data_page/?tab=allData

# ------------------------------------------------------------
# 0. IO
# ------------------------------------------------------------

expr <- fread("inputs/CellLine/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
              data.table = TRUE, header = TRUE)
map <- fread("inputs/CellLine/Model.csv",
             data.table = TRUE, header = TRUE)
HSC_sig_98 <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
gene_module_map <- readRDS("outputs/3_TF/RegNet_May/gene_module_map.rds")
Comm_Module_target_factor <- gene_module_map$module
names(Comm_Module_target_factor) <- gene_module_map$gene
sigHSC = HSC_sig_98$gene


# ------------------------------------------------------------
# 1. Match signature genes to expression matrix columns
# ------------------------------------------------------------
match_signature_genes <- function(sig_genes, expr) {
  expr_genes <- sub(" \\(.*\\)$", "", colnames(expr))
  names(expr_genes) <- colnames(expr)
  
  matched_cols <- names(expr_genes)[expr_genes %in% sig_genes]
  found_genes  <- expr_genes[matched_cols]
  missing_genes <- setdiff(sig_genes, found_genes)
  
  list(
    matched_cols = matched_cols,
    found_genes = found_genes,
    missing_genes = missing_genes
  )
}


# ------------------------------------------------------------
# 2. Compute signature score per cell line
# ------------------------------------------------------------
compute_signature_score <- function(
    expr,
    matched_cols,
    found_genes,
    score_method = c("mean_z", "median_z")
) {
  score_method <- match.arg(score_method)
  
  expr_sub <- expr[, c("ModelID", matched_cols), with = FALSE]
  
  mat <- as.matrix(expr_sub[, -"ModelID"])
  rownames(mat) <- expr_sub$ModelID
  colnames(mat) <- found_genes[colnames(mat)]
  
  mat_z <- scale(mat, center = TRUE, scale = TRUE)
  
  score <- switch(
    score_method,
    mean_z   = rowMeans(mat_z, na.rm = TRUE),
    median_z = apply(mat_z, 1, median, na.rm = TRUE)
  )
  
  data.table(
    ModelID = names(score),
    Score = as.numeric(score)
  )
}


# ------------------------------------------------------------
# 3. Add metadata
# ------------------------------------------------------------
annotate_scores <- function(score_dt, map, group_col) {
  keep_cols <- unique(c(
    "ModelID",
    group_col,
    "StrippedCellLineName"
  ))
  
  annotated <- merge(
    score_dt,
    map[, ..keep_cols],
    by = "ModelID",
    all.x = TRUE
  )
  
  annotated <- annotated[
    !is.na(get(group_col)) & get(group_col) != ""
  ]
  
  annotated
}


# ------------------------------------------------------------
# 4. Filter groups by minimum number of unique cell lines
# ------------------------------------------------------------
filter_groups_by_n <- function(score_dt, group_col, min_cell_lines = 5) {
  score_dt[
    ,
    if (uniqueN(ModelID) >= min_cell_lines) .SD,
    by = group_col
  ]
}


# ------------------------------------------------------------
# 5. Summarize score per group
# ------------------------------------------------------------
summarize_group_scores <- function(
    score_dt,
    group_col,
    summary_method = c("mean", "median", "trimmed_mean")
) {
  summary_method <- match.arg(summary_method)
  
  summary_fun <- switch(
    summary_method,
    mean = function(x) mean(x, na.rm = TRUE),
    median = function(x) median(x, na.rm = TRUE),
    trimmed_mean = function(x) mean(x, trim = 0.1, na.rm = TRUE)
  )
  
  bar_dt <- score_dt[
    ,
    .(
      SummaryScore = summary_fun(Score),
      N = uniqueN(ModelID)
    ),
    by = group_col
  ]
  
  bar_dt[order(SummaryScore, decreasing = TRUE)]
}


# ------------------------------------------------------------
# 6. Select labelled cell lines
# ------------------------------------------------------------
select_label_cells <- function(
    score_dt,
    group_col,
    label_groups = NULL,
    label_mode = c("none", "top", "bottom", "top_bottom"),
    n_label = 3
) {
  label_mode <- match.arg(label_mode)
  
  if (label_mode == "none") {
    return(score_dt[0])
  }
  
  dt <- copy(score_dt)
  
  if (!is.null(label_groups)) {
    dt <- dt[get(group_col) %in% label_groups]
  }
  
  labelled <- switch(
    label_mode,
    
    top = dt[
      ,
      .SD[order(-Score)][1:min(n_label, .N)],
      by = group_col
    ],
    
    bottom = dt[
      ,
      .SD[order(Score)][1:min(n_label, .N)],
      by = group_col
    ],
    
    top_bottom = dt[
      ,
      rbind(
        .SD[order(-Score)][1:min(n_label, .N)],
        .SD[order(Score)][1:min(n_label, .N)]
      ),
      by = group_col
    ]
  )
  
  unique(labelled)
}


# ------------------------------------------------------------
# 7. Prepare plotting tables
# ------------------------------------------------------------
prepare_plot_data <- function(score_dt, bar_dt, group_col) {
  group_order <- bar_dt[[group_col]]
  
  score_dt <- copy(score_dt)
  bar_dt <- copy(bar_dt)
  
  score_dt[
    ,
    (group_col) := factor(get(group_col), levels = group_order)
  ]
  
  bar_dt[
    ,
    (group_col) := factor(get(group_col), levels = group_order)
  ]
  
  list(
    score_dt = score_dt,
    bar_dt = bar_dt,
    group_order = group_order
  )
}


# ------------------------------------------------------------
# 8. Make colors
# ------------------------------------------------------------
make_group_colors <- function(
    group_order,
    highlight_groups = NULL,
    highlight_color = "#E41A1C",
    default_color = "grey75"
) {
  colors <- setNames(rep(default_color, length(group_order)), group_order)
  
  if (!is.null(highlight_groups)) {
    colors[group_order %in% highlight_groups] <- highlight_color
  }
  
  colors
}


# ------------------------------------------------------------
# 9. Plot score by group
# ------------------------------------------------------------
plot_group_signature_scores <- function(
    score_dt,
    bar_dt,
    label_dt,
    group_col,
    sig_name,
    group_colors,
    n_found,
    n_total,
    min_cell_lines,
    summary_label = "mean",
    x_wrap_width = 20
) {
  ggplot() +
    geom_col(
      data = bar_dt,
      aes(
        x = .data[[group_col]],
        y = SummaryScore,
        fill = .data[[group_col]]
      ),
      colour = NA,
      width = 0.65,
      alpha = 0.75
    ) +
    geom_jitter(
      data = score_dt,
      aes(
        x = .data[[group_col]],
        y = Score,
        colour = .data[[group_col]]
      ),
      width = 0.18,
      size = 1.6,
      alpha = 0.7
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey40",
      linewidth = 0.4
    ) +
    geom_text_repel(
      data = label_dt,
      aes(
        x = .data[[group_col]],
        y = Score,
        label = StrippedCellLineName
      ),
      size = 2.8,
      colour = "grey20",
      direction = "y",
      nudge_y = 0.15,
      segment.size = 0.3,
      segment.colour = "grey50",
      min.segment.length = 0.2,
      max.overlaps = Inf
    ) +
    scale_fill_manual(values = group_colors) +
    scale_colour_manual(values = group_colors) +
    scale_x_discrete(labels = function(x) str_wrap(x, width = x_wrap_width)) +
    labs(
      title = paste0(sig_name, " signature score"),
      subtitle = sprintf(
        "Cell lines grouped by %s; %s score across groups; %d / %d genes found; groups with >= %d cell lines",
        group_col,
        summary_label,
        n_found,
        n_total,
        min_cell_lines
      ),
      x = NULL,
      y = "Signature score"
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 6
      ),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(colour = "grey45", size = 9),
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3)
    )
}


# ------------------------------------------------------------
# 10. Main wrapper
# ------------------------------------------------------------
run_signature_score_plot <- function(
    sig_genes,
    sig_name,
    expr,
    map,
    group_col = "OncotreePrimaryDisease",
    min_cell_lines = 5,
    score_method = c("mean_z", "median_z"),
    summary_method = c("mean", "median", "trimmed_mean"),
    label_mode = c("none", "top", "bottom", "top_bottom"),
    n_label = 3,
    label_groups = NULL,
    highlight_groups = NULL,
    highlight_color = "#E41A1C",
    default_color = "grey75",
    out_file = NULL
) {
  score_method <- match.arg(score_method)
  summary_method <- match.arg(summary_method)
  label_mode <- match.arg(label_mode)
  
  setDT(expr)
  setDT(map)
  
  matched <- match_signature_genes(sig_genes, expr)
  
  message(sprintf(
    "[%s] %d / %d genes found; %d missing.",
    sig_name,
    length(matched$matched_cols),
    length(sig_genes),
    length(matched$missing_genes)
  ))
  
  if (length(matched$matched_cols) == 0) {
    stop("No signature genes found in expression matrix.")
  }
  
  score_dt <- compute_signature_score(
    expr = expr,
    matched_cols = matched$matched_cols,
    found_genes = matched$found_genes,
    score_method = score_method
  )
  
  score_dt <- annotate_scores(
    score_dt = score_dt,
    map = map,
    group_col = group_col
  )
  
  score_dt <- filter_groups_by_n(
    score_dt = score_dt,
    group_col = group_col,
    min_cell_lines = min_cell_lines
  )
  
  bar_dt <- summarize_group_scores(
    score_dt = score_dt,
    group_col = group_col,
    summary_method = summary_method
  )
  
  label_dt <- select_label_cells(
    score_dt = score_dt,
    group_col = group_col,
    label_groups = label_groups,
    label_mode = label_mode,
    n_label = n_label
  )
  
  prepared <- prepare_plot_data(
    score_dt = score_dt,
    bar_dt = bar_dt,
    group_col = group_col
  )
  
  group_colors <- make_group_colors(
    group_order = prepared$group_order,
    highlight_groups = highlight_groups,
    highlight_color = highlight_color,
    default_color = default_color
  )
  
  p <- plot_group_signature_scores(
    score_dt = prepared$score_dt,
    bar_dt = prepared$bar_dt,
    label_dt = label_dt,
    group_col = group_col,
    sig_name = sig_name,
    group_colors = group_colors,
    n_found = length(matched$matched_cols),
    n_total = length(sig_genes),
    min_cell_lines = min_cell_lines,
    summary_label = summary_method
  )
  
  if (!is.null(out_file)) {
    ggsave(out_file, p, width = 14, height = 6, dpi = 300)
  }
  
  list(
    plot = p,
    score_dt = prepared$score_dt,
    bar_dt = prepared$bar_dt,
    label_dt = label_dt,
    found_genes = matched$found_genes,
    missing_genes = matched$missing_genes
  )
}


leuk_diseases <- c(
  "Acute Myeloid Leukemia",
  "B-Cell Acute Lymphoblastic Leukemia",
  "Myeloproliferative Neoplasms",
  "Acute Leukemias of Ambiguous Lineage"
)


res_disease <- run_signature_score_plot(
  sig_genes = sigHSC,
  sig_name = "HSC",
  expr = expr,
  map = map,
  group_col = "OncotreePrimaryDisease",
  min_cell_lines = 5,
  score_method = "mean_z",
  summary_method = "mean",
  label_mode = "top_bottom",
  n_label = 3,
  label_groups = leuk_diseases,
  highlight_groups = leuk_diseases,
  highlight_color = "#E41A1C",
  out_file = "outputs/3_TF/CellLine/HSCsig_score_by_disease.png"
)

saveRDS(res_disease, "outputs/3_TF/CellLine/HSCsig_score_by_disease.rds")

scoreDT = res_disease$score_dt
scoreDT[OncotreePrimaryDisease == "Acute Myeloid Leukemia"][order(-Score)][1:20]
scoreDT[OncotreePrimaryDisease == "Myeloproliferative Neoplasms"][order(-Score)][1:20]
scoreDT[OncotreePrimaryDisease == "B-Cell Acute Lymphoblastic Leukemia"][order(-Score)][1:20]
fwrite(scoreDT, file = "outputs/3_TF/CellLine/HSCsig_Score_CellLine.txt")

scoreDT[OncotreePrimaryDisease == "Acute Myeloid Leukemia"][order(Score)][1:20]
scoreDT[OncotreePrimaryDisease == "Myeloproliferative Neoplasms"][order(Score)][1:20]

# plot by module
for(i in unique(Comm_Module_target_factor)){
  res_disease <- run_signature_score_plot(
    sig_genes = names(Comm_Module_target_factor)[Comm_Module_target_factor == i],
    sig_name = "HSC",
    expr = expr,
    map = map,
    group_col = "OncotreePrimaryDisease",
    min_cell_lines = 5,
    score_method = "mean_z",
    summary_method = "mean",
    label_mode = "top_bottom",
    n_label = 3,
    label_groups = leuk_diseases,
    highlight_groups = leuk_diseases,
    highlight_color = "#E41A1C",
    out_file = paste0("outputs/3_TF/CellLine/HSCsig_Module",i,"_score_by_disease.png")
  )
}


leukTissue <- c("bone_marrow", "haematopoietic_and_lymphoid_tissue")  # check exact string with unique(map$SampleCollectionSite)

res_tissue <- run_signature_score_plot(
  sig_genes = sigHSC,
  sig_name = "HSC",
  expr = expr,
  map = map,
  group_col = "SampleCollectionSite",
  min_cell_lines = 5,
  score_method = "mean_z",
  summary_method = "mean",
  label_mode = "top_bottom",
  n_label = 3,
  label_groups = leukTissue,
  highlight_groups = leukTissue,
  highlight_color = "royalblue3",
  out_file = "outputs/3_TF/CellLine/HSCsig_score_by_tissue.png"
)
