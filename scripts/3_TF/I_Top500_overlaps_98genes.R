rm(list = ls())
library(data.table)
library(ggplot2)
library(circlize)
library(clusterProfiler)
library(ComplexHeatmap)
set.seed(42)

# Load TF-target-weigths
inpGS = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")
# Load 98 gene sig
sigHSC = readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
# Load selected TFs
TF_info = readRDS("outputs/3_TF/RegNet_May/TF_info_list.rds")
sel_TFs <- names(TF_info$map)

fullTF = inpGS[TF %in% names(TF_info$map)][targets %in% sigHSC$gene]
table(fullTF$TF)
top500TF = inpGS[order(-geneWeights)][, head(.SD, 500), by = TF]
top500TF = top500TF[TF %in% names(TF_info$map)][targets %in% sigHSC$gene]
table(top500TF$TF)

### 1. Helper: get sigHSC-overlap counts per TF for a given top-N cutoff ----
# n = Inf (or NULL) means no truncation, i.e. the full target set per TF
get_topN_counts <- function(inpGS, n = Inf, label) {
  gs_sub <- if (is.infinite(n)) {
    copy(inpGS)
  } else {
    inpGS[order(-geneWeights)][, head(.SD, n), by = TF]
  }
  
  gs_sub <- gs_sub[TF %in% sel_TFs][targets %in% sigHSC$gene]
  
  # count per TF; include TFs with 0 overlap (not just ones that survived filtering)
  counts <- gs_sub[, .N, by = TF]
  counts <- merge(data.table(TF = sel_TFs), counts, by = "TF", all.x = TRUE)
  counts[is.na(N), N := 0]
  counts[, threshold := label]
  counts
}

### 2. Define the cutoffs you want to compare ----
thresholds <- list(
  Full   = Inf,
  Top500 = 500,
  Top200 = 200
  # add more if needed, e.g. Top100 = 100, Top50 = 50
)

plot_dt <- rbindlist(lapply(names(thresholds), function(lbl) {
  get_topN_counts(inpGS, n = thresholds[[lbl]], label = lbl)
}))

# keep threshold order as defined above (not alphabetical)
plot_dt[, threshold := factor(threshold, levels = names(thresholds))]

### 3. Order TFs by full-set count (descending) for a readable plot ----
tf_order <- plot_dt[threshold == "Full"][order(-N), TF]
plot_dt[, TF := factor(TF, levels = rev(tf_order))]  # rev() so highest is at top in coord_flip

### 4. Plot: TFs on rows, grouped bars per threshold, labeled with counts ----
p <- ggplot(plot_dt, aes(x = TF, y = N, fill = threshold)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = N),
            position = position_dodge(width = 0.8),
            hjust = -0.15, size = 3) +
  coord_flip(clip = "off") +
  scale_fill_brewer(palette = "Set2", name = "Target set") +
  labs(
    x = NULL,
    y = "# genes overlapping sigHSC (98-gene signature)",
    title = "TF-target overlap with HSC signature across top-N cutoffs"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    plot.margin = margin(5, 20, 5, 5)  # extra right margin so labels don't clip
  )

print(p)

ggsave(p, filename = "outputs/3_TF/RegNet_May/Regulon_Signature_overlap_topXtargets.png")
