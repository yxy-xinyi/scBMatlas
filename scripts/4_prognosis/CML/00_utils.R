# Description:
# radich_train_test helpers, sourced by 02_train_radich.R and 03_test.R (not run on its own).
#   - setup: libraries, output folders, cohorts from outputs/cohorts.rds (01_load_cohorts.R) and, once
#     trained, the Radich ridge gene weights from outputs/Radich_ridge_fit.rds (02_train_radich.R)
#   - score_of(): 17-gene score = sum(gene coefficient x gene z-score), gene terms only (no intercept);
#     missing values (array spots) set to 0 (cohort mean). > 0 = more BC-like
#   - auc_of(): Mann-Whitney AUC, positive class = 1
#   - violin_plot(): violin + white box + jitter per group, boxed stats label (gse37642_train_test/03_test_CML.R style)
#   - stat_box() (evenly padded boxed stats label, as in gse37642_train_test/00_utils.R)

library(data.table)
library(ggplot2)
set.seed(42)

outdir <- "outputs/4_prognosis/CML_outputs/"
dir.create(paste0(outdir, "plots/"), recursive = TRUE, showWarnings = FALSE)
in_ <- readRDS(paste0(outdir, "cohorts.rds"))
co <- in_$cohorts; genes <- in_$genes # the 17 genes common to all CML cohorts
fit_file <- paste0(outdir, "Radich_ridge_fit.rds")
w <- if (file.exists(fit_file)) readRDS(fit_file)$gene_weights else NULL # set by 02_train_radich.R

score_of <- function(c) {
  z <- c$z[, genes, drop = FALSE]; z[is.na(z)] <- 0
  as.numeric(z %*% w[genes])
}

auc_of <- function(score, y) {
  r <- rank(score); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# muted palette checked for colour-blind separation (gse37642_train_test/03_test_CML.R):
# green = least advanced, blue, yellow-orange, red = most advanced
pal_cml <- c(green = "#66AD86", blue = "#4F7DBA", yellow = "#F2C46B", red = "#C25450")

# boxed stats label, top-left of the panel, with equal padding on all sides (geom_label in ggplot2 3.4
# places multi-line text high in its box, leaving extra space below the last line)
stat_box <- function(label, pad = unit(0.9, "mm"), inset = unit(1.5, "mm"), size = 2) {
  tg <- grid::textGrob(label, x = pad, y = unit(1, "npc") - pad, just = c("left", "top"),
                       gp = grid::gpar(fontsize = size * .pt, lineheight = 1.15, col = "black"))
  wd <- grid::grobWidth(tg) + 2 * pad; h <- grid::grobHeight(tg) + 2 * pad
  rr <- grid::roundrectGrob(x = 0, y = 1, width = wd, height = h, just = c("left", "top"), r = unit(0.6, "mm"),
                            gp = grid::gpar(fill = "white", col = "black", lwd = 0.3 * .pt))
  # nested: annotation_custom() overwrites the outer grob's viewport, so the inset viewport goes one level down
  annotation_custom(grid::grobTree(grid::grobTree(rr, tg, vp = grid::viewport(x = inset, y = unit(1, "npc") - inset, width = wd, height = h,
                                                                              just = c("left", "top")))))
}

# df: data.frame with factor `group` and numeric `score`; colors: named by group level; extra: optional list of layers
violin_plot <- function(df, label, title, xlab, colors, file, headroom = 0.35, extra = NULL, width = 60, point_size = 0.4) {
  rng <- diff(range(df$score))
  p <- ggplot(df, aes(x = group, y = score)) +
    geom_violin(aes(fill = group), scale = "width", linewidth = 0.2, alpha = 0.6) +
    geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, fill = "white") +
    geom_jitter(width = 0.08, height = 0, size = point_size) +
    (if (!is.null(label)) stat_box(label)) + # label = NULL: no stats box
    scale_x_discrete(labels = paste0(sub(" ", "\n", levels(df$group)), "\n(n=", as.integer(table(df$group)), ")")) + # two-word groups on two lines
    expand_limits(y = max(df$score) + headroom * rng) + # headroom for the stats label
    labs(title = title, x = xlab, y = "Score") +
    theme_bw(base_size = 7) +
    theme(plot.title = element_text(size = 6, hjust = 0.5), legend.position = "none") +
    scale_fill_manual(values = colors) + extra
  ggsave(p, width = width, height = 50, units = "mm", filename = paste0(file, ".png"))
  ggsave(p, width = width, height = 50, units = "mm", filename = paste0(file, ".pdf"))
}
