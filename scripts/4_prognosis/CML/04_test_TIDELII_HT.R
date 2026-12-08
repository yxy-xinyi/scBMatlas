# Description:
# radich_train_test, step 4: is the Radich-trained 17-gene ridge score (> 0 = more BC-like) correlated with the
# BCR-ABL1 halving time (HT, days) in TIDEL-II? Longer HT = slower molecular response, so the expected direction
# is a positive rho.
#   Patients: the TIDELII_CML set of 01_load_cohorts.R (CP at diagnosis, with 3-month EMR; same z-scores as
#   03_test.R) that also have HT. HT from MolSub/outputs/BulkData/TIDEL2_CML_SurvMeta.csv (column HT, from
#   'HT for Tidel II patients.csv' via MolSub/5_process_bulk_TIDELII.R).
#   [primary] Spearman rho, score vs continuous HT. [context] Spearman rho, HT vs 3-month EMR (same patients);
#   CD34 expression (neqc log2, TIDEL2_CML_NormCounts.csv; proxy for the CD34+ cell content of the PB MNC sample)
#   vs score and vs HT. The scatter is coloured by CD34.
#   CD34 adjustment: partial Spearman rho (score vs HT | CD34; ranks of score and HT each regressed on the rank of
#   CD34, residuals correlated, t-test on n - 3 df). Low-CD34 filter: CD34 < 5.5 is at or near the array background
#   (array-wide median expression ~5.2) and is dropped (7 of 100); CD34 < 6.0 (16) as a sensitivity cut-off.
#   CD34-adjusted score: each gene's log2 expression regressed on log2 CD34 over the same 118 TIDEL-II patients as
#   01_load_cohorts.R; the residuals are re-z-scored and scored with the Radich weights (each gene's own CD34 slope
#   removed; subtracting CD34 directly over-corrects, as the gene slopes on CD34 are -0.24 to 0.32, not 1).
#   Tested vs HT (Spearman; all and CD34 >= 5.5) and vs CD34 (check that CD34 is removed).
#   -> test_TIDELII_HT.csv, plots/test_TIDELII_HT, test_TIDELII_HT_CD34filter, test_TIDELII_HT_CD34adj,
#      test_TIDELII_CD34_score, test_TIDELII_CD34_HT (CD34 scatters; dashed line = 5.5 cut-off) (.png/.pdf). Requires 02_train_radich.R.

source("scripts/4_prognosis/CML/00_utils.R")
stopifnot(!is.null(w))
fmt <- function(p) formatC(p, format = "g", digits = 2)

ht <- fread("outputs/4_prognosis/BulkData/TIDEL2_CML_SurvMeta.csv")[, .(ID = V1, HT)]
t2 <- data.table(co$TIDELII_CML$meta); t2$score <- score_of(co$TIDELII_CML)
t2$HT <- ht$HT[match(t2$ID, ht$ID)]
# log2 expression of the 17 genes + CD34 (old Illumina symbols as in 01_load_cohorts.R), samples x genes
alias <- c(C19ORF22 = "R3HDM4", FAM116B = "DENND6B")
ex <- fread(cmd = sprintf("grep -E '^\"(|%s)\",' MolSub/outputs/BulkData/TIDEL2_CML_NormCounts.csv",
                          paste(c(genes, names(alias), "CD34"), collapse = "|")), header = TRUE)
ex <- { x <- as.matrix(ex[, -1]); rownames(x) <- ex[[1]]; t(x) }
old <- intersect(names(alias), colnames(ex)); old <- old[!alias[old] %in% colnames(ex)]
colnames(ex)[match(old, colnames(ex))] <- alias[old]
stopifnot(all(c(genes, "CD34") %in% colnames(ex)))
ex <- ex[t2$ID, c(genes, "CD34")] # the 118 patients of 01_load_cohorts.R
t2$CD34 <- ex[, "CD34"]
zs <- function(x) sweep(sweep(x, 2, colMeans(x)), 2, apply(x, 2, sd), "/")
stopifnot(max(abs(zs(ex[, genes]) %*% w[genes] - t2$score)) < 1e-8) # same score as score_of() before adjustment
resid_cd34 <- sapply(genes, function(g) resid(lm(ex[, g] ~ ex[, "CD34"]))) # per-gene CD34 slope removed
t2$score_CD34adj <- as.numeric(zs(resid_cd34) %*% w[genes])
message("TIDELII_CML n = ", nrow(t2), "; with HT = ", sum(!is.na(t2$HT)))
t2 <- t2[!is.na(HT)]

ct  <- cor.test(t2$HT, t2$score, method = "spearman", exact = FALSE)
ctx <- cor.test(t2$HT, t2$EMR, method = "spearman", exact = FALSE)
c1  <- cor.test(t2$CD34, t2$score, method = "spearman", exact = FALSE)
c2  <- cor.test(t2$CD34, t2$HT, method = "spearman", exact = FALSE)
res <- data.table(dataset = "TIDELII_CML", test = c("score vs halving time", "halving time vs 3-month EMR (context)",
                                                    "CD34 expression vs score (context)", "CD34 expression vs halving time (context)"),
                  primary = c(TRUE, FALSE, FALSE, FALSE), statistic = "Spearman rho", n = nrow(t2),
                  estimate = unname(c(ct$estimate, ctx$estimate, c1$estimate, c2$estimate)),
                  p_value = c(ct$p.value, ctx$p.value, c1$p.value, c2$p.value))

# partial Spearman: correlate the residuals of rank(x) and rank(y) after regressing each on rank(z)
partial_spearman <- function(x, y, z) {
  ex <- resid(lm(rank(x) ~ rank(z))); ey <- resid(lm(rank(y) ~ rank(z)))
  r <- cor(ex, ey); n <- length(x); tt <- r * sqrt((n - 3) / (1 - r^2))
  c(estimate = r, p_value = 2 * pt(-abs(tt), n - 3))
}
cd34_rows <- rbindlist(lapply(c(NA, 5.5, 6.0), function(cut) {
  d <- if (is.na(cut)) t2 else t2[CD34 >= cut]; tag <- if (is.na(cut)) "all" else paste0("CD34 >= ", cut)
  sp <- cor.test(d$HT, d$score, method = "spearman", exact = FALSE); ps <- partial_spearman(d$score, d$HT, d$CD34)
  rbind(if (!is.na(cut)) data.table(test = paste0("score vs halving time, ", tag), statistic = "Spearman rho",
                                    n = nrow(d), estimate = unname(sp$estimate), p_value = sp$p.value),
        data.table(test = paste0("score vs halving time | CD34, ", tag), statistic = "partial Spearman rho",
                   n = nrow(d), estimate = ps[["estimate"]], p_value = ps[["p_value"]]))
}))
res <- rbind(res, cbind(dataset = "TIDELII_CML", primary = FALSE, cd34_rows), use.names = TRUE)
adj_rows <- rbindlist(lapply(list(list(d = t2, tag = "all"), list(d = t2[CD34 >= 5.5], tag = "CD34 >= 5.5")), function(a) {
  s1 <- cor.test(a$d$HT, a$d$score_CD34adj, method = "spearman", exact = FALSE)
  s2 <- cor.test(a$d$CD34, a$d$score_CD34adj, method = "spearman", exact = FALSE)
  data.table(test = paste0(c("CD34-adjusted score vs halving time, ", "CD34-adjusted score vs CD34 (check), "), a$tag),
             statistic = "Spearman rho", n = nrow(a$d), estimate = unname(c(s1$estimate, s2$estimate)), p_value = c(s1$p.value, s2$p.value)) }))
res <- rbind(res, cbind(dataset = "TIDELII_CML", primary = FALSE, adj_rows), use.names = TRUE)
fwrite(res, paste0(outdir, "test_TIDELII_HT.csv"))
print(res)

p <- ggplot(t2, aes(x = HT, y = score)) +
  geom_point(aes(color = CD34), size = 0.6) +
  stat_box(paste0("rho = ", sprintf("%.3f", res$estimate[1]), "\nP = ", fmt(res$p_value[1]))) +
  scale_x_log10() + # HT is right-skewed (about 6 to 380 days)
  scale_color_viridis_c(name = "CD34\n(log2)") +
  expand_limits(y = max(t2$score) + 0.35 * diff(range(t2$score))) +
  labs(title = paste0("TIDELII_CML: score vs BCR-ABL1 halving time (n=", nrow(t2), ")"), x = "Halving time (days, log scale)", y = "Score") +
  theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5), legend.key.width = unit(2, "mm"),
                                  legend.key.height = unit(4, "mm"), legend.title = element_text(size = 5), legend.text = element_text(size = 5))
ggsave(p, width = 70, height = 50, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_HT.png"))
ggsave(p, width = 70, height = 50, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_HT.pdf"))
# same scatter with the low-CD34 samples (< 5.5) marked as excluded
t2[, kept := factor(fifelse(CD34 >= 5.5, "CD34 >= 5.5", "CD34 < 5.5 (excluded)"), levels = c("CD34 >= 5.5", "CD34 < 5.5 (excluded)"))]
r_ <- function(tst) res[test == tst]
lab <- paste0("CD34 >= 5.5 (n = ", r_("score vs halving time, CD34 >= 5.5")$n, "):",
              "\nrho = ", sprintf("%.3f", r_("score vs halving time, CD34 >= 5.5")$estimate), ", P = ", fmt(r_("score vs halving time, CD34 >= 5.5")$p_value),
              "\npartial rho | CD34 = ", sprintf("%.3f", r_("score vs halving time | CD34, CD34 >= 5.5")$estimate),
              ", P = ", fmt(r_("score vs halving time | CD34, CD34 >= 5.5")$p_value))
p <- ggplot(t2, aes(x = HT, y = score)) +
  geom_point(aes(color = CD34, shape = kept), size = 0.8) +
  stat_box(lab, size = 1.7) +
  scale_x_log10() +
  scale_color_viridis_c(name = "CD34\n(log2)") + scale_shape_manual(values = c(16, 4), name = NULL) +
  expand_limits(y = max(t2$score) + 0.45 * diff(range(t2$score))) +
  labs(title = paste0("TIDELII_CML: score vs halving time (x = CD34 < 5.5, excluded)"),
       x = "Halving time (days, log scale)", y = "Score") +
  theme_bw(base_size = 7) + theme(plot.title = element_text(size = 5.5, hjust = 0.5), legend.key.width = unit(2, "mm"),
                                  legend.key.height = unit(4, "mm"), legend.title = element_text(size = 5), legend.text = element_text(size = 5))
ggsave(p, width = 80, height = 55, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_HT_CD34filter.png"))
ggsave(p, width = 80, height = 55, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_HT_CD34filter.pdf"))
# CD34-adjusted score vs HT, coloured by CD34
ra <- res[test == "CD34-adjusted score vs halving time, all"]; rc <- res[test == "CD34-adjusted score vs CD34 (check), all"]
p <- ggplot(t2, aes(x = HT, y = score_CD34adj)) +
  geom_point(aes(color = CD34), size = 0.6) +
  stat_box(paste0("rho = ", sprintf("%.3f", ra$estimate), ", P = ", fmt(ra$p_value),
                  "\nvs CD34: rho = ", sprintf("%.3f", rc$estimate), ", P = ", fmt(rc$p_value)), size = 1.8) +
  scale_x_log10() +
  scale_color_viridis_c(name = "CD34\n(log2)") +
  expand_limits(y = max(t2$score_CD34adj) + 0.35 * diff(range(t2$score_CD34adj))) +
  labs(title = paste0("TIDELII_CML: CD34-adjusted score vs halving time (n=", nrow(t2), ")"),
       x = "Halving time (days, log scale)", y = "Score (gene residuals on CD34)") +
  theme_bw(base_size = 7) + theme(plot.title = element_text(size = 5.5, hjust = 0.5), legend.key.width = unit(2, "mm"),
                                  legend.key.height = unit(4, "mm"), legend.title = element_text(size = 5), legend.text = element_text(size = 5))
ggsave(p, width = 70, height = 50, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_HT_CD34adj.png"))
ggsave(p, width = 70, height = 50, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_HT_CD34adj.pdf"))
# CD34 expression vs score and vs HT (same 100 patients; dashed line = CD34 5.5 cut-off)
cd34_plot <- function(yvar, r, name, ylab, yscale, file) {
  p <- ggplot(t2, aes(x = CD34, y = .data[[yvar]])) +
    geom_vline(xintercept = 5.5, linetype = "dashed", linewidth = 0.3, color = "grey50") +
    geom_point(size = 0.6) +
    stat_box(paste0("rho = ", sprintf("%.3f", r$estimate), "\nP = ", fmt(r$p_value))) + yscale +
    labs(title = paste0("TIDELII_CML: CD34 vs ", name, " (n=", nrow(t2), ")"), x = "CD34 expression (log2)", y = ylab) +
    theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5))
  ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(outdir, "plots/", file, ".png"))
  ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(outdir, "plots/", file, ".pdf"))
}
cd34_plot("score", r_("CD34 expression vs score (context)"), "score", "Score",
          expand_limits(y = max(t2$score) + 0.35 * diff(range(t2$score))), "test_TIDELII_CD34_score")
cd34_plot("HT", r_("CD34 expression vs halving time (context)"), "halving time", "Halving time (days, log scale)",
          list(scale_y_log10(), expand_limits(y = max(t2$HT) * (max(t2$HT) / min(t2$HT))^0.35)), "test_TIDELII_CD34_HT")
message("Saved TIDEL-II halving-time test to ", outdir)
