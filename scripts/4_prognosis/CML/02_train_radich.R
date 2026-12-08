# Description:
# radich_train_test, step 2: train a ridge logistic regression on Radich, CP (42) vs BC (28), on the 17
# genes common to all CML cohorts; the gene coefficients define the score used in 03_test.R.
#   - glmnet(alpha = 0, family = binomial, standardize = FALSE; genes already z-scored on the 70 training samples)
#   - lambda: 50 repeats of 10-fold CV (stratified folds, binomial deviance) on a fixed lambda grid;
#     lambda.min of the mean CV deviance curve
#   - score = sum(coef x z), intercept dropped; > 0 = more BC-like
#   - performance: in-sample AUC (optimistic) and nested CV AUC (20 repeats of stratified 5-fold outer CV,
#     lambda re-chosen by 10-fold CV inside each outer training fold). Gene z-scoring uses all 70 training
#     samples (unsupervised, not refitted per fold)
#   - sensitivity: same fit on centres 1 + 2 only (CP 42, BC 24; CP samples come only from these centres)
#   - description: in-sample score in CP / AP / BC / BC remission (AP and remission not trained on);
#     Kendall tau over CP < AP < BC; BC (28) vs BC remission (4): Wilcoxon rank-sum (unpaired, different patients)
#   -> Radich_ridge_fit.rds, Radich_ridge_coefficients.csv, Radich_training_performance.csv,
#      plots/Radich_ridge_coefficients, plots/Radich_insample_score (.png/.pdf). Requires 01_load_cohorts.R.

source("scripts/4_prognosis/CML/00_utils.R")
library(glmnet)

r <- co$Radich_CML
tr <- r$meta$train
X <- r$z[tr, genes, drop = FALSE]; X[is.na(X)] <- 0
y <- r$meta$y[tr]
message("Training: CP ", sum(y == 0), " vs BC ", sum(y == 1), ", ", ncol(X), " genes")

strat_folds <- function(y, k) { f <- integer(length(y))
  for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(sample(k), length(i))) }; f }

# ridge fit with lambda from repeated stratified CV (mean deviance over repeats)
fit_ridge <- function(X, y, n_rep = 50, k = 10) {
  lam <- glmnet(X, y, family = "binomial", alpha = 0, standardize = FALSE)$lambda
  cvm <- sapply(seq_len(n_rep), function(i)
    cv.glmnet(X, y, family = "binomial", alpha = 0, standardize = FALSE, lambda = lam,
              foldid = strat_folds(y, k), type.measure = "deviance")$cvm)
  mcv <- rowMeans(cvm); lmin <- lam[which.min(mcv)]
  fit <- glmnet(X, y, family = "binomial", alpha = 0, standardize = FALSE, lambda = lam)
  b <- as.matrix(coef(fit, s = lmin))[, 1]
  list(lambda = lmin, lambda_grid = lam, cv_deviance = mcv, lambda_at_grid_edge = which.min(mcv) %in% c(1, length(lam)),
       intercept = b[1], gene_weights = b[colnames(X)], glmnet_fit = fit)
}

fit <- fit_ridge(X, y)
message(sprintf("lambda.min = %.4g%s", fit$lambda, if (fit$lambda_at_grid_edge) " (at the edge of the grid)" else ""))
w <- fit$gene_weights

# nested CV AUC: lambda re-chosen inside each outer training fold
cv_auc <- sapply(1:20, function(rep) {
  of <- strat_folds(y, 5); pred <- numeric(length(y))
  for (f in 1:5) { te <- of == f
    ff <- fit_ridge(X[!te, ], y[!te], n_rep = 1)
    pred[te] <- X[te, , drop = FALSE] %*% ff$gene_weights }
  auc_of(pred, y) })

# sensitivity: centres 1 + 2 only
c12 <- r$meta$center[tr] %in% 1:2
fit12 <- fit_ridge(X[c12, ], y[c12])

coef_tab <- data.table(gene = genes, coef = w, coef_centre12 = fit12$gene_weights[genes],
                       OR_perSD = exp(w))[order(-coef)]
fwrite(coef_tab, paste0(outdir, "Radich_ridge_coefficients.csv"))
print(coef_tab)

r$meta$score <- score_of(r)
perf <- data.table(n_CP = sum(y == 0), n_BC = sum(y == 1), n_genes = length(genes), lambda = fit$lambda,
                   lambda_at_grid_edge = fit$lambda_at_grid_edge,
                   AUC_insample = auc_of(r$meta$score[tr], y),
                   AUC_nestedCV_mean = mean(cv_auc), AUC_nestedCV_min = min(cv_auc), AUC_nestedCV_max = max(cv_auc),
                   n_CP_centre12 = sum(y[c12] == 0), n_BC_centre12 = sum(y[c12] == 1),
                   coef_cor_centre12_pearson = cor(w, fit12$gene_weights[genes]),
                   coef_sign_agree_centre12 = sum(sign(w) == sign(fit12$gene_weights[genes])))
ph <- r$meta[r$meta$group %in% c("CP", "AP", "BC"), ]
kt <- cor.test(as.numeric(droplevels(ph$group)), ph$score, method = "kendall", exact = FALSE)
perf[, `:=`(kendall_tau_CP_AP_BC_insample = unname(kt$estimate), kendall_p_CP_AP_BC_insample = kt$p.value)]
wt_rem <- wilcox.test(r$meta$score[r$meta$group == "BC"], r$meta$score[r$meta$group == "BC remission"])
perf[, wilcox_p_BC_vs_BCremission_insample := wt_rem$p.value]
fwrite(perf, paste0(outdir, "Radich_training_performance.csv"))
print(t(perf))

saveRDS(list(gene_weights = w, intercept = fit$intercept, lambda = fit$lambda, genes = genes,
             cv_deviance = data.table(lambda = fit$lambda_grid, mean_cv_deviance = fit$cv_deviance),
             nested_cv_auc = cv_auc, fit_centre12 = fit12[c("lambda", "gene_weights")],
             glmnet_fit = fit$glmnet_fit), fit_file)

# ── plots ──────────────────────────────────────────────────────────────────
cd <- melt(coef_tab[, .(gene, `All centres` = coef, `Centres 1 + 2` = coef_centre12)], id.vars = "gene", variable.name = "fit")
cd[, gene := factor(gene, levels = rev(coef_tab$gene))]
p <- ggplot(cd, aes(x = value, y = gene, fill = fit)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  geom_vline(xintercept = 0, linewidth = 0.2) +
  scale_fill_manual(values = c(`All centres` = pal_cml[["red"]], `Centres 1 + 2` = "grey60"), name = NULL) +
  labs(title = "Radich ridge logistic, CP vs BC (17 genes)", x = "Coefficient (log-odds of BC per SD)", y = NULL) +
  theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5), legend.position = "bottom",
                                  legend.key.size = unit(2.5, "mm"))
ggsave(p, width = 65, height = 80, units = "mm", filename = paste0(outdir, "plots/Radich_ridge_coefficients.png"))
ggsave(p, width = 65, height = 80, units = "mm", filename = paste0(outdir, "plots/Radich_ridge_coefficients.pdf"))

# bracket between BC (x = 3) and BC remission (x = 4) with the Wilcoxon p on top
yb <- max(r$meta$score[r$meta$group %in% c("BC", "BC remission")]) + 0.08 * diff(range(r$meta$score)); tk <- 0.03 * diff(range(r$meta$score))
bracket <- list(annotate("segment", x = c(3, 3, 4), xend = c(4, 3, 4), y = c(yb, yb - tk, yb - tk), yend = yb, linewidth = 0.2),
                annotate("text", x = 3.5, y = yb + tk, label = paste0("P = ", signif(wt_rem$p.value, 2)), size = 2, vjust = 0))
violin_plot(r$meta, paste0("CP < AP < BC:\nt = ", sprintf("%.2f", kt$estimate), ", P = ", signif(kt$p.value, 2)), # tau greek letter
            "GSE4170 CML (training)", "Phase",
            c(CP = pal_cml[["green"]], AP = pal_cml[["blue"]], BC = pal_cml[["red"]], `BC remission` = pal_cml[["yellow"]]),
            paste0(outdir, "plots/Radich_insample_score"), headroom = 0.6,
            extra = c(bracket, list(theme(axis.text.x = element_text(size = 5)))), width = 55, point_size = 0.25) 
message("Saved training outputs to ", outdir)
