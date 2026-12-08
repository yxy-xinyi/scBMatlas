# Description:
# radich_train_test, step 3: test the Radich-trained 17-gene ridge score (> 0 = more BC-like) in the other
# CML cohorts. Expected direction everywhere: higher score in advanced disease / poor response.
#   Ko2020_CML  [primary]   CP (13) vs BC (MBC + LBC, 18): AUC (BC positive), Wilcoxon p, logistic OR per SD of score
#               [secondary] CP vs MBC (13), CP vs LBC (5): AUC, Wilcoxon p
#   TIDELII_CML [primary]   Spearman rho, score vs continuous 3-month BCR-ABL (EMR, %)
#               [secondary] Kendall tau over EMR <=1% < 1-10% < >10%; EMR > 10% (14) vs <= 10% (104): AUC, Wilcoxon p;
#                           later BC (5) vs no BC (113): AUC, Wilcoxon p (all samples are CP at diagnosis)
#   Atlas_CML   [primary]   Kendall tau over aCML < bCML < cCML < bcCML (not independent)
#   GSE14671    [primary]   (McWeeney 2010, CD34+ at diagnosis; genes z-scored within the training (FACS) and
#                           validation (MACS) set, the two sets pooled): 12-month imatinib non-responder (18) vs
#                           responder (41): pooled AUC (non-responder positive), Wilcoxon rank-sum stratified by set
#                           (van Elteren, coin::wilcox_test; ranks only within a set), logistic OR per SD (score SD
#                           within set) adjusted for set
#   Lambda sensitivity: the Radich CP / BC data are perfectly separable, so CV deviance does not identify
#   lambda; every primary test is repeated with the ridge weights at lambda = 10, 1, 0.1, 0.01, 0.001.
#   -> test_results.csv, lambda_sensitivity.csv, test_scores.csv (per-sample score),
#      plots/test_Ko2020_CML, test_TIDELII_EMR (scatter), test_TIDELII_CML (EMR groups), test_TIDELII_BC, test_Atlas_CML, test_Atlas_CML_sepBC,
#      test_GSE14671 (sets pooled), test_GSE14671_bySet (same, points marked by FACS / MACS set) (.png/.pdf).
#   Requires 02_train_radich.R.

source("scripts/4_prognosis/CML/00_utils.R")
stopifnot(!is.null(w))
library(glmnet)
fmt <- function(p) formatC(p, format = "g", digits = 2)

binary_test <- function(score, y) {
  wt <- wilcox.test(score[y == 1], score[y == 0], exact = FALSE)
  s <- as.numeric(scale(score)); sep <- FALSE
  fit <- withCallingHandlers(glm(y ~ s, family = binomial),
                             warning = function(e) { sep <<- TRUE; invokeRestart("muffleWarning") }) # fitted 0/1: separation
  cf <- summary(fit)$coefficients
  data.table(n = length(y), n_neg = sum(y == 0), n_pos = sum(y == 1), AUC = auc_of(score, y), p_value = wt$p.value,
             OR_perSD = exp(cf["s", 1]), OR_lower95 = exp(cf["s", 1] - 1.96 * cf["s", 2]),
             OR_upper95 = exp(cf["s", 1] + 1.96 * cf["s", 2]), logistic_p = cf["s", 4], separation = sep)
}
# GSE14671 sets pooled: stratified Wilcoxon p, pooled AUC, logistic OR per within-set SD adjusted for set
strat_test <- function(score, y, set) {
  s <- ave(score, set, FUN = function(v) as.numeric(scale(v)))
  cf <- summary(glm(y ~ s + set, family = binomial))$coefficients
  sp <- coin::pvalue(coin::wilcox_test(score ~ factor(y) | factor(set), data = data.frame(score, y, set)))
  data.table(n = length(y), n_neg = sum(y == 0), n_pos = sum(y == 1), AUC = auc_of(score, y), p_value = as.numeric(sp),
             OR_perSD = exp(cf["s", 1]), OR_lower95 = exp(cf["s", 1] - 1.96 * cf["s", 2]),
             OR_upper95 = exp(cf["s", 1] + 1.96 * cf["s", 2]), logistic_p = cf["s", 4], separation = FALSE)
}
cor_test <- function(score, x, method) { ct <- cor.test(x, score, method = method, exact = FALSE)
  data.table(n = length(x), estimate = unname(ct$estimate), p_value = ct$p.value) }

# all tests for one weight vector; returns one row per test
run_tests <- function(wt) {
  sc <- function(nm) { z <- co[[nm]]$z[, genes, drop = FALSE]; z[is.na(z)] <- 0; as.numeric(z %*% wt[genes]) }
  k <- co$Ko2020_CML$meta; k$score <- sc("Ko2020_CML")
  t2 <- co$TIDELII_CML$meta; t2$score <- sc("TIDELII_CML")
  a <- co$Atlas_CML$meta; a$score <- sc("Atlas_CML")
  mw <- rbindlist(lapply(c("GSE14671_Training", "GSE14671_Validation"), function(nm) data.table(set = nm, y = co[[nm]]$meta$y, score = sc(nm))))
  rbind(
    cbind(data.table(dataset = "Ko2020_CML", test = "CP vs BC (MBC + LBC)", primary = TRUE, statistic = "AUC"), binary_test(k$score, k$y)),
    cbind(data.table(dataset = "Ko2020_CML", test = "CP vs MBC", primary = FALSE, statistic = "AUC"),
          binary_test(k$score[k$group != "LBC"], k$y[k$group != "LBC"])),
    cbind(data.table(dataset = "Ko2020_CML", test = "CP vs LBC", primary = FALSE, statistic = "AUC"),
          binary_test(k$score[k$group != "MBC"], k$y[k$group != "MBC"])),
    cbind(data.table(dataset = "TIDELII_CML", test = "score vs continuous EMR", primary = TRUE, statistic = "Spearman rho"),
          cor_test(t2$score, t2$EMR, "spearman")),
    cbind(data.table(dataset = "TIDELII_CML", test = "EMR <=1% < 1-10% < >10%", primary = FALSE, statistic = "Kendall tau"),
          cor_test(t2$score, as.numeric(t2$group), "kendall")),
    cbind(data.table(dataset = "TIDELII_CML", test = "EMR >10% vs <=10%", primary = FALSE, statistic = "AUC"),
          binary_test(t2$score, as.integer(t2$EMR > 10))),
    cbind(data.table(dataset = "TIDELII_CML", test = "later BC vs no BC", primary = FALSE, statistic = "AUC"),
          binary_test(t2$score, as.integer(t2$BC == "BC"))),
    cbind(data.table(dataset = "Atlas_CML", test = "aCML < bCML < cCML < bcCML", primary = TRUE, statistic = "Kendall tau"),
          cor_test(a$score, as.numeric(a$group), "kendall")),
    cbind(data.table(dataset = "GSE14671", test = "NonResponder vs Responder (stratified by set)", primary = TRUE, statistic = "AUC"),
          strat_test(mw$score, mw$y, mw$set)),
    fill = TRUE)[, estimate := fifelse(statistic == "AUC", AUC, estimate)]
}

res <- run_tests(w)
res[, independent := dataset != "Atlas_CML"]
setcolorder(res, c("dataset", "independent", "test", "primary", "statistic", "estimate", "p_value", "n", "n_neg", "n_pos"))
res[, AUC := NULL]
fwrite(res, paste0(outdir, "test_results.csv"))
print(res[, .(dataset, test, primary, statistic, estimate = round(estimate, 3), p_value = signif(p_value, 3), n,
              OR_perSD = round(OR_perSD, 2), separation)])

# ── lambda sensitivity (primary tests) ─────────────────────────────────────
r <- co$Radich_CML; X <- r$z[r$meta$train, genes]; X[is.na(X)] <- 0
g <- glmnet(X, r$meta$y[r$meta$train], family = "binomial", alpha = 0, standardize = FALSE, lambda = 10^seq(2, -5, length = 100))
sens <- rbindlist(lapply(c(10, 1, 0.1, 0.01, 0.001), function(l) { wl <- as.matrix(coef(g, s = l))[-1, 1]
  cbind(data.table(lambda = l, coef_cor_with_chosen = cor(wl[genes], w[genes])), run_tests(wl)[primary == TRUE, .(dataset, test, estimate, p_value)]) }))
fwrite(sens, paste0(outdir, "lambda_sensitivity.csv"))
print(dcast(sens[, .(lambda, coef_cor = round(coef_cor_with_chosen, 3), dataset, est_p = sprintf("%.3f (p=%s)", estimate, fmt(p_value)))],
            lambda + coef_cor ~ dataset, value.var = "est_p"))

# ── per-sample scores + plots ──────────────────────────────────────────────
k <- co$Ko2020_CML$meta; k$score <- score_of(co$Ko2020_CML)
t2 <- co$TIDELII_CML$meta; t2$score <- score_of(co$TIDELII_CML)
a <- co$Atlas_CML$meta; a$score <- score_of(co$Atlas_CML)
mw <- rbindlist(lapply(c("GSE14671_Training", "GSE14671_Validation"), function(nm) { d <- data.table(co[[nm]]$meta); d$score <- score_of(co[[nm]]); d }))
fwrite(rbind(data.table(dataset = "Ko2020_CML", ID = k$ID, group = as.character(k$group), EMR = NA_real_, score = k$score),
             data.table(dataset = "TIDELII_CML", ID = t2$ID, group = as.character(t2$group), EMR = t2$EMR, score = t2$score),
             data.table(dataset = "Atlas_CML", ID = a$ID, group = as.character(a$group), EMR = NA_real_, score = a$score),
             data.table(dataset = "GSE14671", ID = mw$ID, group = as.character(mw$group), EMR = NA_real_, score = mw$score)),
       paste0(outdir, "test_scores.csv"))

kr <- res[dataset == "Ko2020_CML"]
# plot: MBC + LBC shown as one BC group; bracket CP (x = 1) - BC (x = 2) with the Wilcoxon p (CP vs MBC / LBC stay in test_results.csv)
rk <- diff(range(k$score)); tk <- 0.03 * rk; yb <- max(k$score) + 0.08 * rk
bracket <- function(x1, x2, y, p) list(annotate("segment", x = c(x1, x1, x2), xend = c(x2, x1, x2), y = c(y, y - tk, y - tk), yend = y, linewidth = 0.2),
                                       annotate("text", x = (x1 + x2) / 2, y = y + tk, label = paste0("P = ", fmt(p)), size = 2, vjust = 0))
violin_plot(transform(k, group = factor(ifelse(group == "CP", "CP", "BC"), levels = c("CP", "BC"))), NULL,
            "Ko2020 CML", "Phase", c(CP = pal_cml[["green"]], BC = pal_cml[["red"]]),
            paste0(outdir, "plots/test_Ko2020_CML"), headroom = 0.25,
            extra = bracket(1, 2, yb, kr$p_value[1]), width = 35) # Radich 55 + Atlas 55 + Ko 35 + GSE14671 35 mm = 180 mm figure row

tr <- res[dataset == "TIDELII_CML"]
violin_plot(t2, paste0("t = ", sprintf("%.3f", tr$estimate[2]), "\nP = ", fmt(tr$p_value[2])), #tau greek letter
            "TIDELII_CML", "3-month BCR-ABL (EMR)", c(`<=1%` = pal_cml[["green"]], `1-10%` = pal_cml[["blue"]], `>10%` = pal_cml[["red"]]),
            paste0(outdir, "plots/test_TIDELII_CML"))
p <- ggplot(t2, aes(x = EMR, y = score)) +
  geom_point(size = 0.6) +
  stat_box(paste0("rho = ", sprintf("%.3f", tr$estimate[1]), "\nP = ", fmt(tr$p_value[1]))) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.01, base = 10), breaks = c(0, 0.1, 1, 10, 100)) +
  expand_limits(y = max(t2$score) + 0.35 * diff(range(t2$score))) +
  labs(title = paste0("TIDELII_CML: score vs 3-month EMR (n=", nrow(t2), ")"), x = "3-month BCR-ABL (%, pseudo-log)", y = "Score") +
  theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5))
ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_EMR.png"))
ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(outdir, "plots/test_TIDELII_EMR.pdf"))
violin_plot(transform(t2, group = BC), paste0("AUC = ", sprintf("%.2f", tr$estimate[4]), "\nP = ", fmt(tr$p_value[4])),
            "TIDELII_CML (CP at diagnosis)", "Later blast crisis", c(noBC = pal_cml[["green"]], BC = pal_cml[["red"]]),
            paste0(outdir, "plots/test_TIDELII_BC"))

ar <- res[dataset == "Atlas_CML"]
# plot labels: aCML / bCML / cCML / bcCML = CP optimal / warning / failure response, blast crisis
a_plot <- transform(a, group = factor(group, levels = c("aCML", "bCML", "cCML", "bcCML"), labels = c("CP Optimal", "CP Warning", "CP Failure", "Blast Crisis")))
violin_plot(a_plot, paste0("t = ", sprintf("%.3f", ar$estimate), "\nP = ", fmt(ar$p_value)), # tau greek letter
            "Atlas CML", "Prognostic group",
            c(`CP Optimal` = pal_cml[["green"]], `CP Warning` = pal_cml[["blue"]], `CP Failure` = pal_cml[["yellow"]], `Blast Crisis` = pal_cml[["red"]]),
            paste0(outdir, "plots/test_Atlas_CML"), extra = list(theme(axis.text.x = element_text(size = 5))), width = 55)
# same, blast crisis split into myeloid / lymphoid (from the sample ID: mbcCML / lbcCML, 2 each); stats are the pooled-BC Kendall test
a_sep <- transform(a_plot, group = factor(ifelse(group != "Blast Crisis", as.character(group), ifelse(grepl("-mbcCML-", ID), "MBC", "LBC")),
                                          levels = c("CP Optimal", "CP Warning", "CP Failure", "MBC", "LBC")))
violin_plot(a_sep, paste0("t (BC pooled) = ", sprintf("%.3f", ar$estimate), "\nP = ", fmt(ar$p_value)), # tau greek letter
            "Atlas CML", "Prognostic group",
            c(`CP Optimal` = pal_cml[["green"]], `CP Warning` = pal_cml[["blue"]], `CP Failure` = pal_cml[["yellow"]], MBC = pal_cml[["red"]], LBC = "#9B6FB0"),
            paste0(outdir, "plots/test_Atlas_CML_sepBC"))
# GSE14671: training and validation set pooled, bracket Responder - Non-responder with the stratified Wilcoxon p
d <- as.data.frame(mw)
d$group <- factor(d$group, levels = c("Responder", "NonResponder"), labels = c("Responder", "Non-responder"))
rr <- diff(range(d$score)); tk <- 0.03 * rr
violin_plot(d, NULL, "GSE14671 CML", "12-month \nimatinib response", c(Responder = pal_cml[["green"]], `Non-responder` = pal_cml[["yellow"]]),
            paste0(outdir, "plots/test_GSE14671"), headroom = 0.25, width = 35,
            extra = c(bracket(1, 2, max(d$score) + 0.08 * rr, res[dataset == "GSE14671"]$p_value),
                      list(scale_x_discrete(labels = paste0(c("Responder", "Non-\nresponder"), "\n(n=", as.integer(table(d$group)), ")")), # fits 35 mm
                           theme(axis.text.x = element_text(size = 4.5)))))
# same, jitter points coloured / shaped by CD34+ isolation method (training set FACS, validation set MACS)
set.seed(42) # same jitter as test_GSE14671
p <- ggplot(d, aes(x = group, y = score)) +
  geom_violin(aes(fill = group), scale = "width", linewidth = 0.2, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  geom_jitter(aes(colour = isolation, shape = isolation), width = 0.08, height = 0, size = 0.5) +
  bracket(1, 2, max(d$score) + 0.08 * rr, res[dataset == "GSE14671"]$p_value) +
  scale_x_discrete(labels = paste0(c("Responder", "Non-\nresponder"), "\n(n=", as.integer(table(d$group)), ")")) +
  expand_limits(y = max(d$score) + 0.25 * rr) +
  scale_fill_manual(values = c(Responder = pal_cml[["green"]], `Non-responder` = pal_cml[["yellow"]]), guide = "none") +
  scale_colour_manual(values = c(FACS = "black", MACS = "black"), name = "Batch") +
  scale_shape_manual(values = c(FACS = 16, MACS = 4), name = "Batch") +
  labs(title = "GSE14671 CML", x = "Imatinib response", y = "Score") +
  theme_bw(base_size = 7) +
  theme(plot.title = element_text(size = 6, hjust = 0.5), axis.text.x = element_text(size = 4.5), legend.position = "bottom",
        legend.title = element_text(size = 5), legend.text = element_text(size = 5), legend.key.size = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0, "mm"))
ggsave(p, width = 35, height = 50, units = "mm", filename = paste0(outdir, "plots/test_GSE14671_bySet.png"))
ggsave(p, width = 35, height = 50, units = "mm", filename = paste0(outdir, "plots/test_GSE14671_bySet.pdf"))
message("Saved test outputs to ", outdir)
