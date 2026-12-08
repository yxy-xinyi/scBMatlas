# Description:
# radich_train_test, step 5: forest plot of binary logistic odds ratios of the Radich-trained score.
#   glm(y ~ score per SD, binomial), score z-scored within each comparison; OR = odds of the more advanced group per SD.
#   Radich (GSE4170, training: CP was trained on, AP was not)          CP (42) vs AP (17)
#     (AP vs BC left out: near-separated, AUC 0.996, BC trained on -> in-sample OR not interpretable)
#   Ko2020_CML                                                         CP (13) vs BC (MBC + LBC, 18)
#   Atlas_CML (not independent)                                        CP (aCML + bCML + cCML, 24) vs BC (bcCML, 4)
#   GSE14671 (McWeeney; z-scored within set, training (FACS) and       12-month imatinib responder (41) vs non-responder (18):
#     validation (MACS) set combined)                                   glm(y ~ score per within-set SD + set)
#   Wald CI and p (these p differ from the Wilcoxon / Kendall p in the 03_test.R plots).
#   -> outputs/forest_OR.csv, plots/forest_OR (.png/.pdf). Requires 02_train_radich.R.

source("scripts/4_prognosis/CML/00_utils.R")

or_test <- function(label, score, y) {
  s <- as.numeric(scale(score)); sep <- FALSE
  fit <- withCallingHandlers(glm(y ~ s, family = binomial),
                             warning = function(e) { sep <<- TRUE; invokeRestart("muffleWarning") }) # fitted 0/1: separation
  cf <- summary(fit)$coefficients["s", ]
  data.table(label = label, n_neg = sum(y == 0), n_pos = sum(y == 1), logOR = cf[[1]], se = cf[[2]],
             OR_perSD = exp(cf[[1]]), OR_lower95 = exp(cf[[1]] - 1.96 * cf[[2]]), OR_upper95 = exp(cf[[1]] + 1.96 * cf[[2]]),
             p_value = cf[[4]], separation = sep)
}

r <- co$Radich_CML$meta; r$score <- score_of(co$Radich_CML)
k <- co$Ko2020_CML$meta; k$score <- score_of(co$Ko2020_CML)
a <- co$Atlas_CML$meta;  a$score <- score_of(co$Atlas_CML)
ca <- r[r$group %in% c("CP", "AP"), ]
mw <- rbindlist(lapply(c("GSE14671_Training", "GSE14671_Validation"), function(nm)
  data.table(set = nm, y = co[[nm]]$meta$y, s = as.numeric(scale(score_of(co[[nm]]))))))
cf <- summary(glm(y ~ s + set, family = binomial, data = mw))$coefficients["s", ] # OR per within-set SD, adjusted for set

res <- rbind(
  or_test("GSE4170: CP vs AP\n(training)", ca$score, as.integer(ca$group == "AP")),
  or_test("Ko2020: CP vs BC", k$score, k$y),
  or_test("Atlas: CP vs BC", a$score, as.integer(a$group == "bcCML")),
  data.table(label = "GSE14671: R vs NR", n_neg = sum(mw$y == 0), n_pos = sum(mw$y == 1), logOR = cf[[1]], se = cf[[2]],
             OR_perSD = exp(cf[[1]]), OR_lower95 = exp(cf[[1]] - 1.96 * cf[[2]]), OR_upper95 = exp(cf[[1]] + 1.96 * cf[[2]]),
             p_value = cf[[4]], separation = FALSE))
fwrite(res, paste0(outdir, "forest_OR.csv"))
print(res[, .(label = gsub("\n", " ", label), n_neg, n_pos, OR_perSD = signif(OR_perSD, 3), OR_lower95 = signif(OR_lower95, 3),
              OR_upper95 = signif(OR_upper95, 3), p_value = signif(p_value, 2), separation)])

# ── forest plot (gse37642_train_test/00_utils.R forest_plot style) ─────────
fdt <- res[, .(label = factor(label, levels = rev(label)), logOR, lo = log(OR_lower95), hi = log(OR_upper95), p_value)]
xr <- c(min(0, fdt$lo), max(fdt$hi)); pad <- diff(xr)
p <- ggplot(fdt, aes(x = logOR, y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.3) +
  geom_point(size = 0.8) +
  geom_text(aes(x = xr[2] + 0.05 * pad, label = paste0("p=", formatC(p_value, format = "g", digits = 2))), hjust = 0, size = 1.8) +
  expand_limits(x = c(xr[1] - 0.03 * pad, xr[2] + 0.5 * pad)) +
  labs(title = "Odds of poor outcome per SD of Score", x = "Log(Odds Ratio)", y = NULL) +
  theme_classic(base_size = 6) + theme(plot.title = element_text(size = 6.5, hjust = 0.5), plot.title.position = "plot", axis.text.y = element_text(size = 5.5),
                                       plot.margin = margin(2, 3, 2, 2, "mm"))
ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(outdir, "plots/forest_OR.png"))
ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(outdir, "plots/forest_OR.pdf"))
message("Saved OR forest plot to ", outdir)
