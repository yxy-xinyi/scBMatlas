# Description:
# gse37642_train_test helpers, sourced by the 03_test_*.R scripts (not run on its own).
#   - setup: libraries, output folder, cohorts from shared/outputs/score_cohorts.rds (shared/00_load_score_cohorts.R;
#     the same samples and z-scores used for training), survival and CML cohorts merged into one list `co`,
#     z = gene_mtx (panel + LSC17 genes; only the 20 panel genes are scored)
#   - w: the 20 gene coefficients from outputs/GSE37642_cox_fit.rds (train_gse37642.R)
#   - score_of(): 20-gene score = sum(gene coefficient x gene z-score), gene terms only; genes absent
#     from a cohort omitted; missing values (CML arrays) set to 0 (cohort mean)
#   - cox_test(): coxph(OS ~ score per SD + age + sex), age added whenever recorded and sex whenever both
#     sexes are present; Harrell's C of the score, median-split KM + log-rank (unadjusted); model fitted by cox_fit()
#   - cox_terms(): same model, one row per term (score, age, sexM): HR, Wald z / p, drop-one LRT chisq / p (1 df),
#     PH test cox.zph (scaled Schoenfeld residuals vs km-transformed time) per term + GLOBAL, zph plots
#   - spearman_test(): Spearman rho score vs OS, deaths only (primary) and all patients, scatter plot
#   - forest_plot(), km_plot(), stat_box() (evenly padded boxed stats label)
#   (score_of, spearman_test, forest_plot, km_plot and stat_box were copied from the former
#   tcga_train_test/00_utils.R, now in test/)

library(survival)
library(data.table)
library(ggplot2)
library(survminer) # km_plot(); not in the rstudio-4.3.2_OyLab.sif container
set.seed(42)

m      <- "outputs/4_prognosis/"
outdir <- paste0(m, "AML_outputs/")
dir.create(paste0(outdir, "plots/"), recursive = TRUE, showWarnings = FALSE)
genes  <- readRDS("outputs/2_DE/HSPC_DE_matched/sig20_matched.rds")
in_    <- readRDS(paste0(m, "shared_outputs/score_cohorts.rds"))
co     <- lapply(c(in_$surv, in_$cml), function(c) { c$z <- c$gene_mtx; c$gene_mtx <- NULL; c })
for (nm in names(in_$cml)) co[[nm]]$disease <- "CML"
fit_file <- paste0(outdir, "GSE37642_cox_fit.rds")
stopifnot("run train_gse37642.R first" = file.exists(fit_file))
w <- readRDS(fit_file)$gene_weights
train_sets <- c("GSE37642_GPL96", "GSE37642_GPL570") # in-sample

score_of <- function(c) {
  g <- intersect(genes, colnames(c$z)); z <- c$z[, g, drop = FALSE]; z[is.na(z)] <- 0
  as.numeric(z %*% w[g])
}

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

# ── Cox ─────────────────────────────────────────────────────────────────────
# display names for plots: drop "_vst", GerstungMDS -> Gerstung, GSE37642_GPL96 -> GSE37642 GPL96
plot_name <- function(nm) sub("_", " ", sub("^GerstungMDS$", "Gerstung", sub("_vst$", "", nm)))

# KM as in manuscript/Fig4.R (survminer::ggsurvplot): median split, 95% CI, censored patients as "+", log-rank p,
# title "Kaplan-Meier: <cohort> (n=..)". survminer is not installed in rstudio-4.3.2_OyLab.sif.
km_plot <- function(df, nm, file) {
  df <- as.data.frame(df)
  df$score_group <- ifelse(df$score > median(df$score), "High", "Low")
  fit_km <- survfit(Surv(OS, status) ~ score_group, data = df)
  p_lr <- 1 - pchisq(survdiff(Surv(OS, status) ~ score_group, data = df)$chisq, 1)
  p <- ggsurvplot(
    fit_km,
    data        = df,
    size        = 0.45,
    pval        = TRUE,
    pval.size   = 2,
    pval.coord  = c(max(df$OS) * 0.55, 0.85),
    conf.int    = TRUE,
    palette     = c("#E74C3C", "#00CED1"),
    legend      = "bottom",
    legend.labs = c("High", "Low"),
    xlab        = "Time (Days)",
    title       = paste0("Kaplan-Meier: ", plot_name(nm), " (n=", nrow(df), ")"),
    ggtheme     = theme_classic(base_size = 5)
  )$plot + theme(plot.title = element_text(size = 6, colour = "black", hjust = 0.5), plot.title.position = "plot", # centred; fits 45 mm wide
                 axis.title = element_text(size = 6), axis.text = element_text(size = 5.5))
  # thinner censor crosses (default point stroke 0.5) to match the survival line; ggsurvplot has no stroke argument
  for (i in seq_along(p$layers)) if (inherits(p$layers[[i]]$geom, "GeomPoint")) p$layers[[i]]$aes_params$stroke <- 0.3
  ggsave(p, width = 45, height = 50, units = "mm", filename = paste0(file, ".png"))
  ggsave(p, width = 45, height = 50, units = "mm", filename = paste0(file, ".pdf"))
  p_lr
}

cox_fit <- function(nm) {
  c <- co[[nm]]; df <- c$meta
  df$score <- as.numeric(scale(score_of(c)))
  covs <- c(if (any(!is.na(df$age))) "age", if (length(unique(na.omit(df$sex))) > 1) "sex")
  df <- df[complete.cases(df[, c("OS", "status", "score", covs)]), ]
  f <- coxph(as.formula(paste("Surv(OS, status) ~", paste(c("score", covs), collapse = " + "))), data = df)
  list(c = c, df = df, covs = covs, f = f)
}

# per-term Wald z / p, drop-one likelihood-ratio test, and PH test (cox.zph, km transform) of the cox_test model;
# one row per term + a GLOBAL PH row; Schoenfeld residual plots -> plots/zph_<nm>
cox_terms <- function(nm) {
  x <- cox_fit(nm); f <- x$f; df <- x$df; vars <- c("score", x$covs)
  cf <- summary(f)$coefficients; ci <- summary(f)$conf.int
  lrt <- sapply(vars, function(v) { r <- if (length(vars) == 1) coxph(Surv(OS, status) ~ 1, data = df) else
    coxph(as.formula(paste("Surv(OS, status) ~", paste(setdiff(vars, v), collapse = " + "))), data = df)
    2 * (f$loglik[2] - r$loglik[length(r$loglik)]) })
  term_var <- sub("^sex.*", "sex", rownames(cf))
  zph <- cox.zph(f) # rows are variables (sex, not sexM) + GLOBAL
  res <- data.table(dataset = nm, term = rownames(cf), HR = ci[, "exp(coef)"], HR_lower95 = ci[, "lower .95"],
                    HR_upper95 = ci[, "upper .95"], wald_z = cf[, "z"], wald_p = cf[, "Pr(>|z|)"],
                    LRT_chisq = lrt[term_var], LRT_p = pchisq(lrt[term_var], 1, lower.tail = FALSE),
                    zph_chisq = zph$table[term_var, "chisq"], zph_p = zph$table[term_var, "p"])
  res <- rbind(res, data.table(dataset = nm, term = "GLOBAL", zph_chisq = zph$table["GLOBAL", "chisq"],
                               zph_p = zph$table["GLOBAL", "p"]), fill = TRUE)
  res[, `:=`(n = f$n, deaths = f$nevent, PH_violated = zph_p < 0.05)]
  for (ext in c("png", "pdf")) {
    if (ext == "png") png(paste0(outdir, "plots/zph_", nm, ".png"), width = 60 * length(vars), height = 60, units = "mm", res = 300)
    else pdf(paste0(outdir, "plots/zph_", nm, ".pdf"), width = 60 * length(vars) / 25.4, height = 60 / 25.4)
    par(mfrow = c(1, length(vars)), cex = 0.6, mar = c(4, 4, 2, 1))
    for (i in seq_along(vars)) { plot(zph[i], resid = TRUE, se = TRUE, col = "#E74C3C", xlab = "OS (Days, km scale)")
      abline(h = coef(f)[i], lty = 3); title(sprintf("%s: %s, PH p=%.2g", nm, vars[i], zph$table[vars[i], "p"]), cex.main = 0.8) }
    dev.off()
  }
  res
}

cox_test <- function(nm) {
  x <- cox_fit(nm); c <- x$c; df <- x$df; covs <- x$covs; f <- x$f
  ss <- summary(f)
  data.table(dataset = nm, disease = c$disease, role = if (nm %in% train_sets) "training (in-sample)" else "external test",
             n = f$n, deaths = f$nevent, covariates = paste(c("score", covs), collapse = " + "), n_genes = sum(genes %in% colnames(c$z)),
             logHR = ss$coefficients["score", "coef"], se = ss$coefficients["score", "se(coef)"],
             HR_perSD = ss$conf.int["score", "exp(coef)"], HR_lower95 = ss$conf.int["score", "lower .95"],
             HR_upper95 = ss$conf.int["score", "upper .95"], p_value = ss$coefficients["score", "Pr(>|z|)"],
             C_score = concordance(Surv(OS, status) ~ score, data = df, reverse = TRUE)$concordance,
             KM_logrank_p = km_plot(df, nm, paste0(outdir, "plots/KM_", nm)))
}

forest_plot <- function(res, title, file) {
  fdt <- res[, .(label = ifelse(grepl("^GSE37642_", dataset), # training arrays: platform first, study on a second line
                                paste0(sub("^GSE37642_", "", dataset), " [", disease, "]\nGSE37642 (training)"),
                                paste0(sub("^GerstungMDS$", "Gerstung", sub("_vst$", "", dataset)), " [", disease, "]")),
                 logHR, lo = log(HR_lower95), hi = log(HR_upper95), p_value)] # natural log; CI = logHR +/- 1.96 se
  fdt[, label := factor(label, levels = rev(label))]
  xr <- c(min(0, fdt$lo), max(fdt$hi)); pad <- diff(xr)
  p <- ggplot(fdt, aes(x = logHR, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.3) +
    geom_point(size = 0.8) +
    geom_text(aes(x = xr[2] + 0.05 * pad, label = paste0("p=", formatC(p_value, format = "g", digits = 2))), hjust = 0, size = 2) +
    expand_limits(x = c(xr[1] - 0.03 * pad, xr[2] + 0.5 * pad)) +
    coord_cartesian(clip = "off") + # p labels may run into the right margin
    labs(title = title, x = "Log(Hazard Ratio)", y = NULL) +
    theme_classic(base_size = 5) + theme(plot.title = element_text(size = 6.5, hjust = 0.5), plot.title.position = "plot", # centred on the whole figure
                                         axis.title.x = element_text(size = 6), axis.text.x = element_text(size = 5.5),
                                         axis.text.y = element_text(size = 5), plot.margin = margin(2, 3, 2, 1, "mm"))
  ggsave(p, width = 45, height = 50, units = "mm", filename = paste0(file, ".png")) # same size as km_plot()
  ggsave(p, width = 45, height = 50, units = "mm", filename = paste0(file, ".pdf"))
}

# ── Spearman (cohorts with < 50 deaths where nearly all died) ──────────────
# deaths_only_plot = TRUE: plot only the deaths and label only the deaths-only rho (both rhos still returned)
spearman_test <- function(nm, deaths_only_plot = FALSE) {
  c <- co[[nm]]; df <- c$meta; df$score <- score_of(c)
  dd <- df[df$status == 1, ]
  a <- cor.test(dd$score, dd$OS, method = "spearman", exact = FALSE)
  b <- cor.test(df$score, df$OS, method = "spearman", exact = FALSE)
  lab <- if (deaths_only_plot) paste0("rho = ", round(unname(a$estimate), 3), "\nP = ", signif(a$p.value, 3)) else
    paste0("deaths: rho = ", round(unname(a$estimate), 3), ", P = ", signif(a$p.value, 3),
           "\nall: rho = ", round(unname(b$estimate), 3), ", P = ", signif(b$p.value, 3))
  pdat <- if (deaths_only_plot) dd else df
  p <- ggplot(dd, aes(x = OS, y = score)) +
    (if (!deaths_only_plot) geom_point(data = df[df$status == 0, ], shape = 1, size = 0.8, color = "grey60")) + # censored, not in the primary fit
    (if (!c$independent) geom_point(aes(color = moldis), size = 0.9) else geom_point(size = 0.9)) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.5) +
    stat_box(lab, size = 1.7) + expand_limits(y = max(pdat$score) + 0.35 * diff(range(pdat$score))) + # headroom for the label
    labs(title = if (deaths_only_plot) paste0(nm, ": score vs OS (n=", nrow(dd), ")") else
           paste0(nm, ": score vs OS (filled = died, n=", nrow(dd), "; open = censored)"), x = "OS (Days)", y = "Score", color = "subtype") +
    theme_bw(base_size = 7) + theme(plot.title = element_text(size = 5.5, hjust = 0.5), legend.title = element_text(size = 5),
                                    legend.text = element_text(size = 4), legend.key.size = unit(2, "mm"))
  if (!c$independent && !is.null(in_$moldis_colors)) p <- p + scale_color_manual(values = in_$moldis_colors)
  ggsave(p, width = 70, height = 55, units = "mm", filename = paste0(outdir, "plots/spearman_", nm, ".png"))
  ggsave(p, width = 70, height = 55, units = "mm", filename = paste0(outdir, "plots/spearman_", nm, ".pdf"))
  data.table(dataset = nm, disease = c$disease, independent = c$independent, n = nrow(df), deaths = nrow(dd),
             n_genes = sum(genes %in% colnames(c$z)), rho_deaths = unname(a$estimate), p_deaths = a$p.value,
             rho_all = unname(b$estimate), p_all = b$p.value)
}
