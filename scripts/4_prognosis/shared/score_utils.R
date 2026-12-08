# Description:
# Shared helpers for test_archived/run_score/ (20gene/, HSC98/) and test_archived/run_coeff/, and the cohort loader
# 00_load_score_cohorts.R (sourced, not run directly):
#   - constants: 20-gene panel, LSC17 coefficients (Ng et al. 2016, NOT retrained)
#   - read_panel(): read header + selected gene rows from a BulkData csv
#   - meta_dl(): DerSimonian-Laird random-effects meta-analysis
#   - plot_km_median(): median-split KM, ggplot, test/LSC17/LSC17_AML.R style; faceted by age
#                       group with a stratified log-rank p when the Cox model uses strata(age_grp)
#   - plot_atlas_aml(): atlas AML score vs OS scatter + lm line + Spearman (archived
#                       20gene_survival_test_atlas_AMLCML.R style), replaces KM for the atlas
#   - eval_survival(): per-cohort Cox (HR per SD, C-index, LSC17 adjustment, KM)
#                      + random-effects forest (cohorts by disease + overall pooled)
#   - eval_cml(): Kendall's tau of score vs ordered CML group; box plot per group, or
#                 points + lm line for the atlas (archived style)
# Test-cohort Cox model: OS ~ score [+ sex if available] [+ age term for cohorts in age_strata], where the
# age term is strata(age_grp) (age_mode = "strata", default; age_grp = <60 / >=60 as in test/describe/) or
# continuous age (age_mode = "covariate"); score scaled to SD 1 within cohort.
# age_strata: datasets to stratify by age (caller decides, e.g. from test/describe/outputs/age_cox.csv).

library(survival)
library(data.table)
library(ggplot2)

bd <- "outputs/4_prognosis/BulkData/"
train_genes <- readRDS("outputs/2_DE/HSPC_DE_matched/sig20_matched.rds")
LSC17_coef <- c(0.0501, -0.0402, 0.0338, 0.0465, 0.0146, -0.026, 0.0271, -0.0258,
                -0.0704, 0.0196, 0.0284, 0.0258, 0.00582, -0.0138, 0.00865, -0.0347, 0.0874)
names(LSC17_coef) <- c("ADGRG1", "AKR1C3", "CD34", "BEX3", "EMP1", "SMIM24", "SOCS2", "CPXM1",
                        "CDK6", "FAM30A", "DPYSL3", "MMRN1", "LAPTM4B", "ARHGAP22", "NYNRIN",
                        "ZBTB46", "DNMT3B")
disease_levels <- c("AML", "pedAML", "MDS", "BP-CMML")

# ── Helpers ─────────────────────────────────────────────────────────────────
# Read only the header + selected gene rows; returns genes x samples.
read_panel <- function(path, genes) {
  pat <- paste0('^"(|', paste(genes, collapse = "|"), ')",')
  dt  <- fread(cmd = sprintf("grep -E '%s' %s", pat, path), header = TRUE) # all-numeric sample IDs defeat header auto-detect
  mtx <- as.matrix(dt[, -1])
  rownames(mtx) <- dt[[1]]
  mtx
}

# genes x samples -> z-scored samples x genes
zscore <- function(expr_mtx) {
  z <- scale(t(expr_mtx))
  attr(z, "scaled:center") <- attr(z, "scaled:scale") <- NULL
  z
}

meta_dl <- function(y, se) {
  w  <- 1 / se^2
  k  <- length(y)
  fixed <- sum(w * y) / sum(w)
  Q  <- sum(w * (y - fixed)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  ws <- 1 / (se^2 + tau2)
  mu <- sum(ws * y) / sum(ws)
  se_mu <- sqrt(1 / sum(ws))
  data.table(k = k, pooled_logHR = mu, pooled_se = se_mu, pooled_HR = exp(mu),
             pooled_lower95 = exp(mu - 1.96 * se_mu), pooled_upper95 = exp(mu + 1.96 * se_mu),
             pooled_p = 2 * pnorm(-abs(mu / se_mu)), tau2 = tau2,
             I2 = if (k > 1 && Q > 0) max(0, (Q - (k - 1)) / Q) else NA_real_,
             Q_p = if (k > 1) 1 - pchisq(Q, k - 1) else NA_real_)
}

# Median-split KM (cohort median), Fig4 palette, 60mm per panel x 50mm PNG+PDF.
# strata (e.g. age_grp): one panel per stratum with its own log-rank p, title gives the
# stratified log-rank p (matches the strata(age_grp) Cox model). Returns the log-rank p.
plot_km_median <- function(score, OS, status, title, file, strata = NULL) {
  df <- data.frame(OS = OS, status = status, score = score,
                   stratum = if (is.null(strata)) "All" else as.character(strata))
  df$group <- factor(ifelse(df$score > median(df$score), "High", "Low"), levels = c("High", "Low"))
  logrank_p <- function(x, f) tryCatch(1 - pchisq(survdiff(f, data = x)$chisq, 1), error = function(e) NA_real_)
  km <- rbindlist(lapply(split(df, df$stratum), function(x) {
    fit_km <- survfit(Surv(OS, status) ~ group, data = x)
    k <- data.table(time = fit_km$time, surv = fit_km$surv, lower = fit_km$lower, upper = fit_km$upper,
                    group = rep(sub("group=", "", names(fit_km$strata)), fit_km$strata))
    k <- rbind(k[, .(time = 0, surv = 1, lower = 1, upper = 1), by = group], k)
    k[, time_end := data.table::shift(time, -1, fill = max(time)), by = group] # IRanges::shift may mask it
    k[, panel := if (is.null(strata)) "All" else paste0("Age ", x$stratum[1], " (n=", nrow(x), ")")]
    k[, p := logrank_p(x, Surv(OS, status) ~ group)]
  }))
  km[, group := factor(group, levels = c("High", "Low"))]
  p_lr <- if (is.null(strata)) km$p[1] else logrank_p(df, Surv(OS, status) ~ group + strata(stratum))
  panel_p <- unique(km[, .(panel, p)])
  p <- ggplot(km, aes(x = time, y = surv, color = group, fill = group)) +
    geom_rect(aes(xmin = time, xmax = time_end, ymin = lower, ymax = upper), alpha = 0.2, color = NA, na.rm = TRUE) +
    geom_step(linewidth = 0.5) +
    geom_text(data = panel_p, aes(x = Inf, y = 0.95, label = paste0("p = ", signif(p, 2))), hjust = 1.1,
              size = 2, inherit.aes = FALSE) +
    scale_color_manual(values = c(High = "#E74C3C", Low = "#00CED1")) +
    scale_fill_manual(values = c(High = "#E74C3C", Low = "#00CED1")) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = paste0(title, " (n=", nrow(df), ")", if (!is.null(strata)) paste0("\nage-stratified log-rank p = ", signif(p_lr, 2))),
         x = "OS (Days)", y = "Survival probability", color = NULL, fill = NULL) +
    theme_classic(base_size = 5) +
    theme(legend.position = "bottom", axis.text = element_text(size = 5.5), axis.title = element_text(size = 6),
          plot.margin = margin(2, 4, 2, 2, "mm"))
  if (!is.null(strata)) p <- p + facet_wrap(~panel, nrow = 1, scales = "free_x") + theme(panel.spacing = unit(5, "mm"))
  w <- if (is.null(strata)) 60 else 40 * length(unique(df$stratum)) # 2 age panels = 80mm
  ggsave(p, width = w, height = 50, units = "mm", filename = paste0(file, ".png"))
  ggsave(p, width = w, height = 50, units = "mm", filename = paste0(file, ".pdf"))
  p_lr
}

# Atlas AML: score vs OS scatter, lm fit, Spearman rho (archived 20gene_survival_test_atlas_AMLCML.R
# style: colour + shape by moldis, project palette). Returns c(rho, p).
plot_atlas_aml <- function(df, title, file, moldis_colors = NULL) {
  ct <- cor.test(df$OS, df$score, method = "spearman", exact = FALSE)
  shape_map_aml <- c(Prim.AML = 15, Mye.AML = 17, Ery.AML = 16, Lym.AML = 18)
  p <- ggplot(df, aes(x = OS, y = score)) +
    geom_point(aes(color = moldis, shape = moldis), size = 0.8) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
    labs(title = title, x = "OS (Days)", y = "Score", color = "disease\nsubtype", shape = "disease\nsubtype") +
    annotate("label", x = -Inf, y = -Inf, label = paste0("rho = ", round(unname(ct$estimate), 4), "\n P = ", signif(ct$p.value, 4), " "),
             hjust = -0.1, vjust = -0.1, size = 2, fill = "white", label.size = 0.3,
             label.padding = unit(0.1, "lines"), label.r = unit(0.05, "lines")) +
    theme_bw(base_size = 7) +
    theme(plot.title = element_text(size = 6, hjust = 0.5), legend.title = element_text(size = 5),
          legend.text = element_text(size = 4), legend.key.size = unit(2, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm")) +
    guides(color = guide_legend(override.aes = list(size = 1)), shape = guide_legend(override.aes = list(size = 1))) +
    scale_shape_manual(values = shape_map_aml)
  if (!is.null(moldis_colors)) p <- p + scale_color_manual(values = moldis_colors)
  ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(file, ".png"))
  ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(file, ".pdf"))
  c(rho = unname(ct$estimate), p = ct$p.value)
}

# score_fun(d) -> numeric score per sample (d = one cohort from score_cohorts.rds)
lsc17_score <- function(d) {
  g <- intersect(names(LSC17_coef), colnames(d$gene_mtx))
  as.numeric(d$gene_mtx[, g, drop = FALSE] %*% LSC17_coef[g])
}

# ── Survival cohorts: per-cohort Cox + KM + disease meta-analysis ──────────
# datasets: list of cohorts (one cohort set); label: output suffix;
# in_sample: dataset names that were used for training (reported, never pooled)
eval_survival <- function(datasets, score_fun, label, outdir, age_strata, in_sample = character(), moldis_colors = NULL,
                          age_mode = c("strata", "covariate")) {
  age_mode <- match.arg(age_mode)
  km_dir <- paste0(outdir, "KM/")
  dir.create(km_dir, recursive = TRUE, showWarnings = FALSE)
  res <- rbindlist(lapply(datasets, function(d) {
    df <- d$meta
    df$score <- as.numeric(scale(score_fun(d)))
    df$lsc17 <- as.numeric(scale(lsc17_score(d)))
    has_sex <- length(unique(na.omit(df$sex))) > 1
    has_age <- d$name %in% age_strata && length(unique(na.omit(df$age_grp))) > 1
    covs <- c(if (has_sex) "sex", if (has_age) (if (age_mode == "strata") "strata(age_grp)" else "age"))
    df_all <- df # every sample with OS (atlas scatter); Cox/KM use complete covariates
    df <- df[complete.cases(df[, c("OS", "status", "score", "lsc17", if (has_sex) "sex", if (has_age) "age_grp", if (has_age) "age")]), ]
    f <- function(terms) as.formula(paste("Surv(OS, status) ~", paste(c(terms, covs), collapse = " + ")))
    s1 <- summary(fit1 <- coxph(f("score"), data = df))
    fit0 <- coxph(f("lsc17"), data = df)
    s2 <- summary(fit2 <- coxph(f(c("score", "lsc17")), data = df))
    # atlas (not independent, ~all events): score vs OS scatter instead of KM
    if (d$independent) {
      p_km <- plot_km_median(df$score, df$OS, df$status, paste0(d$name, " ", label), paste0(km_dir, "KM_", label, "_", d$name),
                             strata = if (has_age && age_mode == "strata") df$age_grp) # KM can't adjust for continuous age
      sp <- c(rho = NA_real_, p = NA_real_)
    } else {
      p_km <- NA_real_
      sp <- plot_atlas_aml(df_all, paste0(d$name, " ", label, " (n=", nrow(df_all), ")"),
                           paste0(outdir, "Atlas_score_vs_OS_", label), moldis_colors)
    }
    data.table(
      dataset = d$name, cohort = d$cohort, disease = d$disease, expr_type = d$expr_type,
      in_sample = d$name %in% in_sample, independent = d$independent,
      n = fit1$n, events = fit1$nevent, covariates = paste(c("score", covs), collapse = " + "),
      n_genes = d$n_genes_score, missing_genes = d$missing_genes,
      logHR = s1$coefficients["score", "coef"], se = s1$coefficients["score", "se(coef)"],
      HR_perSD = s1$conf.int["score", "exp(coef)"], HR_lower95 = s1$conf.int["score", "lower .95"],
      HR_upper95 = s1$conf.int["score", "upper .95"], p_value = s1$coefficients["score", "Pr(>|z|)"],
      C_score = concordance(Surv(OS, status) ~ score, data = df, reverse = TRUE)$concordance,
      C_LSC17 = concordance(Surv(OS, status) ~ lsc17, data = df, reverse = TRUE)$concordance,
      KM_logrank_p = p_km, KM_age_stratified = d$independent & has_age & age_mode == "strata",
      atlas_spearman_rho_OS = sp[["rho"]], atlas_spearman_p = sp[["p"]],
      HR_adjLSC17 = s2$conf.int["score", "exp(coef)"], HR_adjLSC17_lower95 = s2$conf.int["score", "lower .95"],
      HR_adjLSC17_upper95 = s2$conf.int["score", "upper .95"], p_adjLSC17 = s2$coefficients["score", "Pr(>|z|)"],
      HR_LSC17_in_joint = s2$conf.int["lsc17", "exp(coef)"],
      C_model_LSC17 = fit0$concordance["concordance"], C_model_LSC17_plus_score = fit2$concordance["concordance"],
      LRT_p_score_added_to_LSC17 = anova(fit0, fit2)[2, "Pr(>|Chi|)"])
  }))
  fwrite(res, paste0(outdir, "cox_summary_", label, ".csv"))

  # random-effects pooling within disease and overall: independent, out-of-sample cohorts only
  pool_dt <- res[independent & !in_sample]
  by_dis <- pool_dt[, meta_dl(logHR, se), by = disease]
  overall <- cbind(data.table(disease = "Overall"), meta_dl(pool_dt$logHR, pool_dt$se))
  # between-disease heterogeneity: Q across disease-level pooled estimates
  w <- 1 / by_dis$pooled_se^2
  Q_between <- sum(w * (by_dis$pooled_logHR - sum(w * by_dis$pooled_logHR) / sum(w))^2)
  meta_res <- rbind(by_dis, overall, fill = TRUE)
  meta_res[, Q_between_disease := Q_between]
  meta_res[, Q_between_disease_p := 1 - pchisq(Q_between, nrow(by_dis) - 1)]
  fwrite(meta_res, paste0(outdir, "meta_by_disease_", label, ".csv"))

  # forest: cohorts grouped by disease + overall pooled diamond (per-disease pools are in the csv)
  fdt <- rbind(
    res[, .(disease, label = paste0(dataset, ifelse(in_sample, " (training)", ifelse(!independent, " (not independent)", ""))),
            HR = HR_perSD, lo = HR_lower95, hi = HR_upper95, p = p_value, type = "cohort")],
    meta_res[disease == "Overall", .(disease, label = paste0("Pooled overall (k=", k, ")"), HR = pooled_HR,
                                      lo = pooled_lower95, hi = pooled_upper95, p = pooled_p, type = "pooled")])
  fdt[, disease := factor(disease, levels = c(disease_levels, "Overall"))]
  setorder(fdt, disease, type, label)
  fdt[, row := factor(seq_len(.N), levels = rev(seq_len(.N)))]
  p <- ggplot(fdt, aes(x = HR, y = row)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.3) +
    geom_point(aes(shape = type, color = disease), size = ifelse(fdt$type == "pooled", 2, 1)) +
    geom_text(aes(x = max(hi) * 1.1, label = paste0(sprintf("%.2f", HR), " (", sprintf("%.2f", lo), "-", sprintf("%.2f", hi),
                                                    ") p=", signif(p, 2))), hjust = 0, size = 1.5) +
    scale_y_discrete(labels = rev(fdt$label)) +
    scale_shape_manual(values = c(cohort = 16, pooled = 18)) +
    scale_x_log10() + expand_limits(x = max(fdt$hi) * 2.5) +
    labs(title = paste0("Score HR per SD (", label, "); between-disease Q p=", signif(meta_res$Q_between_disease_p[1], 2)),
         x = "HR per SD (95% CI)", y = NULL, shape = NULL, color = NULL) +
    theme_classic(base_size = 5) + theme(plot.title = element_text(size = 6, hjust = 0.5))
  ggsave(p, width = 130, height = 20 + 4 * nrow(fdt), units = "mm", filename = paste0(outdir, "forest_by_disease_", label, ".png"))
  ggsave(p, width = 130, height = 20 + 4 * nrow(fdt), units = "mm", filename = paste0(outdir, "forest_by_disease_", label, ".pdf"))
  list(cohorts = res, meta = meta_res)
}

# ── CML: Kendall's tau of score vs ordered group + score-per-group plot ────
eval_cml <- function(cml, score_fun, label, outdir) {
  cml_dir <- paste0(outdir, "CML/")
  dir.create(cml_dir, recursive = TRUE, showWarnings = FALSE)
  res <- rbindlist(lapply(cml, function(d) {
    d$gene_mtx[is.na(d$gene_mtx)] <- 0 # missing z (Radich: 2 BC samples, 1 gene each) = cohort mean
    df <- d$meta
    df$score <- score_fun(d)
    kt <- cor.test(as.numeric(df$group), df$score, method = "kendall", exact = FALSE)
    p <- if (!d$independent) ggplot(df, aes(x = group, y = score)) + # atlas: archived points + lm style
      geom_point(size = 0.8) +
      geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE) +
      annotate("label", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.1, size = 2, fill = "white", label.size = 0.3,
               label = paste0("tau = ", signif(unname(kt$estimate), 4), "\nP = ", signif(kt$p.value, 4))) +
      labs(title = paste0(d$name, " ", label, " (n=", nrow(df), ")"), x = d$group_label, y = "Score") +
      theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5))
    else ggplot(df, aes(x = group, y = score)) +
      geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3) +
      geom_jitter(width = 0.15, size = 0.5, alpha = 0.7) +
      stat_summary(aes(group = 1), fun = median, geom = "line", color = "#E74C3C", linewidth = 0.4) +
      annotate("label", x = 0.6, y = Inf, hjust = 0, vjust = 1.1, size = 2, fill = "white", label.size = 0.2,
               label = paste0("Kendall's tau = ", round(unname(kt$estimate), 3), "\nP = ", signif(kt$p.value, 3))) +
      labs(title = paste0(d$name, " ", label, " (n=", nrow(df), ")"), x = d$group_label, y = "Score") +
      theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5))
    ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(cml_dir, "CML_", label, "_", d$name, ".png"))
    ggsave(p, width = 60, height = 50, units = "mm", filename = paste0(cml_dir, "CML_", label, "_", d$name, ".pdf"))
    cbind(data.table(dataset = d$name, groups = paste(levels(df$group), collapse = " < "), n = nrow(df),
                     n_genes = d$n_genes_score, missing_genes = d$missing_genes,
                     kendall_tau = unname(kt$estimate), p_value = kt$p.value),
          as.data.table(as.list(tapply(df$score, df$group, median))) |> setNames(paste0("median_", levels(df$group))))
  }), fill = TRUE)
  fwrite(res, paste0(outdir, "cml_kendall_", label, ".csv"))
  res
}
