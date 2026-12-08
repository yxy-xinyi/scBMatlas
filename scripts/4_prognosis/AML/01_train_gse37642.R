# Description:
# Train the 20-gene Cox model on both GSE37642 arrays pooled, the platform as baseline strata
# (as test/gpl96_train_test/train_gpl96.R does on GPL96 alone).
#   GSE37642_GPL96  - U133A + U133B (GSE37642_GPL96_GPL97_* files), 422 patients
#   GSE37642_GPL570 - U133 Plus 2, 140 other patients
#   coxph(OS ~ 20 genes + age + strata(platform)), unpenalized, age continuous in years; no sex/specimen
#   data on GEO. Genes z-scored within each platform (shared/outputs/score_cohorts.rds) before stacking,
#   so platform differences in expression scale do not enter the coefficients; strata(platform) gives
#   each platform its own baseline hazard.
#   Only the 20 gene coefficients are the score weights; they are tested on every cohort in
#   test/compare_models/km_logrank_table.R ("GSE37642-trained 20-gene", GPL96 and GPL570 in-sample).
#   -> outputs/GSE37642_cox_coefficients.csv, outputs/GSE37642_cox_fit.rds (fit, gene_weights)

library(survival)
library(data.table)

m      <- "outputs/4_prognosis/"
outdir <- paste0(m, "AML_outputs/")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
genes <- readRDS("outputs/2_DE/HSPC_DE_matched/sig20_matched.rds")
co <- readRDS(paste0(m, "shared_outputs/score_cohorts.rds"))$surv

df <- rbindlist(lapply(c(GPL96 = "GSE37642_GPL96", GPL570 = "GSE37642_GPL570"), function(nm) {
  d <- co[[nm]]
  stopifnot(all(genes %in% colnames(d$gene_mtx)))
  data.table(d$meta[, c("ID", "OS", "status", "age")], d$gene_mtx[, genes])
}), idcol = "platform")
for (pl in unique(df$platform))
  message(sprintf("%-6s n=%d, deaths=%d", pl, df[platform == pl, .N], df[platform == pl, sum(status)]))

fit <- coxph(as.formula(paste("Surv(OS, status) ~", paste(c(genes, "age", "strata(platform)"), collapse = " + "))), data = df)
s <- summary(fit)
coef_dt <- data.table(term = rownames(s$coefficients), coef = s$coefficients[, "coef"], se = s$coefficients[, "se(coef)"],
                      HR = s$conf.int[, "exp(coef)"], HR_lower95 = s$conf.int[, "lower .95"], HR_upper95 = s$conf.int[, "upper .95"],
                      p = s$coefficients[, "Pr(>|z|)"], used_in_score = rownames(s$coefficients) %in% genes)
fwrite(coef_dt, paste0(outdir, "GSE37642_cox_coefficients.csv"))
message("GSE37642 pooled training: n=", fit$n, ", deaths=", fit$nevent, ", ", length(genes) + 1, " coefficients (",
        round(fit$nevent / (length(genes) + 1), 1), " deaths per coefficient); likelihood-ratio p (whole model) = ",
        signif(s$logtest["pvalue"], 2))
saveRDS(list(fit = fit, gene_weights = coef(fit)[genes]), paste0(outdir, "GSE37642_cox_fit.rds"))
print(coef_dt[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 2) else v)])
