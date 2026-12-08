# Description:
# Bar plot of the gene coefficients of the two trained scores, genes in the same order in both panels:
#   AML: GSE37642-trained Cox coefficients (log HR per gene SD; gse37642_train_test/outputs/GSE37642_cox_coefficients.csv,
#        gene terms only, age dropped), 20 genes
#   CML: Radich-trained ridge logistic coefficients (log OR per gene SD; 20gene_CML/radich_train_test/outputs/
#        Radich_ridge_coefficients.csv), 17 genes; the 3 genes not in all CML cohorts are marked NA
#   The two models are on different scales (Cox vs logistic), so each panel has its own y axis.
#   Genes ordered by the AML coefficient. -> shared/outputs/plots/coef_barplot_AML_CML (.png/.pdf)
#   Second plot: the two coefficients of each gene side by side on one axis (raw coefficients, not rescaled),
#   in the 20gene_CML/radich_train_test Radich_ridge_coefficients style -> coef_barplot_AML_CML_side (.png/.pdf)

library(data.table)
library(ggplot2)

m <- "outputs/4_prognosis/"
outdir <- paste0(m, "shared_outputs/plots/")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

aml <- fread(paste0(m, "AML_outputs/GSE37642_cox_coefficients.csv"))[used_in_score == TRUE, .(gene = term, coef)]
cml <- fread(paste0(m, "CML_outputs/Radich_ridge_coefficients.csv"))[, .(gene, coef)]
d <- rbind(cbind(model = "AML (GSE37642, Cox)", aml),
           cbind(model = "CML (GSE4170, logistic)", merge(aml[, .(gene)], cml, by = "gene", all.x = TRUE))) # CML-absent genes -> NA
d[, gene := factor(gene, levels = aml[order(-coef)]$gene)]
d[, model := factor(model, levels = c("AML (GSE37642, Cox)", "CML (GSE4170, logistic)"))]
message("No CML coefficient: ", paste(d[is.na(coef)]$gene, collapse = ", "))

p <- ggplot(d, aes(x = gene, y = coef, fill = model)) +
  geom_hline(yintercept = 0, linewidth = 0.2) +
  geom_col(data = d[!is.na(coef)], width = 0.7) +
  geom_text(data = d[is.na(coef)], aes(y = 0, label = "NA"), size = 1.8, vjust = -0.3) +
  facet_wrap(~model, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(`AML (GSE37642, Cox)` = "#C25450", `CML (GSE4170, logistic)` = "#4F7DBA")) +
  labs(title = "Gene coefficients of the trained scores", x = NULL, y = "Coefficient") +
  theme_bw(base_size = 6) +
  theme(plot.title = element_text(size = 6.5, hjust = 0.5), legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, size = 5), strip.text = element_text(size = 5.5),
        strip.background = element_rect(fill = "grey95"), panel.grid.major.x = element_blank())
ggsave(p, width = 90, height = 70, units = "mm", filename = paste0(outdir, "coef_barplot_AML_CML.png"))
ggsave(p, width = 90, height = 70, units = "mm", filename = paste0(outdir, "coef_barplot_AML_CML.pdf"))

# ── side by side (Radich_ridge_coefficients style) ─────────────────────────
d2 <- copy(d)[, model := factor(sub(" \\(.*", "", model), levels = c("AML", "CML"))]
d2[, gene := factor(gene, levels = rev(levels(gene)))] # largest AML coefficient on top
dw <- position_dodge(width = 0.7)
p2 <- ggplot(d2, aes(x = coef, y = gene, fill = model)) +
  geom_col(data = d2[, .(gene, model, coef = fifelse(is.na(coef), 0, coef))], position = dw, width = 0.65) + # NA as a 0-length bar keeps every gene at 2 slots
  geom_text(data = d2[, .(gene, model, lab = fifelse(is.na(coef), "NA", ""))], aes(x = 0, label = lab), position = dw, size = 1.6, hjust = -0.2) + # all rows so NA sits in the CML slot
  geom_vline(xintercept = 0, linewidth = 0.2) +
  scale_fill_manual(values = c(AML = "#C25450", CML = "#4F7DBA"), drop = FALSE, name = NULL,
                    labels = c(AML = "AML (GSE37642, Cox log HR)", CML = "CML (GSE4170, logistic log OR)")) +
  labs(title = "Gene coefficients of the trained scores", x = "Coefficient (per gene SD)", y = NULL) +
  theme_bw(base_size = 7) + theme(plot.title = element_text(size = 6, hjust = 0.5), legend.position = "bottom",
                                  legend.direction = "vertical", legend.key.size = unit(2.5, "mm"))
ggsave(p2, width = 65, height = 90, units = "mm", filename = paste0(outdir, "coef_barplot_AML_CML_side.png"))
ggsave(p2, width = 65, height = 90, units = "mm", filename = paste0(outdir, "coef_barplot_AML_CML_side.pdf"))
message("Saved coefficient bar plots to ", outdir)
