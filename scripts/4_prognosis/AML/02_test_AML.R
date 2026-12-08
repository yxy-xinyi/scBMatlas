# Description:
# gse37642_train_test, step 3 (AML): test the GSE37642-trained 20-gene score in AML cohorts.
#   Cox, coxph(OS ~ score per SD + age + sex where recorded): TCGA, BeatAML (Initial Diagnosis),
#     TARGET (paediatric, 09A) - external; GSE37642 GPL96 (U133A + B) / GPL570 - training (in-sample)
#     -> cox_results_AML.csv, KM per cohort; per-term Wald / LRT / PH (cox.zph) -> cox_terms_AML.csv, plots/zph_*;
#        forest plot (in-sample rows labelled "(training)"); the forest plot
#        also shows Gerstung MDS (same Cox test, refitted here; its CSV is written by 03_test_MDS.R)
#   Spearman (< 50 deaths, ~all died): scBM atlas AML (not independent), deaths only -> spearman_results_AML.csv
# Requires train_gse37642.R.

source("scripts/4_prognosis/AML/00_utils.R")

cox_res <- rbindlist(lapply(c("TCGA_vst", "BeatAML_vst", "TARGET_vst", "GSE37642_GPL96", "GSE37642_GPL570"), cox_test))
fwrite(cox_res, paste0(outdir, "cox_results_AML.csv"))
cox_terms_res <- rbindlist(lapply(cox_res$dataset, cox_terms), fill = TRUE)
fwrite(cox_terms_res, paste0(outdir, "cox_terms_AML.csv"))
forest_plot(rbind(cox_res, cox_test("GerstungMDS")), "Cox hazards for overall survival",
            paste0(outdir, "plots/forest_AML"))

sp_res <- spearman_test("Atlas_AML", deaths_only_plot = TRUE) # plot deaths only; CSV keeps both rhos
fwrite(sp_res, paste0(outdir, "spearman_results_AML.csv"))
print(cox_res); print(cox_terms_res); print(sp_res)
message("Saved AML test outputs to ", outdir)
