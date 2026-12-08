# Description:
# gse37642_train_test, step 3 (MDS): test the GSE37642-trained 20-gene score in Gerstung MDS (GSE58831).
#   Cox (117 with age + sex, 40 deaths, 66% censored): coxph(OS ~ score per SD + age + sex) -> cox_results_MDS.csv, KM plot;
#   per-term Wald / LRT / PH (cox.zph) -> cox_terms_MDS.csv, plots/zph_GerstungMDS.
# Requires train_gse37642.R.

source("scripts/4_prognosis/AML/00_utils.R")

res <- cox_test("GerstungMDS")
fwrite(res, paste0(outdir, "cox_results_MDS.csv"))
terms <- cox_terms("GerstungMDS")
fwrite(terms, paste0(outdir, "cox_terms_MDS.csv"))
print(res); print(terms)
message("Saved MDS test outputs to ", outdir)
