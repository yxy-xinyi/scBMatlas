# radich_train_test — methodology

Train a ridge logistic regression on Radich (CP vs BC) using the panel genes present in every CML cohort.
Then test the resulting gene score in Ko2020, TIDEL-II and the atlas CML samples.
The only input taken from another folder is the atlas CML pseudobulk, read from `shared/outputs/score_cohorts.rds`
(built by `shared/00_load_score_cohorts.R`). That avoids rebuilding the pseudobulk from the Seurat object.

## Scripts (run in order from the `scBM/` project root, RStudio container `rstudio-4.3.2_OyLab.sif`)

| Script | Does | Reads | Writes (`outputs/`) |
|---|---|---|---|
| `01_load_cohorts.R` | loads the 4 CML cohorts, keeps the 17 genes common to all, z-scores genes per cohort | BulkData files, `shared/outputs/score_cohorts.rds` | `cohorts.rds` |
| `00_utils.R` | helpers sourced by `02` and `03`: setup, `score_of()`, `auc_of()`, `violin_plot()`, `stat_box()` | `cohorts.rds`, `Radich_ridge_fit.rds` (once trained) | — |
| `02_train_radich.R` | ridge fit, nested CV AUC, centre 1 + 2 sensitivity fit, in-sample plot | `cohorts.rds` | `Radich_ridge_fit.rds`, `Radich_ridge_coefficients.csv`, `Radich_training_performance.csv`, `plots/Radich_ridge_coefficients`, `plots/Radich_insample_score` |
| `03_test.R` | tests in Ko2020, TIDEL-II, atlas; lambda sensitivity | `cohorts.rds`, `Radich_ridge_fit.rds` | `test_results.csv`, `lambda_sensitivity.csv`, `test_scores.csv`, `plots/test_Ko2020_CML`, `plots/test_TIDELII_EMR`, `plots/test_TIDELII_CML`, `plots/test_TIDELII_BC`, `plots/test_Atlas_CML` |

## Cohorts and genes (01)

| Cohort | Platform | Samples | Role |
|---|---|---|---|
| Radich_CML (GSE4170) | Rosetta two-channel, log10 ratio vs CP pool | CP 42 + BC 28 trained on. AP 17 and "blast crisis remission" 4 are scored for description only | training |
| Ko2020_CML | HT12 v4, BM CD34+ | CP 13, myeloid BC 13, lymphoid BC 5 (cell lines excluded in `5_process_bulk_Ko2020.R`) | test |
| TIDELII_CML | HT12 v4, neqc log2 | CP at diagnosis with 3-month BCR-ABL (EMR): ≤1% 73, 1–10% 31, >10% 14. Later progression to blast crisis (`status`): BC 5, no BC 113 | test |
| Atlas_CML | scBM pseudobulk, DESeq2 vst | aCML 9, bCML 9, cCML 6, bcCML 4 | test, not independent (panel derived from the atlas) |

**Genes.** The score uses the 17 panel genes present in all four cohorts.

| Missing gene | Cohort | How it was checked |
|---|---|---|
| MBOAT7, PNPLA2 | Radich (GPL2029) | Not found by current symbol, Entrez ID or old aliases. All 108 GenBank/RefSeq accessions that `org.Hs.eg.db` lists for the two genes were matched against `GB_ACC`, with no hit. The same match does find TGFB1 there. |
| TGFB1 | Ko2020 | Not found by symbol, Entrez ID 7040 or NM_000660. The released file holds only 26,609 of the ~47k HT12 v4 probes, so it was most likely removed by filtering. |

**Aliases.** TIDEL-II uses old Illumina symbols: C19ORF22 is renamed to R3HDM4 and FAM116B to DENND6B, but only when the current symbol is absent.

**z-scoring:**
- Radich: each gene is centred and scaled with the mean and SD of the 70 training samples. The AP and remission samples use the same mean and SD.
- Every other cohort: genes are z-scored within that cohort.
- The z-scores depend on each cohort's case mix (40% BC in Radich training, 58% in Ko2020, 0% in TIDEL-II). Scores are therefore compared within a cohort, never between cohorts.

**Missing values.** One Radich spot is missing (R3HDM4, GSM95155). It is set to z = 0, the cohort mean.

## Training (02)

**Model:**
- `glmnet(alpha = 0, family = "binomial", standardize = FALSE)` on the z-scored genes, with BC = 1.
- Lambda is `lambda.min` of the CV deviance averaged over 50 repeats of stratified 10-fold CV, on glmnet's default lambda grid.
- Score = Σ coefficient × z. The intercept is dropped. A higher score means more BC-like.

**Performance:**
- In-sample AUC.
- Nested CV AUC: 20 repeats of stratified 5-fold outer CV, with lambda chosen again by 10-fold CV inside each outer training fold. Gene z-scoring uses all 70 samples. It is unsupervised and is not refitted per fold.

**Sensitivity check.** The same fit on centres 1 + 2 only (CP 42, BC 20), because CP samples come only from these centres. Its coefficients are compared with the main fit.

**Description.** The in-sample score in CP / AP / BC / remission, with Kendall tau over CP < AP < BC.

**Known limitation: perfect separation.**
- With these 17 genes, Radich CP and BC separate perfectly: in-sample and nested CV AUC are both 1.00.
- CV deviance therefore keeps falling as lambda → 0, and `lambda.min` sits at the small end of the default grid (λ = 0.044). The chosen lambda is arbitrary within the flat region.
- The coefficient direction barely changes over λ = 100 to 1e-5 (Pearson r ≥ 0.96 with the chosen fit).
- `03` repeats every primary test at λ = 10, 1, 0.1, 0.01 and 0.001 (`lambda_sensitivity.csv`).

## Tests (03)

All tests are in the expected direction: a higher score should go with advanced disease or poor response.

| Cohort | Primary | Secondary |
|---|---|---|
| Ko2020 | CP vs BC (MBC + LBC): AUC (BC positive), Wilcoxon p, logistic OR per SD of score | CP vs MBC, CP vs LBC (AUC, Wilcoxon) |
| TIDEL-II | Spearman rho, score vs continuous EMR | Kendall tau over ≤1% < 1–10% < >10% (`cut(EMR, c(-Inf, 1, 10, Inf))`); EMR >10% vs ≤10% (AUC, Wilcoxon, logistic); later BC vs no BC (5 vs 113, AUC, Wilcoxon). All TIDEL-II samples are CP at diagnosis, so this tests later progression, not phase at sampling |
| Atlas | Kendall tau over aCML < bCML < cCML < bcCML | — |

## Results (run 2026-10-23)

**Radich (training):**
- In-sample AUC = 1.00 and nested CV AUC = 1.00. In-sample Kendall over CP < AP < BC: tau = 0.73.
- The centre 1 + 2 fit agrees closely with the main fit: coefficient r = 0.98, and 16 of 17 signs agree (TMEM164 flips; it is near 0 in both).
- Largest BC weights: SMYD3, DENND6B, ST3GAL4, PLIN2. Largest CP weights: R3HDM4, CTSA, ARRB1.

**Tests at the chosen lambda:**

| Cohort | Test | Result |
|---|---|---|
| Ko2020 | CP vs BC | AUC 0.73, p = 0.032, OR 2.34 per SD |
| Ko2020 | CP vs MBC | AUC 0.79, p = 0.014 |
| Ko2020 | CP vs LBC | AUC 0.58, p = 0.62 (n = 5) |
| TIDEL-II | Spearman vs EMR | rho −0.11, p = 0.23 (opposite to the expected direction; null) |
| TIDEL-II | Kendall over EMR groups | tau −0.04, p = 0.62 |
| TIDEL-II | EMR >10% vs ≤10% | AUC 0.57, p = 0.42 |
| TIDEL-II | later BC vs no BC | AUC 0.63, p = 0.32 (5 BC) |
| Atlas | Kendall over the 4 groups | tau +0.47, p = 0.0016 (not independent) |

**Lambda sensitivity:**
- Ko2020 depends on lambda: CP vs BC AUC is 0.80 at λ = 0.001, 0.77 at 0.01, 0.68 at 0.1, 0.55 at 1 and 0.50 at 10, even though the coefficient correlation stays ≥ 0.98.
- TIDEL-II (rho −0.10 to −0.14) and the atlas (tau 0.36 to 0.51, all p < 0.05) are stable.
