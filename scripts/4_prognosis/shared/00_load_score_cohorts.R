# Description:
# Load every cohort used by gse37642_train_test/, 20gene_CML/, test/LSC17/, test/describe/05 (and the archived
# test_archived/run_coeff*/ runs) once and cache it. Gene panel = command-line argument:
#   Rscript 00_load_score_cohorts.R          -> 20-gene panel (sig20_matched), shared/outputs/score_cohorts.rds
#   Rscript 00_load_score_cohorts.R HSC98    -> HSC98 (HSC_sig_98.rds), shared/outputs/score_cohorts_HSC98.rds
# Genes: the panel + LSC17 genes (for the LSC17-adjusted models), z-scored within each analysed sample set.
#
# Survival cohorts (OS endpoint); RNA-seq cohorts use DESeq2 vst only (FPKM set removed):
#   AML     TCGA_vst
#           BeatAML_vst                 - BM + PB, Initial Diagnosis samples only
#                                         (diseaseStageAtSpecimenCollection); test_archived/run_coeff training set
#           GSE37642_GPL96 / _GPL570    - array, no sex data
#           Atlas_AML                   - scBM pseudobulk; NOT independent (panel derived from the atlas)
#   pedAML  TARGET_vst                  - 09A diagnosis BM; no patient >=60
#   MDS     GerstungMDS                 - array
#   BP-CMML BP-CMML_vst                 - OS months -> days
#   CMML    Atlas_CMML                  - scBM pseudobulk, one sample per patient (Ferrall22-mpnCMML2-M65-H
#                                         dropped); NOT independent; not in surv_sets (used by
#                                         gse37642_train_test/03_test_CMML.R and test/LSC17/LSC17_CMML.R)
#
# CML cohorts (ordered group endpoint, Kendall's tau):
#   Radich_CML  - phase CP < AP < BC (log10 ratio array)
#   TIDELII_CML - 3-month EMR (BCR-ABL %) group <=1% < 1-10% < >10%
#   Atlas_CML   - aCML < bCML < cCML < bcCML (pseudobulk; NOT independent)

library(data.table)
library(Seurat)
library(DESeq2)
set.seed(42)
source("scripts/4_prognosis/shared/score_utils.R")

outdir <- "outputs/4_prognosis/shared_outputs/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
panel <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(panel)) panel <- "sig20"
panel_genes <- switch(panel, sig20 = train_genes,
                      HSC98 = readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")$gene,
                      stop("unknown panel: ", panel))
cache_file <- paste0(outdir, if (panel == "sig20") "score_cohorts.rds" else paste0("score_cohorts_", panel, ".rds"))
message("Gene panel ", panel, ": ", length(panel_genes), " genes")
genes_all <- unique(c(panel_genes, names(LSC17_coef)))

# ── Builders ────────────────────────────────────────────────────────────────
# meta needs ID, OS, status; optional age, sex, specimen
build_surv <- function(name, cohort, disease, expr_type, expr_mtx, meta, independent = TRUE) {
  for (v in c("age", "sex", "specimen_type")) if (!v %in% names(meta)) meta[[v]] <- NA
  common <- intersect(colnames(expr_mtx), meta$ID)
  meta <- meta[match(common, meta$ID), ]
  expr_mtx <- expr_mtx[, common, drop = FALSE]
  keep <- !is.na(meta$OS) & !is.na(meta$status) & meta$OS > 0 & colSums(is.na(expr_mtx)) == 0
  meta <- meta[keep, ]
  meta$age_grp <- factor(ifelse(meta$age >= 60, ">=60", "<60"), levels = c("<60", ">=60"))
  meta$sex <- factor(meta$sex, levels = c("F", "M"))
  gene_mtx <- zscore(expr_mtx[, keep, drop = FALSE])
  missing <- setdiff(panel_genes, colnames(gene_mtx))
  message(sprintf("%-16s %-7s n=%d, events=%d, panel genes=%d, LSC17 genes=%d, sex=%s, age=%s", name, disease, nrow(meta),
                  sum(meta$status == 1), length(panel_genes) - length(missing), length(intersect(names(LSC17_coef), colnames(gene_mtx))),
                  any(!is.na(meta$sex)), any(!is.na(meta$age))))
  list(name = name, cohort = cohort, disease = disease, expr_type = expr_type, independent = independent,
       gene_mtx = gene_mtx, meta = meta, n_genes_score = length(panel_genes) - length(missing), missing_genes = paste(missing, collapse = ","))
}

# meta needs ID + group (ordered factor, low -> high risk)
build_cml <- function(name, expr_mtx, meta, group_label, independent = TRUE) {
  common <- intersect(colnames(expr_mtx), meta$ID)
  meta <- meta[match(common, meta$ID), ]
  meta <- meta[!is.na(meta$group), ]
  expr_mtx <- expr_mtx[, meta$ID, drop = FALSE]
  gene_mtx <- zscore(expr_mtx)
  missing <- setdiff(panel_genes, colnames(gene_mtx))
  message(sprintf("%-16s CML     n=%d, panel genes=%d, groups: %s", name, nrow(meta), length(panel_genes) - length(missing),
                  paste(names(table(meta$group)), table(meta$group), sep = ":", collapse = " ")))
  list(name = name, gene_mtx = gene_mtx, meta = meta, group_label = group_label, independent = independent,
       n_genes_score = length(panel_genes) - length(missing), missing_genes = paste(missing, collapse = ","))
}

surv <- list(); cml <- list()

# ── TCGA ────────────────────────────────────────────────────────────────────
meta <- fread(paste0(bd, "TCGA_Xena_SurvMeta.csv"))
meta <- as.data.frame(meta[, .(ID = V1, OS, status, age, sex, specimen_type)])
surv$TCGA_vst  <- build_surv("TCGA_vst",  "TCGA", "AML", "vst",  read_panel(paste0(bd, "TCGA_Xena_vst.csv"), genes_all), meta)

# ── BeatAML: BM + PB, Initial Diagnosis only ───────────────────────────────
meta <- fread(paste0(bd, "BeatAML_Xena_SurvMeta.csv"))
clin <- fread("inputs/Bulk_RNAseq/BeatAML2/beataml_wv1to4_clinical.csv")
meta[, stage := clin$diseaseStageAtSpecimenCollection[match(V1, sub("R$", "", clin$dbgap_rnaseq_sample))]]
meta <- meta[specimen_type %in% c("Bone Marrow Aspirate", "Peripheral Blood") & stage == "Initial Diagnosis"]
meta[, specimen := factor(ifelse(specimen_type == "Bone Marrow Aspirate", "BM", "PB"), levels = c("BM", "PB"))]
meta <- as.data.frame(meta[, .(ID = V1, OS, status, age, sex, specimen)])
surv$BeatAML_vst  <- build_surv("BeatAML_vst",  "BeatAML", "AML", "vst",  read_panel(paste0(bd, "BeatAML_Xena_vst.csv"), genes_all), meta)

# ── TARGET (BM, 09A diagnosis) - paediatric ────────────────────────────────
meta <- fread(paste0(bd, "TargetAML_BM_Xena_SurvMeta.csv"))[grepl("-09A$", ID)]
meta <- as.data.frame(meta[, .(ID, OS, status, age, sex)])
surv$TARGET_vst  <- build_surv("TARGET_vst",  "TARGET", "pedAML", "vst",  read_panel(paste0(bd, "TargetAML_BM_Xena_vst.csv"), genes_all), meta)

# ── GSE37642 arrays (no sex) ────────────────────────────────────────────────
for (pl in c("GPL96", "GPL570")) {
  fn <- if (pl == "GPL96") "GSE37642_GPL96_GPL97" else paste0("GSE37642_", pl) # input file stem (GPL96 = U133A + U133B)
  meta <- fread(paste0(bd, fn, "_SurvMeta.csv"))
  meta <- as.data.frame(meta[, .(ID = V1, OS, status, age)])
  nm <- paste0("GSE37642_", pl)
  surv[[nm]] <- build_surv(nm, nm, "AML", "array", read_panel(paste0(bd, fn, "_NormCounts.csv"), genes_all), meta)
}

# ── Gerstung MDS ────────────────────────────────────────────────────────────
meta <- fread(paste0(bd, "GerstungMDS_SurvMeta.csv"))
meta <- as.data.frame(meta[, .(ID = V1, OS, status, age, sex)])
surv$GerstungMDS <- build_surv("GerstungMDS", "GerstungMDS", "MDS", "array",
                               read_panel(paste0(bd, "GerstungMDS_NormCounts.csv"), genes_all), meta)

# ── BP-CMML (OS months -> days) ────────────────────────────────────────────
meta <- fread(paste0(bd, "BP-CMML_SurvMeta.csv"))
meta <- as.data.frame(meta[, .(ID = as.character(ID), OS = OS * 30.4375, status, age, sex)])
surv$`BP-CMML_vst` <- build_surv("BP-CMML_vst", "BP-CMML", "BP-CMML", "vst",
                                 read_panel(paste0(bd, "BP-CMML_NormCounts.csv"), genes_all), meta)

# ── CML: Radich (phase) and TIDEL-II (EMR group) ───────────────────────────
meta <- fread(paste0(bd, "Radich_CML_SurvMeta.csv"))
meta <- as.data.frame(meta[, .(ID = V1, group = factor(Assoc_group, levels = c("CP", "AP", "BC")))])
cml$Radich_CML <- build_cml("Radich_CML", read_panel(paste0(bd, "Radich_CML_NormCounts.csv"), panel_genes), meta, "Disease phase")

# TIDEL-II (Illumina HT-12) keeps old symbols: old -> current, used only when the current symbol is absent
tidel_alias <- c(C19ORF22 = "R3HDM4", FAM116B = "DENND6B", # 20-gene panel
                 C5ORF62 = "SMIM3", CUGBP1 = "CELF1", CXORF38 = "CXorf38", GPR172A = "SLC52A2", NP = "PNP", # HSC98
                 PRSSL1 = "PRSS57", SAPS1 = "PPP6R1", SDCCAG1 = "NEMF")
read_tidel <- function(path, genes) {
  x <- read_panel(path, c(genes, names(tidel_alias)))
  old <- intersect(names(tidel_alias), rownames(x))
  old <- old[tidel_alias[old] %in% genes & !tidel_alias[old] %in% rownames(x)]
  if (length(old)) message("TIDELII_CML: using old symbol ", paste0(old, " -> ", tidel_alias[old], collapse = ", "))
  rownames(x)[match(old, rownames(x))] <- tidel_alias[old]
  x[intersect(genes, rownames(x)), , drop = FALSE]
}
meta <- fread(paste0(bd, "TIDEL2_CML_SurvMeta.csv"))
meta <- as.data.frame(meta[, .(ID = V1, group = cut(EMR, c(-Inf, 1, 10, Inf), labels = c("<=1%", "1-10%", ">10%")))])
cml$TIDELII_CML <- build_cml("TIDELII_CML", read_tidel(paste0(bd, "TIDEL2_CML_NormCounts.csv"), panel_genes), meta,
                             "3-month BCR-ABL (EMR)")

# ── scBM atlas: AML (survival) + CML (groups), pseudobulk vst ───────────────
seuHSPC <- readRDS("outputs/2_DE/seuHSPC_processed.rds")
inpGrp <- fread("inputs/Datasets for scBM.csv")
remap_age <- setNames(inpGrp$Age, inpGrp$orig.ident)
remap_os  <- setNames(inpGrp$`Overall Survival`, inpGrp$orig.ident)
remap_vs  <- setNames(inpGrp$`Vital Status`, inpGrp$orig.ident)

pseudobulk_vst <- function(seu) {
  keep <- names(table(seu$orig.ident)[table(seu$orig.ident) >= 50])
  seu <- subset(seu, subset = orig.ident %in% keep)
  cnt <- round(AggregateExpression(seu, return.seurat = FALSE, group.by = "orig.ident")$RNA)
  dds <- estimateSizeFactors(DESeqDataSetFromMatrix(cnt, data.frame(row.names = colnames(cnt)), design = ~1))
  assay(vst(dds))
}

seu_aml <- subset(seuHSPC, subset = disease %in% c("AML", "pedAML", "sAML", "tAML"))
seu_aml <- subset(seu_aml, subset = orig.ident %in% names(remap_os[!is.na(remap_os)]))
atlas_expr <- pseudobulk_vst(seu_aml)
meta <- data.frame(ID = colnames(atlas_expr))
meta$age    <- as.numeric(remap_age[meta$ID])
meta$sex    <- substr(tstrsplit(meta$ID, "-")[[3]], 1, 1) # orig.ident sexAge field, as in 20gene_survival_test_atlas_AMLCML.R
meta$OS     <- as.numeric(remap_os[meta$ID])
meta$status <- as.numeric(remap_vs[meta$ID]) - 1 # 1=alive,2=dead -> 0/1
moldis_map <- unique(data.table(ID = as.character(seu_aml$orig.ident), moldis = as.character(seu_aml$moldis)))[, .(moldis = moldis[1]), by = ID]
meta$moldis <- moldis_map$moldis[match(meta$ID, moldis_map$ID)] # colours the atlas score-vs-OS scatter
surv$Atlas_AML <- build_surv("Atlas_AML", "Atlas_AML", "AML", "pseudobulk_vst",
                             atlas_expr[intersect(genes_all, rownames(atlas_expr)), ], meta, independent = FALSE)

# atlas CMML: one sample per patient (M65-H: keep mpnCMML0, drop mpnCMML2); not in surv_sets
seu_cmml <- subset(seuHSPC, subset = disease == "CMML")
seu_cmml <- subset(seu_cmml, subset = orig.ident %in% setdiff(names(remap_os[!is.na(remap_os)]), "Ferrall22-mpnCMML2-M65-H"))
cmml_expr <- pseudobulk_vst(seu_cmml)
meta <- data.frame(ID = colnames(cmml_expr))
meta$age    <- as.numeric(remap_age[meta$ID])
meta$sex    <- substr(tstrsplit(meta$ID, "-")[[3]], 1, 1)
meta$OS     <- as.numeric(remap_os[meta$ID])
meta$status <- as.numeric(remap_vs[meta$ID]) - 1 # 1=alive,2=dead -> 0/1
moldis_map <- unique(data.table(ID = as.character(seu_cmml$orig.ident), moldis = as.character(seu_cmml$moldis)))[, .(moldis = moldis[1]), by = ID]
meta$moldis <- moldis_map$moldis[match(meta$ID, moldis_map$ID)]
surv$Atlas_CMML <- build_surv("Atlas_CMML", "Atlas_CMML", "CMML", "pseudobulk_vst",
                              cmml_expr[intersect(genes_all, rownames(cmml_expr)), ], meta, independent = FALSE)

seu_cml <- subset(seuHSPC, subset = disease %in% c("aCML", "bCML", "cmbcCML", "clbcCML", "mbcCML", "lbcCML"))
cml_expr <- pseudobulk_vst(seu_cml)
dis <- unique(data.table(ID = as.character(seu_cml$orig.ident), disease = as.character(seu_cml$disease)))[, .(disease = disease[1]), by = ID]
dis[, group := ifelse(disease %in% c("cmbcCML", "clbcCML"), "cCML", ifelse(disease %in% c("mbcCML", "lbcCML"), "bcCML", disease))]
meta <- data.frame(ID = colnames(cml_expr))
meta$group <- factor(dis$group[match(meta$ID, dis$ID)], levels = c("aCML", "bCML", "cCML", "bcCML"))
cml$Atlas_CML <- build_cml("Atlas_CML", cml_expr[intersect(panel_genes, rownames(cml_expr)), ], meta,
                           "Prognostic group", independent = FALSE)
moldis_colors <- seuHSPC@misc$colMolDis # project moldis palette
rm(seuHSPC, seu_aml, seu_cmml, seu_cml); gc()

# ── Cohort sets (one expression type per cohort) ───────────────────────────
surv_sets <- list(
  vst  = c("TCGA_vst",  "BeatAML_vst",  "TARGET_vst",  "GSE37642_GPL96", "GSE37642_GPL570", "GerstungMDS", "BP-CMML_vst", "Atlas_AML")
)
saveRDS(list(surv = surv, cml = cml, surv_sets = surv_sets, moldis_colors = moldis_colors, panel = panel, panel_genes = panel_genes),
        cache_file)
message("Saved ", cache_file)
