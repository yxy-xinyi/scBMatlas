# Description:
# radich_train_test, step 1: load the four CML cohorts, restrict to the 17 panel genes present in all of
# them, and z-score each gene within each cohort.
#   Radich_CML  (GSE4170, Rosetta two-channel, log10 ratio vs CP pool): training = CP 42 + BC 28
#               ("blast crisis remission" 4 and AP 17 kept for description only, not trained on).
#               Genes z-scored with the mean / SD of the 70 training samples; AP and remission samples
#               scaled with the same mean / SD. MBOAT7 and PNPLA2 are not on the array.
#   Ko2020_CML  (HT12 v4, BM CD34+): CP 13, myeloid BC 13, lymphoid BC 5. TGFB1 is not in the released file.
#   TIDELII_CML (HT12 v4, neqc log2): CP at diagnosis with 3-month BCR-ABL (EMR, %), n = 118, and later
#               progression to blast crisis (status BC 5 / noBC 113; samples are CP at diagnosis). Old Illumina
#               symbols mapped: C19ORF22 -> R3HDM4, FAM116B -> DENND6B (only when the current symbol is absent).
#   Atlas_CML   (scBM pseudobulk, DESeq2 vst; not independent - panel derived from the atlas):
#               z-scored vst from shared/outputs/score_cohorts.rds (aCML 9 < bCML 9 < cCML 6 < bcCML 4)
#   GSE14671    (McWeeney 2010, GPL570 RMA log2, CD34+ at diagnosis; 12-month imatinib response, Responder = CCyR,
#               NonResponder = >65% Ph+): two cohorts z-scored separately, as the isolation differs:
#               GSE14671_Training (FACS-sorted from cryopreserved MNC; 24 R / 12 NR) and
#               GSE14671_Validation (MACS-separated from fresh MNC; 17 R / 6 NR). All 20 panel genes present.
# Missing values (Radich GBP2 / R3HDM4, one spot each) stay NA; score_of() sets them to 0 (cohort mean).
#   -> outputs/cohorts.rds (list: genes = 17 genes, cohorts = per cohort name, meta, z (samples x genes), independent)

library(data.table)

m      <- "outputs/4_prognosis/"
outdir <- paste0(m, "CML_outputs/")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
bd     <- "outputs/4_prognosis/BulkData/"
genes20 <- readRDS("outputs/2_DE/HSPC_DE_matched/sig20_matched.rds")
alias  <- c(C19ORF22 = "R3HDM4", FAM116B = "DENND6B") # old -> current symbol

# panel rows (current symbols, or an old symbol when the current one is absent) -> samples x genes
read_genes <- function(path) {
  pat <- paste0('^"(|', paste(c(genes20, names(alias)), collapse = "|"), ')",')
  dt  <- fread(cmd = sprintf("grep -E '%s' '%s'", pat, path), header = TRUE)
  x <- as.matrix(dt[, -1]); rownames(x) <- dt[[1]]
  old <- intersect(names(alias), rownames(x))
  old <- old[!alias[old] %in% rownames(x)]
  if (length(old)) { message("  ", basename(path), ": using old symbol ", paste0(old, " -> ", alias[old], collapse = ", "))
                     rownames(x)[match(old, rownames(x))] <- alias[old] }
  t(x[intersect(genes20, rownames(x)), , drop = FALSE])
}
zscore <- function(x, ref = x) sweep(sweep(x, 2, colMeans(ref, na.rm = TRUE)), 2, apply(ref, 2, sd, na.rm = TRUE), "/")

raw <- list()
# Radich: phase CP / AP / BC; tumor_class flags blast crisis remission; center for the sensitivity fit
meta <- fread(paste0(bd, "Radich_CML_SurvMeta.csv"))[, .(ID = V1, phase = Assoc_group, tumor_class, center)]
x <- read_genes(paste0(bd, "Radich_CML_NormCounts.csv")); meta <- meta[ID %in% rownames(x)]
meta[, train := phase == "CP" | (phase == "BC" & tumor_class != "blast crisis remission")]
meta[, group := factor(ifelse(tumor_class == "blast crisis remission", "BC remission", phase), levels = c("CP", "AP", "BC", "BC remission"))]
meta[, y := fifelse(train, as.integer(phase == "BC"), NA_integer_)]
raw$Radich_CML <- list(x = x[meta$ID, , drop = FALSE], meta = as.data.frame(meta), independent = TRUE)

# Ko2020: CP / MBC / LBC
meta <- fread(paste0(bd, "Ko2020_CML_SurvMeta.csv"))[, .(ID = V1, group = factor(tumor_class, levels = c("CP", "MBC", "LBC")))]
x <- read_genes(paste0(bd, "Ko2020_CML_NormCounts.csv")); meta <- meta[ID %in% rownames(x)]
meta[, y := as.integer(group != "CP")]
raw$Ko2020_CML <- list(x = x[meta$ID, , drop = FALSE], meta = as.data.frame(meta), independent = TRUE)

# TIDEL-II: continuous EMR + 3 groups (<=1% includes 1%, 1-10% includes 10%); later BC progression
meta <- fread(paste0(bd, "TIDEL2_CML_SurvMeta.csv"))[, .(ID = V1, EMR, BC = status)]
x <- read_genes(paste0(bd, "TIDEL2_CML_NormCounts.csv")); meta <- meta[ID %in% rownames(x) & !is.na(EMR)]
meta[, group := cut(EMR, c(-Inf, 1, 10, Inf), labels = c("<=1%", "1-10%", ">10%"))]
meta[, BC := factor(BC, levels = c("noBC", "BC"))]
raw$TIDELII_CML <- list(x = x[meta$ID, , drop = FALSE], meta = as.data.frame(meta), independent = TRUE)

# atlas CML: shared/outputs/score_cohorts.rds stores the vst already z-scored over these 28 samples;
# z-scoring it again below returns it unchanged
a <- readRDS(paste0(m, "shared_outputs/score_cohorts.rds"))$cml$Atlas_CML
raw$Atlas_CML <- list(x = a$gene_mtx, meta = data.frame(ID = a$meta$ID, group = a$meta$group), independent = FALSE)

# GSE14671: one file, split by set (MolSub/5_process_bulk_GSE14671.R)
meta <- fread(paste0(bd, "GSE14671_SurvMeta.csv"))[, .(ID = V1, set, isolation, response)]
x <- read_genes(paste0(bd, "GSE14671_NormCounts.csv")); meta <- meta[ID %in% rownames(x)]
meta[, group := factor(response, levels = c("Responder", "NonResponder"))]
meta[, y := as.integer(group == "NonResponder")]
for (st in c("Training", "Validation")) { mt <- meta[set == st]
  raw[[paste0("GSE14671_", st)]] <- list(x = x[mt$ID, , drop = FALSE], meta = as.data.frame(mt), independent = TRUE) }

genes <- Reduce(intersect, lapply(raw, function(r) colnames(r$x)))
genes <- genes20[genes20 %in% genes] # panel order
message("Genes common to all CML cohorts: ", length(genes), "/20; dropped: ", paste(setdiff(genes20, genes), collapse = ", "))

cohorts <- lapply(names(raw), function(nm) { r <- raw[[nm]]; x <- r$x[, genes, drop = FALSE]
  ref <- if (nm == "Radich_CML") x[r$meta$train, , drop = FALSE] else x
  list(name = nm, meta = r$meta, z = zscore(x, ref), independent = r$independent) })
names(cohorts) <- names(raw)

for (nm in names(cohorts)) message(sprintf("%-12s n=%d, genes=%d, NA values=%d; groups: %s", nm, nrow(cohorts[[nm]]$z), ncol(cohorts[[nm]]$z),
                                           sum(is.na(cohorts[[nm]]$z)), paste(names(table(cohorts[[nm]]$meta$group)), table(cohorts[[nm]]$meta$group), collapse = ", ")))
saveRDS(list(genes = genes, cohorts = cohorts), paste0(outdir, "cohorts.rds"))
message("Saved ", outdir, "cohorts.rds")
