# Organize the TARGET AML data into a cleaned count table: DESeq normalized (VST) and FPKM with gene symbol
# & a metadata table: with OS, censoring status, sex, age and other clinical covariates
# stored in BulkData folder
# Replaces the TARGET section of 5_process_bulk_AML_TCGA_TARGET.R: OS/status now come from the GDC portal
# clinical.tsv, which has follow-up for alive patients (the Xena survival.tsv only listed deceased patients)

library(biomaRt) # Ensemble ID mapping
library(AnnotationDbi)
library(org.Hs.eg.db)

library(DESeq2)
library(dplyr)

# Target AML Xena ----
# input RNAseq count matrix and clinical annotations
# count matrix
counts <- read.csv("inputs/Bulk_RNAseq/TargetAML/TARGET-AML.star_counts.tsv", sep = "\t", header = TRUE, check.names = FALSE)
rownames(counts) = counts$Ensembl_ID
fpkm <- read.csv("inputs/Bulk_RNAseq/TargetAML/TARGET-AML.star_fpkm.tsv",sep = "\t",row.names = 1, header = TRUE, check.names = FALSE)
clin_annot =  read.csv("inputs/Bulk_RNAseq/TargetAML/TARGET-AML.clinical.tsv", sep = "\t", header = TRUE)
# survival from GDC portal clinical.tsv (Xena TARGET-AML.survival.tsv only has deceased patients, no follow-up for alive)
# patient-level: status from vital_status; OS = days_to_death (Dead) or days_to_last_follow_up (Alive)
gdc_clin = read.delim("inputs/Bulk_RNAseq/TargetAML/clinical.tsv", na.strings = c("--", "'--"), check.names = FALSE, quote = "")
max_or_na = function(x) { x = suppressWarnings(as.numeric(x)); if (all(is.na(x))) NA else max(x, na.rm = TRUE) }
pat_surv = gdc_clin %>%
  group_by(X_PATIENT = cases.submitter_id) %>%
  summarise(vital = dplyr::first(na.omit(demographic.vital_status)),
            days_to_death = max_or_na(demographic.days_to_death),
            days_to_follow_up = max_or_na(diagnoses.days_to_last_follow_up)) %>%
  filter(vital %in% c("Alive", "Dead")) %>%  # drop Not Reported / Unknown
  mutate(OS = ifelse(vital == "Dead", 1, 0),
         OS.time = ifelse(vital == "Dead", days_to_death, days_to_follow_up))
# map each sample barcode to its patient (TARGET-xx-XXXXXX)
surv_annot = data.frame(sample = clin_annot$sample,
                        X_PATIENT = sub("^(TARGET-[^-]+-[^-]+).*", "\\1", clin_annot$sample))
surv_annot = merge(surv_annot, pat_surv[, c("X_PATIENT", "OS.time", "OS")], by = "X_PATIENT")

# Ensembl to Gene symbol
ensembl_ids <- sub("\\.\\d+$", "", rownames(counts))

# Get gene symbols
map <- mapIds(org.Hs.eg.db,
              keys      = ensembl_ids,
              keytype   = "ENSEMBL",
              column    = "SYMBOL",
              multiVals = "first")


# Xena star_counts / star_fpkm are log2(x+1): back-transform BEFORE summing Ensembl IDs that share a symbol
# (summing log values multiplies them); aggregate(.~Symbol) already drops rows without a symbol, so no [-1,] needed
counts$Ensembl_ID = NULL
counts_lin = 2^counts - 1
counts_lin$Symbol = map[ensembl_ids]
tmp = aggregate(.~Symbol, counts_lin, FUN = sum)
rownames(tmp) = tmp$Symbol
tmp$Symbol = NULL
counts_recovered = tmp

# map FPKM by its own Ensembl IDs (not the counts row order); re-log so the FPKM output stays log2(FPKM+1)
fpkm_ids = sub("\\.\\d+$", "", rownames(fpkm))
fpkm_lin = 2^fpkm - 1
fpkm_lin$Symbol = map[fpkm_ids]
tmp = aggregate(.~Symbol, fpkm_lin, FUN = sum)
rownames(tmp) = tmp$Symbol
tmp$Symbol = NULL
fpkm = log2(tmp + 1)

# keep samples with survival annotations only
keep_sample = intersect(colnames(counts_recovered), surv_annot$sample)
keep_sample = intersect(clin_annot$sample, keep_sample)
counts_recovered = counts_recovered[,keep_sample]

## metadata ----
# remove samples with NA OS
surv_annot <- surv_annot[!is.na(surv_annot$OS.time), ]
# Step 1: check sample collection time (at diagnosis) & primary/de novo disease??
# clin_annot$primary_diagnosis.diagnoses == "Acute myeloid leukemia, NOS"
# clin_annot$days_to_diagnosis.diagnoses == 0

# Step 2: match surv samples with clin annot samples
merged_meta <- merge(
  clin_annot,
  surv_annot,
  by = "sample",
  all = FALSE
)
# keep one sample per patient
filtered_meta <- merged_meta %>%
  group_by(X_PATIENT, specimen_type.samples) %>%
  dplyr::slice(1) %>%  # Keep first occurrence
  ungroup()

# Step 3: append metadata
# age, sex, race, treatment (most recent, indicate transplant status) 
# tumor class, tumor grade, specimen_type
OSmeta = filtered_meta[,c("OS.time","OS")] # colname in original input
colnames(OSmeta) = c("OS","status") # standard meta table colname
OSmeta$ID = filtered_meta$sample
# add age and sex
OSmeta$age = filtered_meta$age_at_index.demographic 
OSmeta$sex = filtered_meta$gender.demographic
OSmeta$sex = ifelse(OSmeta$sex == "female", "F", "M")
OSmeta$race = filtered_meta$race.demographic

# BMT status: pair each treatment_type with its treatment_or_therapy flag by position.
# Split on the "', '" list separator, NOT on "," - entries such as
# "Stem Cell Transplantation, NOS" / "Pharmaceutical Therapy, NOS" contain commas.
parse_gdc_list <- function(x) {
  if (is.na(x) || x == "") return(character(0))
  gsub("^\\['|'\\]$", "", strsplit(x, "', '", fixed = TRUE)[[1]])
}
get_bmt <- function(tt, yn) {
  tt <- parse_gdc_list(tt); yn <- parse_gdc_list(yn)
  if (length(tt) != length(yn)) return("unknown") # unpaired lists (0 cases in TARGET-AML)
  v <- yn[tt == "Stem Cell Transplantation, NOS"]
  if (any(v == "yes")) "yes" else if (length(v) && all(v == "no")) "no" else "unknown"
}
OSmeta$treatment <- filtered_meta$treatment_type.treatments.diagnoses
OSmeta$treatment_array <- filtered_meta$treatment_or_therapy.treatments.diagnoses
OSmeta$bmt <- unname(mapply(get_bmt, filtered_meta$treatment_type.treatments.diagnoses,
                            filtered_meta$treatment_or_therapy.treatments.diagnoses))
table(OSmeta$bmt, useNA = "ifany")

OSmeta$tumor_class = filtered_meta$classification_of_tumor.diagnoses
OSmeta$tumor_grade = filtered_meta$tumor_grade.diagnoses
OSmeta$specimen_type =filtered_meta$specimen_type.samples


### BM samples ----
OSmeta_BM = OSmeta[OSmeta$specimen_type == "Bone Marrow NOS",]
common_sample = intersect(colnames(counts_recovered),OSmeta_BM$ID)
OSmeta_BM = OSmeta_BM[OSmeta_BM$ID %in% common_sample,]
write.csv(OSmeta_BM, file = "outputs/4_prognosis/BulkData/TargetAML_BM_Xena_SurvMeta.csv")
### expression ----
inpCounts <- round(counts_recovered[,common_sample])
inpColData = data.frame(row.names = colnames(inpCounts))

dds <- DESeqDataSetFromMatrix(countData = inpCounts, colData = inpColData, design = ~ 1)
dds <- estimateSizeFactors(dds)
vsd <- vst(dds)
vst_expr <- assay(vsd) 
write.csv(vst_expr, file = "outputs/4_prognosis/BulkData/TargetAML_BM_Xena_vst.csv")
# vst_expr_z <- t(scale(t(vst_expr)))

## FPKM
common_id = intersect(OSmeta_BM$ID,colnames(fpkm))
fpkmBM = fpkm[,common_id]
write.csv(fpkmBM, file = "outputs/4_prognosis/BulkData/TargetAML_BM_Xena_FPKM.csv")

### PB samples ----
OSmeta_PB = OSmeta[OSmeta$specimen_type == "Peripheral Blood NOS",]
common_sample = intersect(colnames(counts_recovered),OSmeta_PB$ID)
OSmeta_PB = OSmeta_PB[OSmeta_PB$ID %in% common_sample,]
write.csv(OSmeta_PB, file = "outputs/4_prognosis/BulkData/TargetAML_PB_Xena_SurvMeta.csv")
### expression ----
common_sample = intersect(colnames(counts_recovered),OSmeta_PB$ID)
inpCounts <- round(counts_recovered[,common_sample])
inpColData = data.frame(row.names = colnames(inpCounts))

dds <- DESeqDataSetFromMatrix(countData = inpCounts, colData = inpColData, design = ~ 1)
dds <- estimateSizeFactors(dds)
vsd <- vst(dds)
vst_expr <- assay(vsd) 
#vst_expr_z <- t(scale(t(vst_expr)))
write.csv(vst_expr, file = "outputs/4_prognosis/BulkData/TargetAML_PB_Xena_vst.csv")

## FPKM
common_id = intersect(OSmeta_PB$ID,colnames(fpkm))
fpkmPB = fpkm[,common_id]
write.csv(fpkmPB, file = "outputs/4_prognosis/BulkData/TargetAML_PB_Xena_FPKM.csv")

rm(list = ls());gc()

