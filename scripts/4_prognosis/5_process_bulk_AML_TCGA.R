# Organize the TCGA AML data into a cleaned count table: DESeq normalized (VST) and log2(FPKM+1) with gene symbol
# & a metadata table: with OS, censoring status, sex, age and other clinical covariates
# stored in BulkData folder
# Replaces the TCGA section of 5_process_bulk_AML_TCGA_TARGET.R:
#   - Ensembl -> symbol via org.Hs.eg.db (as in 5_process_bulk_AML_TARGET.R) instead of biomaRt
#   - Xena log2(x+1) values are back-transformed BEFORE summing Ensembl IDs that share a symbol
#   - aggregate(.~Symbol) drops unmapped (NA) rows itself, so no [-1,] row removal

library(AnnotationDbi)
library(org.Hs.eg.db)
library(survival) # coxph
library(DESeq2)
library(dplyr)

# TCGA Xena ----
counts <- read.csv("inputs/Bulk_RNAseq/TcgaAML/TCGA-LAML.star_counts.tsv",sep = "\t",row.names = 1, header = TRUE, check.names = FALSE)
fpkm <- read.csv("inputs/Bulk_RNAseq/TcgaAML/TCGA-LAML.star_fpkm.tsv",sep = "\t",row.names = 1, header = TRUE, check.names = FALSE)
clin_annot <-  read.csv("inputs/Bulk_RNAseq/OG_PUB/TCGA_LAML/clinical_patient_laml.tsv",row.names = 1, sep = "\t", header = TRUE)

### Process counts ----
# Ensembl to Gene symbol
ensembl_ids <- sub("\\.\\d+$", "", rownames(counts))

# Get gene symbols
map <- mapIds(org.Hs.eg.db,
              keys      = ensembl_ids,
              keytype   = "ENSEMBL",
              column    = "SYMBOL",
              multiVals = "first")

# For Counts
# Xena star_counts / star_fpkm are log2(x+1): back-transform BEFORE summing Ensembl IDs that share a symbol
counts_lin = 2^counts - 1
counts_lin$Symbol = map[ensembl_ids]
tmp = aggregate(.~Symbol, counts_lin, FUN = sum)
rownames(tmp) = tmp$Symbol
tmp$Symbol = NULL

counts_recovered = tmp
colnames(counts_recovered) = sub("-[0-9]{2}[A-Z]$", "", colnames(counts_recovered)) # remove suffix

# For FPKM
# map FPKM by its own Ensembl IDs (not the counts row order); re-log so the FPKM output stays log2(FPKM+1)
colnames(fpkm) = sub("-[0-9]{2}[A-Z]$", "", colnames(fpkm))
fpkm_ids = sub("\\.\\d+$", "", rownames(fpkm))
fpkm_lin = 2^fpkm - 1
fpkm_lin$Symbol = map[fpkm_ids]
tmp = aggregate(.~Symbol, fpkm_lin, FUN = sum)
rownames(tmp) = tmp$Symbol
tmp$Symbol = NULL
fpkm = log2(tmp + 1)

### Process meta ----
# columns to check: leukemia_specimen_cell_source_type
# Step 1: check sample collection time (at diagnosis) & primary disease site = bone marrow
table(clin_annot$days_to_initial_pathologic_diagnosis) # all 0s
# Step 2: Check survival data: days_to_last_followup, days_to_death, vital_status
clin_annot$OS <- with(clin_annot, {
  dd  <- suppressWarnings(as.numeric(replace(days_to_death, days_to_death == "[Not Applicable]", NA)))
  dlf <- suppressWarnings(as.numeric(replace(days_to_last_followup, days_to_last_followup == "[Not Applicable]", NA)))
  ifelse(is.na(dd), dlf, dd)
})
# Add small offset for OS = 0
clin_annot$OS[which(clin_annot$OS == 0 )] = 0.1
clin_annot$status = ifelse(clin_annot$vital_status == "LIVING",0,1)
# Step 3: Collect Clinical Groupings
clin_annot$tumor_karyotype <- with(clin_annot, {
  dd  <- suppressWarnings(replace(cytogenetic_abnormality, cytogenetic_abnormality_other == "[Not Available]", NA))
  dlf <- suppressWarnings(replace(cytogenetic_abnormality, cytogenetic_abnormality_other == "[Not Available]", NA))
  ifelse(is.na(dd), dlf, dd)
})

# remove samples with NA OS
clin_annot <- clin_annot[!is.na(clin_annot$OS), ]

OSmeta = clin_annot[, c("OS","status")]

OSmeta$age = clin_annot$age_at_initial_pathologic_diagnosis
OSmeta$sex = clin_annot$gender
OSmeta$sex = ifelse(OSmeta$sex == "FEMALE", "F", "M")
OSmeta$race = clin_annot$race
OSmeta$pretreatment_history = clin_annot$pretreatment_history
OSmeta$prior_diagnosis = clin_annot$prior_diagnosis
OSmeta$tumor_class = clin_annot$leukemia_french_american_british_morphology_code
OSmeta$tumor_riskgroup = clin_annot$acute_myeloid_leukemia_calgb_cytogenetics_risk_category
OSmeta$specimen_type = clin_annot$leukemia_specimen_cell_source_type
common_id = intersect(rownames(OSmeta), colnames(counts_recovered))
OSmeta = OSmeta[common_id,]
write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/TCGA_Xena_SurvMeta.csv")

counts_recovered = counts_recovered[,common_id]
inpCounts <- round(counts_recovered)
inpColData = data.frame(row.names = colnames(inpCounts))

dds <- DESeqDataSetFromMatrix(countData = inpCounts, colData = inpColData, design = ~ 1)
dds <- estimateSizeFactors(dds)
vsd <- vst(dds)
vst_expr <- assay(vsd)
write.csv(vst_expr, file = "outputs/4_prognosis/BulkData/TCGA_Xena_vst.csv")
#vst_expr_z <- t(scale(t(vst_expr)))

common_id = intersect(rownames(OSmeta),colnames(fpkm))
fpkm = fpkm[,common_id]
write.csv(fpkm, file = "outputs/4_prognosis/BulkData/TCGA_Xena_FPKM.csv")
