# Organize the BeatAML data into a cleaned count table: DESeq normalized (VST) and log2(FPKM+1) with gene symbol
# & a metadata table: with OS, censoring status, sex, age and other clinical covariates
# stored in BulkData folder
# Data downloaded from the original publication
# Replaces 5_process_bulk_XENA_BEATAML.R:
#   - Ensembl -> symbol via org.Hs.eg.db (as in 5_process_bulk_AML_TARGET.R) instead of biomaRt
#   - Xena log2(x+1) values are back-transformed BEFORE summing Ensembl IDs that share a symbol
#   - aggregate(.~Symbol) drops unmapped (NA) rows itself, so no [-1,] row removal

library(AnnotationDbi)
library(org.Hs.eg.db)
library(survival) # coxph
library(DESeq2)
library(dplyr)

# BeatAML Xena ----

# Extracting the original 451 samples
mapping <- read.csv("inputs/Bulk_RNAseq/BeatAML2/beataml_waves1to4_sample_mapping.csv",header = TRUE)
rpkm <- read.csv("inputs/Bulk_RNAseq/OG_PUB/BEATAML1/BeatAML1_S8_RPKM.csv",header = TRUE,check.names = FALSE)
#all the samples to be mapped
selected_samples = mapping[mapping$labId %in% colnames(rpkm)[-c(1,2)],"dbgap_rnaseq_sample"]
selected_samples = sub("R$", "", selected_samples)
# load counts and fpkm and normalized expression
counts <- read.csv("inputs/Bulk_RNAseq/BeatAML/BEATAML1.0-COHORT.star_counts.tsv",sep = "\t",row.names = 1, header = TRUE, check.names = FALSE)
fpkm <- read.csv("inputs/Bulk_RNAseq/BeatAML/BEATAML1.0-COHORT.star_fpkm.tsv",sep = "\t",row.names = 1, header = TRUE, check.names = FALSE)
normExp <- read.csv("inputs/Bulk_RNAseq/BeatAML2/beataml_waves1to4_norm_exp_dbgap.txt",sep = "\t",row.names = 1, header = TRUE, check.names = FALSE)

# load metadata
clin_annot <- read.csv("inputs/Bulk_RNAseq/BeatAML2/beataml_wv1to4_clinical.csv",header = TRUE)
clin_annot$matchedID = sub("R$", "", clin_annot$dbgap_rnaseq_sample)
# clin_annot_XENA <- read.csv("inputs/Bulk_RNAseq/BeatAML/BEATAML1.0-COHORT.clinical.tsv", sep = "\t")
#clin_annot_beat1 <- read.csv("inputs/Bulk_RNAseq/OG_PUB/BEATAML1/BeatAML_S5_clinical_summary_2018_10_24.csv")

### Process counts ----
# Ensembl to Gene symbol
ensembl_ids <- sub("\\.\\d+$", "", rownames(counts))

# Get gene symbols
map <- mapIds(org.Hs.eg.db,
              keys      = ensembl_ids,
              keytype   = "ENSEMBL",
              column    = "SYMBOL",
              multiVals = "first")

# Xena star_counts / star_fpkm are log2(x+1): back-transform BEFORE summing Ensembl IDs that share a symbol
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

#NormExpr
normExpmat <- as.matrix(normExp[, grep("^BA.*R$", colnames(normExp))])
rownames(normExpmat) <- normExp$display_label
colnames(normExpmat) <- sub("R$", "", colnames(normExpmat))

### Process meta ----
clin_annot = clin_annot[clin_annot$matchedID %in% selected_samples,]
# columns to check:
# Step 1: check sample collection time (at diagnosis) & primary disease site = bone marrow
# XENA columns
# table(clin_annot$tumor_descriptor.samples)
# table(clin_annot$preservation_method.samples)
# table(clin_annot$sample_type.samples)
table(clin_annot$isDenovo == TRUE)
table(clin_annot$priorMalignancyNonMyeloid == "n")
table(clin_annot$ageAtSpecimenAcquisition - clin_annot$ageAtDiagnosis == 0)


# Step 2: Check survival data: days_to_last_followup, days_to_death, vital_status
clin_annot$OS = clin_annot$overallSurvival
clin_annot$OS[which(clin_annot$OS == 0)] = 0.1 # none
clin_annot = clin_annot[which(clin_annot$vitalStatus != "Unknown"),]
clin_annot$status = ifelse(clin_annot$vitalStatus == "Alive",0,1)
clin_annot$rnaSeq = NULL # identical with analysisRnaSeq
clin_annot$exomeSeq = NULL # identical with analysisExomeSeq
clin_annot$totalDrug = NULL # identical with analysisDrug


# Step 3: Collect Clinical Groupings
#clin_annot$tumor_karyotype <- clin_annot$finalFusion #clin_annot$Karyotype # full karyotype, require further cleaning
#clin_annot$primary_diagnosis.diagnoses

OSmeta = clin_annot[, c("OS","status")]
rownames(OSmeta) = clin_annot$dbgap_rnaseq_sample
rownames(OSmeta) = sub("R$", "", rownames(OSmeta))

OSmeta$age = clin_annot$ageAtSpecimenAcquisition
OSmeta$sex = clin_annot$consensus_sex
OSmeta$sex = ifelse(OSmeta$sex == "Female", "F", "M")
OSmeta$race = clin_annot$inferred_ethnicity
OSmeta$mostRecentTreatmentType = clin_annot$mostRecentTreatmentType
OSmeta$prior_diagnosis = clin_annot$priorMalignancyType
OSmeta$tumor_class = clin_annot$FAB.Blast.Morphology
OSmeta$tumor_riskgroup = clin_annot$ELN2017
OSmeta$specimen_type = clin_annot$specimenType

# subsetting the matrix
counts_recovered = counts_recovered[,rownames(OSmeta)]
fpkm = fpkm[,rownames(OSmeta)]
normExpmat = normExpmat[,rownames(OSmeta)]

### expression ----
inpCounts <- round(counts_recovered)
inpColData = data.frame(row.names = colnames(inpCounts))

dds <- DESeqDataSetFromMatrix(countData = inpCounts, colData = inpColData, design = ~ 1)
dds <- estimateSizeFactors(dds)
vsd <- vst(dds)
vst_expr <- assay(vsd)
write.csv(vst_expr, file = "outputs/4_prognosis/BulkData/BeatAML_Xena_vst.csv")
#vst_expr_z <- t(scale(t(vst_expr)))

write.csv(fpkm, file = "outputs/4_prognosis/BulkData/BeatAML_Xena_FPKM.csv")

write.csv(normExpmat, file = "outputs/4_prognosis/BulkData/BeatAML_normExp.csv")

write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/BeatAML_Xena_SurvMeta.csv")

OSmeta$karyotype = clin_annot$consensusAMLFusions
OSmeta$specificDx = clin_annot$specificDxAtInclusion
OSmeta$otherCytogenetics = clin_annot$otherCytogenetics
OSmeta$FLT3.ITD = clin_annot$FLT3.ITD
OSmeta$NPM1 = clin_annot$NPM1
OSmeta$RUNX1 = clin_annot$RUNX1
OSmeta$ASXL1 = clin_annot$ASXL1
OSmeta$TP53 = clin_annot$TP53
write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/BeatAML_Xena_FullMeta.csv")
