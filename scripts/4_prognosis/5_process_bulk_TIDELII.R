library(dplyr)
library(stringr)

# TIDEL-II CML ----

# illumina microarray (HumanHT-12 v4, neqc-normalised log2); highest-mean probe kept per gene
lines <- readLines("inputs/Bulk_RNAseq/TIDEL-II_CML/HumanHT-12_V4_0_R2_15002873_B.csv")
header_line <- grep("Probe_Id", lines)
illumina_annot <- read.csv("inputs/Bulk_RNAseq/TIDEL-II_CML/HumanHT-12_V4_0_R2_15002873_B.csv",skip = header_line - 1, stringsAsFactors = FALSE)
# Remove control probes 
illumina_annot_clean <- subset(illumina_annot, Source != "ILMN_Controls")
# Keep relevant columns
illumina_annot_clean <- illumina_annot_clean[, c("Probe_Id", "Symbol", "Chromosome", "Probe_Sequence")]

count_matrix <- read.csv("inputs/Bulk_RNAseq/TIDEL-II_CML/CML MNC 120 neqc removal probes 0.05 normalised data.csv")
clin_annot = read.csv("inputs/Bulk_RNAseq/TIDEL-II_CML/clinical_info.csv")
ht = read.csv("inputs/Bulk_RNAseq/TIDEL-II_CML/HT for Tidel II patients.csv", fileEncoding = "UTF-8-BOM")
ht$Trial_ID = trimws(ht$Trial_ID) # some IDs have trailing spaces (e.g. "ADE205 ")

# clean meta data
rownames(clin_annot) = clin_annot$TIDELII.No.
clin_annot = clin_annot[!is.na(clin_annot$EMR),]
keep_samples = intersect(clin_annot$TIDELII.No., colnames(count_matrix)) 
clin_annot = clin_annot[keep_samples,]
count_matrix = count_matrix[,c("TargetID",keep_samples)]

# modelling for EMR
y = clin_annot$EMR

# keep the highest-mean probe per gene (same rule as the Affymetrix cohorts, cf. WGCNA collapseRows "MaxMean"),
# mean over the retained samples; a gene whose probes are all NA keeps one all-NA row
probe_mean = rowMeans(count_matrix[, -1], na.rm = TRUE)
probe_mean[is.nan(probe_mean)] = -Inf
count_matrix = count_matrix[order(count_matrix$TargetID, -probe_mean), ]
count_matrix = count_matrix[!duplicated(count_matrix$TargetID), ]
inp_mtx = count_matrix[, -1]
rownames(inp_mtx) = count_matrix$TargetID

OSmeta = clin_annot[,c("Sample.Number","EMR","progression")] # colname in original input
colnames(OSmeta) = c("ID","EMR","status") # standard meta table colname
rownames(OSmeta) = clin_annot$TIDELII.No.  

OSmeta$age = clin_annot$Age.at.Screening
OSmeta$sex = clin_annot$Gender
OSmeta$sex = ifelse(OSmeta$sex == "Female", "F", "M")
OSmeta$race = "Unknown"
OSmeta$treatment =  "Unknown"
OSmeta$tumor_class = clin_annot$Transcript.Type
OSmeta$tumor_grade = clin_annot$progression
OSmeta$specimen_type = "PBMC"
# BCR-ABL1 halving time (days); NA for patients not in the HT file
OSmeta$HT = ht$Halving.time.in.days[match(rownames(OSmeta), ht$Trial_ID)]

write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/TIDEL2_CML_SurvMeta.csv")
write.csv(inp_mtx, file = "outputs/4_prognosis/BulkData/TIDEL2_CML_NormCounts.csv")

rm(list = ls());gc()
