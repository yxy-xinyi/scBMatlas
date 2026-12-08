# wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58831/matrix/GSE58831_series_matrix.txt.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz

library(AnnotationDbi)
library(org.Hs.eg.db)

# Gerstung MDS (GSE58831) ----
# Affymetrix U133 Plus 2.0 (GPL570), BM CD34+ cells; values are GC-RMA log2 expression, highest-mean probe per gene
# clinical info from Gerstung et al. Nat Commun 2015, Supplementary Data 1

series_file <- "inputs/Bulk_RNAseq/GSE58831/GSE58831_series_matrix.txt"
gpl_file <- "inputs/Bulk_RNAseq/GSE58831/GPL570.annot.gz"

### clinical annot ----
clin_annot <- read.csv("inputs/Bulk_RNAseq/GSE58831/GSE58831_clinical_info.csv", skip = 1, check.names = FALSE)

# keep MDS only (drop 17 healthy controls, no clinical data)
clin_annot <- clin_annot[clin_annot$Type == "MDS", ]
rownames(clin_annot) <- clin_annot$GEOID

OSmeta <- clin_annot[, c("PDID", "Survival_days", "Status")] # colname in original input
colnames(OSmeta) <- c("ID", "OS", "status") # standard meta table colname
OSmeta$OS[which(OSmeta$OS <= 0)] <- NA # 3 samples with OS = 0 and 1 with OS = -273
OSmeta$age <- clin_annot$Age
OSmeta$sex <- ifelse(clin_annot$Gender == 1, "F", "M") # 0 = male, 1 = female (consistent with karyotype XY/XX)
OSmeta$race <- "Unknown"
OSmeta$treatment <- "Unknown"
OSmeta$tumor_class <- clin_annot$WHO_category
OSmeta$tumor_grade <- clin_annot$IPSS
OSmeta$specimen_type <- "BM"
OSmeta$AML_progression <- clin_annot$AML_progression_days
OSmeta$AML_status <- clin_annot$AML_status
OSmeta$BM_blasts_pct <- clin_annot$BM_blasts_pct

### expression ----
count_matrix <- read.delim(series_file, comment.char = "!", check.names = FALSE)

gpl_lines <- readLines(gzfile(gpl_file))
gpl <- read.delim(text = gpl_lines[(grep("^!platform_table_begin", gpl_lines) + 1):(grep("^!platform_table_end", gpl_lines) - 1)],
                  quote = "", colClasses = "character", check.names = FALSE)
# probes mapping to >1 gene: keep if exactly one non-LOC gene remains after removing uncharacterised LOC loci
# (brings back TMEM164, whose 3 probes are all co-annotated with LOC101928589); drop the rest
multi_ids <- strsplit(gpl$`Gene ID`, "///")
multi_sym <- strsplit(gpl$`Gene symbol`, "///")
for (i in which(lengths(multi_ids) > 1 & lengths(multi_ids) == lengths(multi_sym))) {
  real <- !grepl("^LOC", multi_sym[[i]])
  if (sum(real) == 1) {
    gpl$`Gene ID`[i] <- multi_ids[[i]][real]
    gpl$`Gene symbol`[i] <- multi_sym[[i]][real]
  }
}
gpl <- gpl[!grepl("///", gpl$`Gene ID`), ]
# remap Entrez ID to current symbol (as in Radich CML), fall back to GPL symbol
entrez <- unique(gpl$`Gene ID`[gpl$`Gene ID` != ""])
sym <- mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
gpl$Symbol <- unname(sym[gpl$`Gene ID`])
gpl$Symbol[is.na(gpl$Symbol)] <- gpl$`Gene symbol`[is.na(gpl$Symbol)]
gpl <- gpl[gpl$Symbol != "", ]
map <- setNames(gpl$Symbol, gpl$ID)

count_matrix$TargetID <- unname(map[count_matrix$ID_REF])
count_matrix <- count_matrix[!is.na(count_matrix$TargetID), c("TargetID", rownames(OSmeta))]

# keep the highest-mean probe per gene (Affymetrix convention, cf. WGCNA collapseRows "MaxMean"),
# mean over the retained samples; a gene whose probes are all NA keeps one all-NA row
probe_mean <- rowMeans(count_matrix[, -1], na.rm = TRUE)
probe_mean[is.nan(probe_mean)] <- -Inf
count_matrix <- count_matrix[order(count_matrix$TargetID, -probe_mean), ]
count_matrix <- count_matrix[!duplicated(count_matrix$TargetID), ]
inp_mtx <- count_matrix[, -1]
rownames(inp_mtx) <- count_matrix$TargetID

write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/GerstungMDS_SurvMeta.csv")
write.csv(inp_mtx, file = "outputs/4_prognosis/BulkData/GerstungMDS_NormCounts.csv")

rm(list = ls()); gc()
