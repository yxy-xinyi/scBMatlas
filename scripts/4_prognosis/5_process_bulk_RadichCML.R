#wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4170/matrix/GSE4170_series_matrix.txt.gz
#curl "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL2029&targ=self&form=text&view=data" -o inputs/Bulk_RNAseq/GSE4170/GPL2029.txt
#wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4170/soft/GSE4170_family.soft.gz -P inputs/Bulk_RNAseq/GSE4170/family_soft/

library(data.table)
library(AnnotationDbi)
library(org.Hs.eg.db)

# Radich CML (GSE4170) ----
# Rosetta/Merck 25k two-channel array (GPL2029); values are log10(sample / chronic-phase pool) ratios (VALUE: flagged spots removed);
# one probe per gene = highest mean LOGINTENSITY (average log intensity of the two channels, from the GSM tables in the
# family SOFT file), i.e. the most strongly expressed probe, as for the single-channel arrays
# No age/sex/survival available - only disease phase, so output is for Kendall's tau on CP < AP < BC

series_file <- "inputs/Bulk_RNAseq/GSE4170/GSE4170_series_matrix.txt"
gpl_file <- "inputs/Bulk_RNAseq/GSE4170/GPL2029.txt"
soft_file <- "inputs/Bulk_RNAseq/GSE4170/family_soft/GSE4170_family.soft.gz"

### clinical annot ----
# parse sample annotation from series matrix header (same content as GSE4170_clinical_data.xls)
hdr <- grep("^!Sample_", readLines(series_file), value = TRUE)
get_field <- function(key) gsub('"', "", strsplit(grep(key, hdr, value = TRUE, fixed = TRUE), "\t")[[1]][-1])
get_desc <- function(key) sub(paste0("^", key, ": "), "", get_field(paste0('"', key, ": ")))

clin_annot <- data.frame(
  GSM = get_field("!Sample_geo_accession"),
  Sample = get_field("!Sample_title"),
  type = get_desc("type"),
  blast_count = suppressWarnings(as.numeric(get_desc("blast count"))),
  center = as.numeric(get_desc("Center code")),
  imatinib = as.numeric(get_desc("imatinib analysis"))
)
table(clin_annot$type, clin_annot$center)

# keep CP/AP/BC; drop cd34, unknown, and center 5 (authors: not used for disease phase analysis)
clin_annot$phase <- NA
clin_annot$phase[clin_annot$type == "chronic"] <- "CP"
clin_annot$phase[clin_annot$type %in% c("accelerated phase", "ap-cyto")] <- "AP"
clin_annot$phase[clin_annot$type %in% c("blast crisis", "blast crisis remission")] <- "BC"
clin_annot <- clin_annot[!is.na(clin_annot$phase) & clin_annot$center != 5, ]
rownames(clin_annot) <- clin_annot$GSM
table(clin_annot$phase)

OSmeta <- clin_annot[, c("Sample", "phase")] # colname in original input
colnames(OSmeta) <- c("ID", "Assoc_group") # standard meta table colname
OSmeta$Assoc_group_ordinal <- as.numeric(factor(OSmeta$Assoc_group, levels = c("CP", "AP", "BC")))
OSmeta$age <- NA
OSmeta$sex <- NA
OSmeta$race <- "Unknown"
OSmeta$treatment <- "Unknown"
OSmeta$tumor_class <- clin_annot$type # ap-cyto = AP by clonal evolution only
OSmeta$tumor_grade <- clin_annot$blast_count
OSmeta$specimen_type <- "Unknown"
OSmeta$center <- clin_annot$center

### expression ----
count_matrix <- read.delim(series_file, comment.char = "!", check.names = FALSE)

gpl <- read.delim(gpl_file, skip = grep("^!platform_table_begin", readLines(gpl_file)), comment.char = "!", colClasses = "character")
# GPL symbols are outdated (e.g. ADFP = PLIN2, PPGB = CTSA): remap Entrez ID to current symbol, fall back to GPL symbol
# map only unique non-empty Entrez IDs, so mapIds returns a character vector (not a list)
entrez <- unique(gpl$GeneID[gpl$GeneID != ""])
sym <- mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
gpl$Symbol <- unname(sym[gpl$GeneID])
gpl$Symbol[is.na(gpl$Symbol) | gpl$GeneID == ""] <- gpl$GeneSymbol[is.na(gpl$Symbol) | gpl$GeneID == ""]
gpl <- gpl[gpl$Symbol != "", ]
map <- setNames(gpl$Symbol, gpl$ID)

count_matrix$TargetID <- map[as.character(count_matrix$ID_REF)]
count_matrix <- count_matrix[!is.na(count_matrix$TargetID), ]
count_matrix_ids <- count_matrix$ID_REF # probe IDs, aligned with count_matrix rows (for LOGINTENSITY)
count_matrix <- count_matrix[, c("TargetID", rownames(OSmeta))]

# probe intensity: LOGINTENSITY per spot from each retained sample's GSM table in the family SOFT file
soft <- readLines(gzfile(soft_file))
soft_gsm <- sub("^\\^SAMPLE = ", "", grep("^\\^SAMPLE", soft, value = TRUE))
tab_begin <- grep("^!sample_table_begin", soft); tab_end <- grep("^!sample_table_end", soft)
log_int <- sapply(rownames(OSmeta), function(gsm) {
  i <- match(gsm, soft_gsm)
  tab <- fread(text = soft[(tab_begin[i] + 1):(tab_end[i] - 1)], sep = "\t", colClasses = c(ID_REF = "character"))
  tab$LOGINTENSITY[match(as.character(count_matrix_ids), tab$ID_REF)]
})
rm(soft)

# keep the most strongly expressed probe per gene: highest mean LOGINTENSITY over the retained samples
# (the single-channel arrays keep the highest-mean probe, cf. WGCNA collapseRows "MaxMean"; here VALUE is a ratio
# vs the CP pool, so its mean would pick the probe most up vs the pool rather than the best-measured one);
# a probe without intensity ranks last; a gene whose probes are all NA keeps one all-NA row
probe_mean <- rowMeans(log_int, na.rm = TRUE)
probe_mean[is.nan(probe_mean)] <- -Inf
count_matrix <- count_matrix[order(count_matrix$TargetID, -probe_mean), ]
count_matrix <- count_matrix[!duplicated(count_matrix$TargetID), ]
inp_mtx <- count_matrix[, -1]
rownames(inp_mtx) <- count_matrix$TargetID

write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/Radich_CML_SurvMeta.csv")
write.csv(inp_mtx, file = "outputs/4_prognosis/BulkData/Radich_CML_NormCounts.csv")

rm(list = ls()); gc()
