# wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14671/matrix/GSE14671_series_matrix.txt.gz -P inputs/Bulk_RNAseq/GSE14671/
# GPL570.annot.gz copied from inputs/Bulk_RNAseq/GSE58831/
#   (https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz)

library(AnnotationDbi)
library(org.Hs.eg.db)

# GSE14671 (McWeeney 2010, CML-CP imatinib response) ----
# Affymetrix HG-U133 Plus 2.0 (GPL570), RMA log2 (no transform), CD34+ cells at diagnosis before imatinib
# response at 12 months imatinib: Responder = CCyR, NonResponder = >65% Ph+ metaphases
# training set (36): CD34+ FACS-sorted from cryopreserved MNC; validation set (23): MACS-separated from fresh MNC
#   -> one combined file, set/isolation kept so scores can be z-scored within set downstream
# no age/sex/survival available on GEO -> NA
# highest-mean probe kept per gene (same as GSE37642)

inp_dir <- "inputs/Bulk_RNAseq/GSE14671/"
series_file <- paste0(inp_dir, "GSE14671_series_matrix.txt.gz")

### clinical annot ----
# parse sample annotation from series matrix header
hdr <- grep("^!Sample_", readLines(gzfile(series_file)), value = TRUE)
get_field <- function(key) gsub('"', "", strsplit(grep(key, hdr, value = TRUE, fixed = TRUE), "\t")[[1]][-1])
clin_annot <- data.frame(
  GSM = get_field("!Sample_geo_accession"),
  title = get_field("!Sample_title"),             # e.g. "Training Set NonResponder 1"
  isolation = get_field("!Sample_characteristics_ch1")
)
rownames(clin_annot) <- clin_annot$GSM

OSmeta <- data.frame(ID = clin_annot$GSM, row.names = clin_annot$GSM)
OSmeta$response <- ifelse(grepl("NonResponder", clin_annot$title), "NonResponder", "Responder")
OSmeta$set <- sub(" Set .*", "", clin_annot$title)
OSmeta$isolation <- ifelse(grepl("FACS", clin_annot$isolation), "FACS", "MACS")
OSmeta$OS <- NA
OSmeta$status <- NA
OSmeta$age <- NA
OSmeta$sex <- NA
OSmeta$race <- "Unknown"
OSmeta$treatment <- "imatinib"
OSmeta$tumor_class <- "CML-CP"
OSmeta$tumor_grade <- "Unknown"
OSmeta$specimen_type <- "CD34+"

### expression ----
count_matrix <- read.delim(gzfile(series_file), comment.char = "!", check.names = FALSE)

gpl_lines <- readLines(gzfile(paste0(inp_dir, "GPL570.annot.gz")))
gpl <- read.delim(text = gpl_lines[(grep("^!platform_table_begin", gpl_lines) + 1):(grep("^!platform_table_end", gpl_lines) - 1)],
                  quote = "", colClasses = "character", check.names = FALSE)
# probes mapping to >1 gene: keep if exactly one non-LOC gene remains after removing uncharacterised LOC loci
# (same rule as 5_process_GerstungMDS.R, e.g. TMEM164 co-annotated with LOC101928589); drop the rest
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
# remap Entrez ID to current symbol, fall back to GPL symbol
entrez <- unique(gpl$`Gene ID`[gpl$`Gene ID` != ""])
sym <- mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
gpl$Symbol <- unname(sym[gpl$`Gene ID`])
gpl$Symbol[is.na(gpl$Symbol)] <- gpl$`Gene symbol`[is.na(gpl$Symbol)]
gpl <- gpl[gpl$Symbol != "", ]
map <- setNames(gpl$Symbol, gpl$ID)

count_matrix$TargetID <- unname(map[count_matrix$ID_REF])
count_matrix <- count_matrix[!is.na(count_matrix$TargetID), c("TargetID", rownames(OSmeta))]

# keep the highest-mean probe per gene (Affymetrix convention, cf. WGCNA collapseRows "MaxMean"),
# mean over all samples; a gene whose probes are all NA keeps one all-NA row
probe_mean <- rowMeans(count_matrix[, -1], na.rm = TRUE)
probe_mean[is.nan(probe_mean)] <- -Inf
count_matrix <- count_matrix[order(count_matrix$TargetID, -probe_mean), ]
count_matrix <- count_matrix[!duplicated(count_matrix$TargetID), ]
inp_mtx <- count_matrix[, -1]
rownames(inp_mtx) <- count_matrix$TargetID

write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/GSE14671_SurvMeta.csv")
write.csv(inp_mtx, file = "outputs/4_prognosis/BulkData/GSE14671_NormCounts.csv")

rm(list = ls()); gc()
