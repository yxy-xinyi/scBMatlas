# wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37642/matrix/GSE37642-GPL96_series_matrix.txt.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37642/matrix/GSE37642-GPL97_series_matrix.txt.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37642/matrix/GSE37642-GPL570_series_matrix.txt.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37642/suppl/GSE37642_Survival_data.txt.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL97/annot/GPL97.annot.gz
# wget https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz

library(AnnotationDbi)
library(org.Hs.eg.db)

# GSE37642 (AMLCG, adult AML) ----
# Affymetrix, RMA log2, BM mononuclear cells; highest-mean probe kept per gene; three array series:
#   GPL96  (U133A, 422 patients)      - all in survival data, all 20 genes -> used
#   GPL97  (U133B, same 422 patients as GPL96, different GSM IDs) -> combined with GPL96 by patient
#          (sample title AML_patient_x), so A+B together cover the same probes as U133 Plus 2
#   GPL570 (U133 Plus 2, 140 other patients) - all in survival data, all 20 genes -> used
# GPL96+GPL97 and GPL570 are written to separate files (different arrays; z-score within platform downstream)
# no sex available on GEO -> sex = NA

inp_dir <- "inputs/Bulk_RNAseq/GSE37642/"
surv <- read.delim(paste0(inp_dir, "GSE37642_Survival_data.txt"), check.names = FALSE)
rownames(surv) <- surv$SAMPLE

# gpl_ids: arrays measured on the same patients; the first one's GSM IDs are those in the survival data
process_platform <- function(gpl_ids) {
  gpl_id <- paste(gpl_ids, collapse = "_")
  series_file <- paste0(inp_dir, "GSE37642-", gpl_ids[1], "_series_matrix.txt.gz")

  ### clinical annot ----
  # parse sample characteristics from series matrix header
  hdr <- grep("^!Sample_", readLines(gzfile(series_file)), value = TRUE)
  get_field <- function(key) gsub('"', "", strsplit(grep(key, hdr, value = TRUE, fixed = TRUE), "\t")[[1]][-1])
  get_char <- function(key) sub(paste0("^", key, ": "), "", get_field(paste0('"', key, ": ")))
  clin_annot <- data.frame(
    GSM = get_field("!Sample_geo_accession"),
    age = as.numeric(get_char("age")),
    fab = get_char("fab"),
    runx1_runx1t1_fusion = get_char("runx1-runx1t1_fusion"),
    runx1_mutation = get_char("runx1_mutation")
  )
  rownames(clin_annot) <- clin_annot$GSM
  # keep samples documented in survival data
  clin_annot <- clin_annot[clin_annot$GSM %in% surv$SAMPLE, ]

  OSmeta <- surv[clin_annot$GSM, c("GEO_ID", "overall survival (days)", "life status")] # colname in original input
  colnames(OSmeta) <- c("ID", "OS", "status") # standard meta table colname
  OSmeta$status <- ifelse(OSmeta$status == "dead", 1, ifelse(OSmeta$status == "alive", 0, NA))
  OSmeta$age <- clin_annot$age
  OSmeta$sex <- NA # not available on GEO
  OSmeta$race <- "Unknown"
  OSmeta$treatment <- "Unknown"
  OSmeta$tumor_class <- clin_annot$fab
  OSmeta$tumor_grade <- "Unknown"
  OSmeta$specimen_type <- "BM"
  OSmeta$runx1_runx1t1_fusion <- clin_annot$runx1_runx1t1_fusion
  OSmeta$runx1_mutation <- clin_annot$runx1_mutation
  OSmeta$platform <- gpl_id

  ### expression ----
  # probe x sample table with gene symbol, columns renamed to the first array's GSM via sample title
  title_to_gsm <- setNames(get_field("!Sample_geo_accession"), get_field("!Sample_title"))
  read_array <- function(array_id) {
    array_file <- paste0(inp_dir, "GSE37642-", array_id, "_series_matrix.txt.gz")
    array_hdr <- grep("^!Sample_", readLines(gzfile(array_file)), value = TRUE)
    array_field <- function(key) gsub('"', "", strsplit(grep(key, array_hdr, value = TRUE, fixed = TRUE), "\t")[[1]][-1])
    count_matrix <- read.delim(gzfile(array_file), comment.char = "!", check.names = FALSE)
    gsm_to_title <- setNames(array_field("!Sample_title"), array_field("!Sample_geo_accession"))
    colnames(count_matrix)[-1] <- title_to_gsm[gsm_to_title[colnames(count_matrix)[-1]]]

    gpl_lines <- readLines(gzfile(paste0(inp_dir, array_id, ".annot.gz")))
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
    count_matrix[!is.na(count_matrix$TargetID), c("TargetID", rownames(OSmeta))]
  }
  # stack arrays (rbind keeps AFFX control probes present on both A and B as separate rows)
  count_matrix <- do.call(rbind, lapply(gpl_ids, read_array))

  # keep the highest-mean probe per gene (Affymetrix convention, cf. WGCNA collapseRows "MaxMean"),
  # mean over the retained samples; a gene whose probes are all NA keeps one all-NA row
  # for A+B, probes from both arrays compete (as on U133 Plus 2); A and B were RMA-normalised separately
  probe_mean <- rowMeans(count_matrix[, -1], na.rm = TRUE)
  probe_mean[is.nan(probe_mean)] <- -Inf
  count_matrix <- count_matrix[order(count_matrix$TargetID, -probe_mean), ]
  count_matrix <- count_matrix[!duplicated(count_matrix$TargetID), ]
  inp_mtx <- count_matrix[, -1]
  rownames(inp_mtx) <- count_matrix$TargetID

  write.csv(OSmeta, file = paste0("outputs/4_prognosis/BulkData/GSE37642_", gpl_id, "_SurvMeta.csv"))
  write.csv(inp_mtx, file = paste0("outputs/4_prognosis/BulkData/GSE37642_", gpl_id, "_NormCounts.csv"))
}

process_platform(c("GPL96", "GPL97"))
process_platform("GPL570")

rm(list = ls()); gc()
