library(data.table)
library(AnnotationDbi)
library(org.Hs.eg.db)

exprDT <- fread("inputs/Bulk_RNAseq/Ko2020/Ko2020_BC_HT12v4_GEX.txt")
samples <- c(
  "BM264","BM434","P042","P308","P513","P543","P621","P633", #CP
  "P642","P648","P657","P663","P699", #CP
  "P024","P050","P058","P068","P101","P195","P197","P238","P246","P526","P573","P670","P708", # MBC
  "P065","P076","P148","P352","P484") # LBC
sample_annot <- c(rep("CP",13), rep("MBC",13), rep("LBC",5))

colnames(exprDT) <- gsub(" CD34\\+", "", colnames(exprDT))

exprDT <- exprDT[, c("Probe ID", "Gene", "Entrez Gene ID", samples), with = FALSE]

# clinical annot ----
OSmeta <- data.frame(ID = samples, row.names = samples)
OSmeta$age <- NA
OSmeta$sex <- NA
OSmeta$race <- "Unknown"
OSmeta$treatment <- "Unknown"
OSmeta$tumor_class <- sample_annot
OSmeta$tumor_grade <- "Unknown"
OSmeta$specimen_type <- "BM CD34+"

# expression ----
# manifest symbols are outdated (e.g. C19ORF22 = R3HDM4, FAM116B = DENND6B):
# remap Entrez ID to current symbol, fall back to manifest symbol
entrez <- unique(as.character(exprDT$`Entrez Gene ID`))
entrez <- entrez[!is.na(entrez) & entrez != ""]
sym <- mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
exprDT[, TargetID := unname(sym[as.character(`Entrez Gene ID`)])]
exprDT[is.na(TargetID), TargetID := Gene]
exprDT <- exprDT[TargetID != ""]

# keep the highest-mean probe per gene 
exprDT[, probe_mean := rowMeans(.SD), .SDcols = samples]
exprDT <- exprDT[order(TargetID, -probe_mean)][!duplicated(TargetID)]
inp_mtx <- as.data.frame(exprDT[, ..samples])
rownames(inp_mtx) <- exprDT$TargetID

write.csv(OSmeta, file = "outputs/4_prognosis/BulkData/Ko2020_CML_SurvMeta.csv")
write.csv(inp_mtx, file = "outputs/4_prognosis/BulkData/Ko2020_CML_NormCounts.csv")

rm(list = ls()); gc()
