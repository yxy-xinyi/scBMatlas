rm(list=ls())
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(Seurat)
library(clusterProfiler)
library(msigdbr)

inpGS_lst = list() # each inpGS is a data.table in the list

# LeukSig
inpGS = read.gmt("inputs/GSEA/gmt_format/Epigenetics_Chromatin_Remodelling_MSigDB_v7_5_1_Gene_Sets_300124.gmt")
inpGS$gs = "EPIMSIG"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$epiMSig = inpGS

inpGS = fread("inputs/GSEA/long_format/geneset_epigenetic.txt")
inpGS$gs = "EPIGENETICS"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$epigenetics = inpGS

# Extract LFC of HSC
oupDEct = ct_de_res[celltype == "HSC"]

# LFC rank gene list ----
ggData <- dcast.data.table(oupDEct, gene ~ disease, value.var = "log2FoldChange")
oupGSEA = data.table()

set.seed(42)
for(idis in colnames(ggData)[-1]){ # run through all disease with the top cell type DE LFC rank
  print(paste0("Currently processing disease: ", idis))
  inpLFC <- ggData[[idis]]
  names(inpLFC) <- ggData$gene
  ranked_gene_list = sort(inpLFC, decreasing = T)
  
  for(j in names(inpGS_lst)){
    print(paste0("Currently running GSEA for: ", j))
    tmpGS = inpGS_lst[[j]]
    
    tmpGSEA = GSEA(ranked_gene_list[1:round(0.9*length(ranked_gene_list))], TERM2GENE = tmpGS, 
                   eps = 1e-100, # lower bound of p-value, default = 1e-10
                   nPermSimple = 1e5, # increased cuz negative tail skew is still bad after correcting for ctrl genes # 100000 for 6
                   minGSSize = 10,
                   seed = 42, pvalueCutoff = 1.0)
    
    tmpGSEA = data.table(tmpGSEA@result)[order(-NES)]
    tmpGSEA = data.table(disease = idis, category = j, tmpGSEA)
    oupGSEA = rbindlist(list(oupGSEA, tmpGSEA))
  }
}
oupGSEA$ID <- factor(oupGSEA$ID, levels = rev(oupGSEA[, .(
  sumNES = sum(NES)), by = "ID"][order(-sumNES)]$ID))

saveRDS(oupGSEA, file = "outputs/2_DE/FunctionalAnnot/oupGSEA_HSC_epigenetics.RDS")