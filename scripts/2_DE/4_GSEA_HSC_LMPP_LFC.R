library(data.table)
library(ggplot2)
library(Seurat)
library(clusterProfiler)
library(msigdbr)

ct_de_res = fread("outputs/2_DE/ct_moldis_DE.txt")
ct_de_res[, lineage := tstrsplit(disease, "\\.", keep = 1)]
# Group mbc into Prim lineage
ct_de_res$lineage[which(ct_de_res$lineage == "mbc")] = "Prim"


# input all gene sets
# Input GSEA gene sets ----
# looping through all the gene sets
inpGS_lst = list() # each inpGS is a data.table in the list

# Hallmark 
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Hallmark_h.all.v2024.1.Hs.symbols.gmt")
inpGS$gs = "HALLMARK"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$hallmark = inpGS

# KEGG 
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/KEGG_MEDICUS_c2.cp.kegg_medicus.v2024.1.Hs.symbols.gmt")
inpGS$gs = "KEGG"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$kegg = inpGS

# TFT
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/TFT_c3.tft.gtrd.v2024.1.Hs.symbols.gmt")
inpGS$gs = "TFT"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$tft = inpGS

# Oncogenic
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Oncogenic_c6.all.v2024.1.Hs.symbols.gmt")
inpGS$gs = "ONCOGENIC"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$oncogenic = inpGS

# PID
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Pid_gene_set_library_crisp.gmt")
inpGS$gs = "PID"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$pid = inpGS

# GOBP
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/GO_Biological_Process_2025_enrichr.txt")
inpGS$gs = "GOBP"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$gobp = inpGS

# GOCC
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/GO_Cellular_Component_2025_enrichr.txt")
inpGS$gs = "GOCC"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$gocc = inpGS

# GOMF
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/GO_Molecular_Function_2025_enrichr.txt")
inpGS$gs = "GOMF"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$gomf = inpGS

# Reactome
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Reactome_Pathways_2024_enrichr.txt")
inpGS$gs = "REACTOME"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$reactome = inpGS

# CGP
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/CGP_c2.cgp.v2024.1.Hs.symbols.gmt")
inpGS$gs = "CGP"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$cgp = inpGS

# BioPlanet
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/BioPlanet_2019_enrichr.txt")
inpGS$gs = "BIOPLANET"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$bioplanet = inpGS

# BioCarta
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/BioCarta_2016_enrichr.txt")
inpGS$gs = "BIOCARTA"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$biocarta = inpGS

# LeukSig
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/LeukSigCurated.gmt")
inpGS$gs = "LEUKSIG"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$leuksig = inpGS

# Lineage markers 
inpGS = fread("inputs/GSEA/long_format/geneset_refatlas_linmarker.txt")
inpGS$gs_name = paste0("LINEAGE_",inpGS$gs_name)
inpGS$gs = "LINEAGE"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$lineage = inpGS

# cell type markers 
inpGS = fread("inputs/GSEA/long_format/geneset_refatlas_ctmarker.txt")
inpGS$gs_name = paste0("CELLTYPE_",inpGS$gs_name)
inpGS$gs = "CELLTYPE"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$celltype = inpGS

# HSPC Regulons
inpGS = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_2026.txt")
inpGS$TF = paste0("Regulon_",inpGS$TF)
## remove regulons with less than 10 targets
inpGS$gs = "REGULON"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$regulon = inpGS


# Extract LFC of HSC
oupDEct = ct_de_res[celltype == "HSC"]

# LFC rank gene list ----
ggData <- dcast.data.table(oupDEct, gene ~ disease, value.var = "log2FoldChange")
oupGSEA = data.table()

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

saveRDS(oupGSEA, file = "outputs/2_DE/FunctionalAnnot/oupGSEA_HSC_LFC.RDS")

# Extract LFC of HSC
oupDEct = ct_de_res[celltype == "LMPP"]

# LFC rank gene list ----
ggData <- dcast.data.table(oupDEct, gene ~ disease, value.var = "log2FoldChange")
oupGSEA = data.table()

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

saveRDS(oupGSEA, file = "outputs/2_DE/FunctionalAnnot/oupGSEA_LMPP_LFC.RDS")
