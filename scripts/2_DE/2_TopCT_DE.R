library(Seurat)
library(data.table)
library(DESeq2)

seuHSPC <- readRDS("outputs/3_TF/SCENIC_outputs/seuHSPC_base.rds")
inpProp <- fread("outputs/2_DE/MolSubMap_Prop.txt")

# Process MBC for inpProp - make it its own group
inpProp$molgrp_dis5[which(inpProp$disease == "mbcCML")] = "mbc.CML"
prop_summary <- inpProp[, .(
  mean_prop = mean(raw_prop)   # equal sample weighting
), by = .(molgrp_dis5, celltype)]
prop_summary <- prop_summary[
  order(molgrp_dis5, -mean_prop)
]
prop_summary[, rank := seq_len(.N), by = molgrp_dis5]

# add moldis into metadata
tmp = unique(inpProp[,.(sample, molgrp_dis5)])
molgrp_dis5_map <- tmp$molgrp_dis5
names(molgrp_dis5_map) <- tmp$sample
seuHSPC$moldis = seuHSPC$disease
seuHSPC$moldis[which(seuHSPC$orig.ident %in% names(molgrp_dis5_map))] = molgrp_dis5_map[seuHSPC$orig.ident[which(seuHSPC$orig.ident %in% names(molgrp_dis5_map))]]


# singleton 
singleton_sample = "Lasry23-pedAML-F13-AML055" # remove highly EOBM sample
seuHSPC = subset(seuHSPC, orig.ident != singleton_sample)
singleton_grp = c("Ery.CMML","Ery.MDS","Mye.CMML")
# Note singleton Prim-CML is MBC, it will be merges back with the other MBC and follow that naming instead of cell prop lineage
molDisOfInterest = c("Ery.AML","Ery.CML","Lym.AML","Lym.BALLdn","Lym.CML","Lym.CMML",
                     "Mye.AML","Mye.MDS","Prim.AML","Prim.CMML","Prim.MDS","mbc.CML")

# Run the damn DE ----
full_deseq_res = NULL
for(iCelltype in unique(seuHSPC$l3_celltype)){
  seuSubCT = subset(seuHSPC, l3_celltype == iCelltype)
  
  for(iDisease in molDisOfInterest){
    print(paste("Processing:",iCelltype, iDisease))
    seuSub = subset(seuSubCT, moldis %in% c("ctrl",iDisease))
    
    # Apply Filtering
    # keep patients with more than 5 cells
    keep_samples <- names(table(seuSub$orig.ident)[table(seuSub$orig.ident)>=5])
    seuSub = subset(seuSub, subset = orig.ident %in% keep_samples)
    
    # keep track of how many samples are left after the filtering 
    # No. of control samples left 
    nCtrl = uniqueN(seuSub$orig.ident[which(seuSub$moldis == "ctrl")])
    # No. of diseased samples left
    nDis = uniqueN(seuSub$orig.ident[which(seuSub$moldis == iDisease)])
    
    if(nDis < 2){
      print(paste("No enough samples for",iCelltype, iDisease))
      next
    }
    
    if (!is.null(seuSub@assays[["prediction.score.l3_celltype"]]))
      seuSub@assays[["prediction.score.l3_celltype"]] = NULL
    
    # Aggregating the counts 
    inpCounts <- AggregateExpression(seuSub, return.seurat = F, group.by = c("orig.ident","moldis"))
    inpCounts <- inpCounts$RNA
    inpCounts <- round(inpCounts)
    
    # Keep genes in at least 3 samples in each group with >1 count (for those disease group with 3 samples)
    inpCounts_ctrl <- inpCounts[,grep("ctrl", colnames(inpCounts))]
    inpCounts_dis <- inpCounts[,grep(iDisease, colnames(inpCounts))]
    
    ctrl_gene <- rownames(inpCounts_ctrl[apply(inpCounts_ctrl, 1, function(row) sum(row >=1) >= min(3, nCtrl)),])
    dis_gene <- rownames(inpCounts_dis[apply(inpCounts_dis, 1, function(row) sum(row >=1) >= min(3, nDis)),])
    
    keep_genes <- union(ctrl_gene, dis_gene)
    inpCounts <- inpCounts[keep_genes,]
    
    inpColData = data.frame(row.names = colnames(inpCounts), 
                            disease = as.character(tstrsplit(colnames(inpCounts),"_")[[2]]))
    
    dds <- DESeqDataSetFromMatrix(countData = inpCounts,
                                  colData = inpColData,
                                  design = ~ disease) # + age_group + sex)
    
    dds <- DESeq(dds)
    # save dds
    saveRDS(dds, file = paste0("outputs/2_DE/DE_dds/",iDisease,".rds"))
    dds_res = results(dds, contrast = c("disease",iDisease, "ctrl")) 
    deseq_res = data.table(gene = rownames(dds_res), celltype = iCelltype,
                           disease = iDisease,data.frame(dds_res),
                           topct_rank = prop_summary[celltype == iCelltype][molgrp_dis5 == iDisease]$rank)
    
    if(is.null(full_deseq_res)){
      full_deseq_res = deseq_res
    }else{
      full_deseq_res = rbindlist(list(full_deseq_res,deseq_res))
    }
  }
  
}
fwrite(full_deseq_res, file = "outputs/2_DE/ct_moldis_DE.txt")

# Investigate Shared DE ----
full_deseq_res = fread("outputs/2_DE/ct_moldis_DE.txt")

full_deseq_res$molgrp = tstrsplit(full_deseq_res$disease, "\\.")[[1]]
keep_pairs <- top3_pergrp[, .(disease  = molgrp_dis5, celltype = celltype_1)] # No MBC here yet
keep_pairs <- top3_pergrp[, .(disease  = molgrp_dis5, celltype = celltype_2)] # No MBC here yet
de_top1_sig <- full_deseq_res[keep_pairs, on = .(disease, celltype)][padj < 0.05][log2FoldChange>0.5]

# genes occurring > 7 times
genes_keep <- de_top1_sig[, .N, by = gene][N > 6, gene]; length(genes_keep)

# filter table
de_top1_sig_gt7 <- de_top1_sig[gene %in% genes_keep]