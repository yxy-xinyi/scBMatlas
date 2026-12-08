rm(list = ls())
library(data.table)
library(Matrix)
library(ggplot2)
library(patchwork)
library(grid)
library(gridExtra)
library(RColorBrewer)
library(Seurat)
library(clustree)
library(pheatmap)
library(clusterProfiler)

source("scripts/helper.R")
# load protein coding genes
codingPath = "inputs/ensembl108hg_geneInfo.txt"
coding_map <- fread(codingPath)
protein_coding <- coding_map[biotype == "protein_coding"]$geneName

loopTable <- fread("inputs/QC.csv",header = TRUE)


# for (iStudy in c("Jung22","Ferrall22","Ainciburu23","Krishnan23","Lasry23","Luecken21a","Luecken21b","Oetjen18","Hay18")){
# for (iStudy in c("Jung22","Ferrall22","Ainciburu23","Krishnan23","Lasry23","Penter23")){ 
for (iStudy in loopTable$Study){
  print(iStudy)
  # Input dataset ----
  # read input UMIs
  inpUMIs <- Read10X_h5(loopTable[Study == iStudy, umiFile])
  print(paste("nGene_h5:",dim(inpUMIs)[1]))
  print(paste("nCell_h5:",dim(inpUMIs)[2]))
  # QC ----
  QCvals <- loopTable[Study == iStudy, c(umi_lowlim, umi_uplim, gene_dip, gene_upp, mt_perc)]
  
  oupQCcell <- checkQC(inpUMIs, QCvals = QCvals)
  
  plotpath <- "outputs/0_preproc/0_QC/images"
  plotQC(oupQCcell, QCvals = QCvals, plotpath = plotpath, StudyName = iStudy, colLib = NULL)
  
  inpUMIs <- applyQC(inpUMIs, oupQCcell, QCvals = QCvals)
  print(paste("nGene_h5:",dim(inpUMIs)[1]))
  print(paste("nCell_h5:",dim(inpUMIs)[2]))

  # Extract coding genes only
  inpUMIs_coding<- inpUMIs[rownames(inpUMIs) %in% protein_coding,]

  # Seurat Pre-processing ----
  seu <- CreateSeuratObject(inpUMIs_coding, project = iStudy)
  print(paste(iStudy, dim(seu)))
  colnames(seu@meta.data)
  seu$pctMT <- 100 * colSums(inpUMIs[grep("^MT-",rownames(inpUMIs)),])
  seu$pctMT <- seu$pctMT / seu$nCount_RNA

  # Extract coding and non coding genes
  noncoding_counts <- inpUMIs[!rownames(inpUMIs) %in% protein_coding,]
  nc_RNA <- CreateAssayObject(noncoding_counts)
  seu[["ncRNA"]] <- nc_RNA
  
  saveRDS(seu, file = paste0("outputs/0_preproc/0_QC/",iStudy,"_seu.rds"))
  
}

