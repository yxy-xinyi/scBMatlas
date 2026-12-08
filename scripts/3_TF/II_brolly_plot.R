# 20240421 
# Calculated Moduel Score and AUCell
# Over-rep against ct
# over-rep against leuksig
# brolly 

library(Seurat)
library(data.table)
library(AUCell)
library(patchwork)
library(ggplot2)
library(clusterProfiler)
source("scripts/0_HelperFunctions.R")

seuHSPC <- readRDS("outputs/2_DE/seuHSPC_processed.rds")
seuHSPC@meta.data = seuHSPC_moduleAUCell_metadata
gene_module_map = readRDS(file = "outputs/3_TF/RegNet_May/gene_module_map.rds")
gene_sets <- split(gene_module_map$gene, gene_module_map$module)
sigHSC <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
gene_sets[["sigHSC"]] = sigHSC$gene

# Plotting Brolly Plot ----
# load input Prop & add control

inpProp = fread("outputs/2_DE/seuHSPC_prop.txt")
addCtrl = inpProp[disease == "ctrl"]
addCtrl$molgrp = "ctrl"
addCtrl$molgrp_dis5 = "ctrl"
inpProp = fread("outputs/2_DE/MolSubMap_Prop.txt")
inpProp$molgrp_dis5[which(inpProp$disease == "mbcCML")] = "mbc.CML"

inpProp_addCtrl = rbindlist(list(inpProp, addCtrl))
fwrite(inpProp_addCtrl,file = "outputs/3_TF/MolSubMap_Prop_wCtrl.txt")


for(iMod in names(gene_sets)){
  plot_brolly_grid(seuHSPC, inpProp_addCtrl, sig_name = iMod,
                   output_path  = paste0("outputs/3_TF/RegNet_May/brolly_disease_grid_", iMod, ".png"),
                   width = 16, height = 10, dpi = 300, cap_quantile = 0.95
  )
}


