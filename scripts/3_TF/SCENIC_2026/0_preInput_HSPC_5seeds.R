rm(list = ls())
library(data.table)
library(stringr)
library(Matrix)
library(Seurat)
library(reticulate)
# DE
library(DESeq2)

# input the seurat object ----

source("scripts/helper_plot.R")

output_dir = "outputs/3_TF/SCENIC_outputs/5runs/"
if(!dir.exists(output_dir)){dir.create(output_dir)} # Folder to store outputs


# input the seurat object ----
seu <- readRDS("outputs/1_atlas/2B_RefNDis/seuMerge_DN.rds")

#cont. here
### Remove samples that do not have clinical annotations 
noClinAnnot = c("Krishnan23-mbcCML-F39-P763",# fake mbc, blast sue to non-compliance 
                # Lasry samples without clinical annotation from the paper
                "Lasry23-AML-M67-AML0102","Lasry23-AML-M42-AML0134","Lasry23-AML-F78-AML1133","Lasry23-AML-F74-AML2975",
                # Lasry control sample with odd GEX in logNorm expression matrix
                "Lasry23-ctrl-M51-Control0182"
                # Lasry problematic ped samples
                #"Lasry23-pedAML-F17-AML005","Lasry23-pedAML-F13-AML055","Lasry23-pedAML-M3-AML048",
                #"Lasry23-pedAML-F1-AML012","Lasry23-pedAML-M10-PAUMTZ","Lasry23-pedAML-F6-PAXMIJ"
) 


seu = subset(seu, orig.ident %in% noClinAnnot, invert = T)

# One Lasry sample with weird naming due to some unknown reason
seu$orig.ident[which(seu$orig.ident == "Lasry23-pedAML-M-AML073")] = "Lasry23-pedAML-MNA-AML073"
# Lasry23-pedAML-M-AML073 to Lasry23-pedAML-MNA-AML073

# save the seu object with weird metadata corrected and bad samples removed
seuHSPC = subset(seu, l3_celltype %in% levels(seu$l3_celltype)[c(1:8)])

saveRDS(seuHSPC, file = "outputs/3_TF/SCENIC_outputs/seuHSPC_base.rds")

# For HSPC ----
seuHSPC_og = subset(seuHSPC, disease != "MM")

sort(table(seuHSPC_og$l3_celltype))
seuHSPC_og$l3_celltype = as.character(seuHSPC_og$l3_celltype)
seuHSPC_og$l3_celltype = factor(seuHSPC_og$l3_celltype, 
                                levels = c("HSC","LMPP","CMP","CLP","ProB","MEP","EOBM","GMP"))

## Downsampling ----
tmp = table(seuHSPC_og$orig.ident, seuHSPC_og$l3_celltype)
options(max.print=1e4)
mean(tmp) #197
median(tmp) #26
quantile(tmp, 0.9) #429
quantile(tmp, 0.95) #970
# estimate number of cells after downsampling
SELECTED_CUTOFF = 100
est_tmp <- apply(tmp, c(1, 2), function(x) ifelse(x >= SELECTED_CUTOFF, SELECTED_CUTOFF, x))
sum(est_tmp) #60426
# make tmp into a long table for easy manipulation 
tmp_dt = data.table(tmp)
colnames(tmp_dt) = c("orig.ident", "celltype", "count")
metadata = seuHSPC_og@meta.data
# obtain cell ids to keep (sample with cell type less than cutoff)
keep_dt = tmp_dt[count <= SELECTED_CUTOFF]
keep_id = apply(keep_dt, 1, function(row) {
  rownames(metadata[metadata$l3_celltype == row[2] & metadata$orig.ident == row[1], ])
})
keep_id = unlist(keep_id)
# obtain cell ids to downsample (sample with cell type more than cutoff)
downsamp_dt = tmp_dt[count > SELECTED_CUTOFF]


for (iseed in c(13,17,19,23,29)){
  print(paste("Current Seed =", iseed))
  set.seed(iseed)
  downsamp_id = c()
  for(i in 1:nrow(downsamp_dt)){
    these_id = rownames(metadata[metadata$l3_celltype == downsamp_dt[i,celltype] & metadata$orig.ident == downsamp_dt[i,orig.ident], ])
    samp = sample(these_id, size = SELECTED_CUTOFF, replace = FALSE)
    downsamp_id = c(downsamp_id, samp)
  }
  ds_ids = c(keep_id, downsamp_id)
  seuHSPC <- seuHSPC_og[,ds_ids]
  saveRDS(ds_ids, file = paste0(output_dir,"Downsampled_seuHSPCid_seed",iseed,".rds"))
  
  # Perform some gene QC  
  oupHSPC = GetAssayData(object = seuHSPC, layer = "data")
  oupHSPC = oupHSPC[rowSums(oupHSPC > 0) >= 20, ] # removing 2659 genes, 15831 left
  # output expression matrix 
  oupHSPC = t(as.matrix(oupHSPC))
  write.csv(oupHSPC, file = paste0(output_dir, "oupHSPC_downsamp_seed",iseed,".csv"), row.names = TRUE)
  
  # Prepare metadata for RSS calculation
  oupHSPCmeta <- seuHSPC@meta.data[, "l3_celltype", drop = FALSE]
  write.csv(oupHSPCmeta, file = paste0(output_dir,"oupHSPCmeta_downsamp_seed",iseed,".csv"))
}



for (iseed in c(11,31,37,41,43)){
  print(paste("Current Seed =", iseed))
  set.seed(iseed)
  downsamp_id = c()
  for(i in 1:nrow(downsamp_dt)){
    these_id = rownames(metadata[metadata$l3_celltype == downsamp_dt[i,celltype] & metadata$orig.ident == downsamp_dt[i,orig.ident], ])
    samp = sample(these_id, size = SELECTED_CUTOFF, replace = FALSE)
    downsamp_id = c(downsamp_id, samp)
  }
  ds_ids = c(keep_id, downsamp_id)
  seuHSPC <- seuHSPC_og[,ds_ids]
  saveRDS(ds_ids, file = paste0(output_dir,"Downsampled_seuHSPCid_seed",iseed,".rds"))
  
  # Perform some gene QC  
  oupHSPC = GetAssayData(object = seuHSPC, layer = "data")
  oupHSPC = oupHSPC[rowSums(oupHSPC > 0) >= 20, ] # removing 2659 genes, 15831 left
  # output expression matrix 
  oupHSPC = t(as.matrix(oupHSPC))
  write.csv(oupHSPC, file = paste0(output_dir, "oupHSPC_downsamp_seed",iseed,".csv"), row.names = TRUE)
  
  # Prepare metadata for RSS calculation
  oupHSPCmeta <- seuHSPC@meta.data[, "l3_celltype", drop = FALSE]
  write.csv(oupHSPCmeta, file = paste0(output_dir,"oupHSPCmeta_downsamp_seed",iseed,".csv"))
}


