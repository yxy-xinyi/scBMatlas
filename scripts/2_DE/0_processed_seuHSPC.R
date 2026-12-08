library(Seurat)
library(data.table)
library(AUCell)
set.seed(42)

seu <- readRDS("outputs/1_atlas/2B_RefNDis/seuAtlasFull.rds")
seuHSPC = subset(seu, l3_celltype %in% levels(seu$l3_celltype)[c(1:8)])
rm(seu);gc();
saveRDS(seuHSPC, file = "outputs/2_DE/seuHSPC_base.rds")

# moldis color scheme
moldis_colors <- c(
  "Prim.MDS" = "#FFAA33",   # light golden
  "Ery.MDS"  = "#FF8C00",   # darker warm orange
  "Mye.MDS"  = "#CC7000",   # deeper amber
  
  "Prim.CMML" = "#E5B9FF",  # light lilac
  "Lym.CMML"  = "#9D51EC",  # cooler purple tone
  "Ery.CMML"  = "#9C528B",  # richer magenta-pink
  "Mye.CMML"  = "#593F62",  # deep purple
  
  
  "Prim.AML" = "#FF7A99",   # lighter warm magenta
  "Lym.AML"  = "#FD3DB5",   # cool magenta "#FF5C8A"
  "Ery.AML"  = "#B11235",   # dark crimson
  "Mye.AML"  = "#E74735",   # indian red type
  "EOBM.AML" = "#AC2629",   # deepest AML shade
  
  "mbc.CML" = "#303080",   
  "Ery.CML" = "#2F80ED",
  "Lym.CML" = "#206880",   
  
  #"MM" = "#88A040",         # olive green
  "Lym.BALL" = "#58D858", # bright green
  "ctrl" = "#E8D4C0"        # very light tan
)

# All_moldis_order = c("Prim.MDS","Prim.CMML","Prim.AML", "mbc.CML", "Ery.MDS", "Ery.CMML","Ery.AML","Ery.CML", "Mye.MDS", "Mye.CMML", "Mye.AML", "EOBM.AML", 
#                      "Lym.CMML", "Lym.AML", "Lym.CML","Lym.BALLdn","ctrl")      

All_moldis_order = c("Prim.MDS","Prim.CMML","Prim.AML", "mbc.CML", "Ery.MDS", "Ery.CMML","Ery.AML","Ery.CML","EOBM.AML", "Mye.MDS", "Mye.CMML", "Mye.AML", 
                     "Lym.CMML", "Lym.AML", "Lym.CML","Lym.BALL","ctrl") 

# Add moldis ----

# Append moldis to seuHSPC
inpProp = fread("outputs/2_DE/MolSubMap_Prop.txt")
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

# rename BALL
seuHSPC$moldis = gsub("Lym.BALLdn", "Lym.BALL", seuHSPC$moldis)
seuHSPC$moldis = factor(seuHSPC$moldis, levels = All_moldis_order)

seuHSPC@misc$colMolDis = moldis_colors
seuHSPC@misc$orderMolDis = All_moldis_order
seuHSPC@misc$prop_summary = prop_summary



# Run UMAP
seuHSPC <- RunUMAP(seuHSPC, reduction = "pca", min.dist = 0.3, spread = 1.2, n.neighbors = 80, seed.use = 42, dims = 1:30)


# Add Signature Score ----
## Add Module Score ----
# Calculate Module Score for panmye, panlym and panprim
sigHSC <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
HSC_sig_com <- readRDS(file = "outputs/3_TF/RegNet_May/gene_module_map.rds")
sig_lst = c(list(HSC98 = sigHSC$gene), lapply(split(HSC_sig_com$gene, HSC_sig_com$module), unique)) 

# Calculate Module Score for selected signatures
seuHSPC = AddModuleScore(seuHSPC, features = sig_lst, name = "SIG_", assay = "RNA", seed = 42)
names(seuHSPC@meta.data)[grep("SIG_", names(seuHSPC@meta.data))] <- paste0("SIG_",names(sig_lst),"_ModuleScore")

## Add AUCell ----
# Calculate AUCell for selected signatures
library(AUCell)
cells_rankings <- AUCell_buildRankings(seuHSPC@assays$RNA$counts)
AUCell = AUCell_calcAUC(sig_lst, cells_rankings)
#saveRDS(AUCell, file = "outputs/2_DE/seuHSPC_SCENIC_regulon_AUCell.rds")

for(i in names(sig_lst)){
  seuHSPC[[paste0("SIG_",i,"_AUCell")]]= AUCell@assays@data$AUC[i,]
}

# Add Regulon Score ----
regMap = fread(file = "outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10.txt")
regMap_filtered = regMap[, .SD[uniqueN(targets) >= 10], by = TF] # only calculate for regulons with more than 10 target genes
regMap_lst = regMap_filtered[, list(targets = unique(targets)), by = TF]
regMap_lst <- split(regMap_lst$targets, regMap_lst$TF)

# Calculate Module Score for all regulons
print("Calculating Module Score...")
seuHSPC = AddModuleScore(seuHSPC, features = regMap_lst, name = "REGULON_", assay = "RNA", seed = 42)
names(seuHSPC@meta.data)[grep("REGULON_", names(seuHSPC@meta.data))] <- paste0("REGULON_", names(regMap_lst),"_ModuleScore")

# Calculate AUCell for all regulons
print("Calculating AUCell...")
# cells_rankings <- AUCell_buildRankings(seuHSPC@assays$RNA$counts)
AUCell = AUCell_calcAUC(regMap_lst, cells_rankings)
#saveRDS(AUCell, file = "outputs/2_DE/seuHSPC_SCENIC_regulon_AUCell.rds")

for(i in names(regMap_lst)){
  seuHSPC[[paste0("REGULON_",i,"_AUCell")]]= AUCell@assays@data$AUC[i,]
}

# add sex and age 

saveRDS(seuHSPC@meta.data, "outputs/2_DE/seuHSPC_selected_sig_metadata.rds")

saveRDS(seuHSPC, file = "outputs/2_DE/seuHSPC_processed.rds")
