# added Andy Zeng & EM signature
# added HSC sig
library(data.table)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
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

# LeukSig
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/LeukSigCurated.gmt")
sigHSC = readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
inpGS = rbindlist(list(inpGS, data.table(term = "HSC_SIG_98", gene =sigHSC$gene)))
inpGS$gs = "LEUKSIG"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$leuksig = inpGS

# HSPC Regulons
inpGS = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10.txt") # RERUN!! previously using regulon_target_map_2026.txt")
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

saveRDS(oupGSEA, file = "outputs/2_DE/FunctionalAnnot/oupGSEA_HSC_LeukSig_NEW.RDS")

oupGSEA = readRDS("outputs/2_DE/FunctionalAnnot/oupGSEA_HSC_LeukSig_NEW.RDS")

# Plot NES Heatmap ----
seuHSPC = readRDS("outputs/2_DE/seuHSPC_processed.rds")
coi = "HSC"
oupGSEA[, sig := fifelse(p.adjust < 0.001, "***",
                         fifelse(p.adjust < 0.01,  "**",
                                 fifelse(p.adjust < 0.05,  "*", "")))]


# cannonical pathways
sel_pathways <- oupGSEA[
  # p.adjust < 0.05  & category %in% c("hallmark","kegg","reactome", "pid", "bioplanet","biocarta","gpbp","gocc","gomf"),
  # p.adjust < 0.05  & category %in% c("leuksig"), # "cgp"
  p.adjust < 0.05  & category %in% c("leuksig"),
  .(
    n_diseases = uniqueN(disease),
    median_NES = median(NES),
    direction_consistent = (all(NES > 0) | all(NES < 0))
  ),
  by = .(ID, category)
][
  n_diseases >= 6 #& direction_consistent == TRUE
  & median_NES >0
][order(-n_diseases, -abs(median_NES))]

sel_pathways_UP <- oupGSEA[
  p.adjust < 0.05  & category %in% c("leuksig") & NES > 0,
  .(
    n_diseases = uniqueN(disease),
    median_NES = median(NES)
  ),by = .(ID, category)
][
  n_diseases >= 6 #& direction_consistent == TRUE
  & median_NES >0
][order(-n_diseases, -abs(median_NES))]

sel_pathways_DN <- oupGSEA[
  p.adjust < 0.05  & category %in% c("leuksig") & NES < 0,
  .(
    n_diseases = uniqueN(disease),
    median_NES = median(NES)
  ),by = .(ID, category)
][
  n_diseases >= 6 #& direction_consistent == TRUE
  & median_NES <0
][order(-n_diseases, -abs(median_NES))]

sel_pathways = rbindlist(list(sel_pathways_UP, sel_pathways_DN))

# Visualizations
dt = oupGSEA[sel_pathways, on = .(ID, category), nomatch = 0L]
# rename
#dt[ID == "Antigen-activated B-cell receptor generation of second messengers",
#   ID := "Antigen-activated BCR second messenger signaling"]

# # Upper Case and Underscore
# dt[, `:=`(
#   Category_norm = toupper(gsub("\\s+", "_", trimws(category))),
#   ID_norm       = toupper(gsub("\\s+", "_", trimws(ID)))
# )]
# # add Category
# dt[, ID := fifelse(
#   startsWith(ID_norm, paste0(Category_norm, "_")),
#   ID_norm,
#   paste0(Category_norm, "_", ID_norm)
# )]
# dt[, c("Category_norm", "ID_norm") := NULL]
# canonical_map = dt

nes_wide <- dcast(dt, ID ~ disease, value.var = "NES")
sig_wide <- dcast(dt, ID ~ disease, value.var = "sig")
nes_mat <- as.matrix(nes_wide[, -1])
rownames(nes_mat) <- nes_wide$ID
sig_mat <- as.matrix(sig_wide[, -1])
rownames(sig_mat) <- sig_wide$ID
sig_mat[is.na(sig_mat)] <- ""

mx <- max(abs(nes_mat), na.rm = TRUE)
col_fun <- colorRamp2(c(-mx, 0, mx), c("navy", "white", "firebrick"))
col_anno <- HeatmapAnnotation(
  Disease = colnames(nes_mat),
  col = list(Disease = seuHSPC@misc$colMolDis),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 10),
  show_legend = FALSE
)

# # Name shortening 
# rownames(nes_mat) = gsub("VAN_GALEN_MALIGNANT_HSC_PROGENITOR_VS_NORMAL_HSC_PROGENITOR_UP",
#                          "VAN_GALEN_MALIGNANT_VS_NORMAL_HSC_PROG_UP",rownames(nes_mat))
# rownames(nes_mat) = gsub("GARCIA_PRAT_LT-HSC ACTIVATED_VS_QUIESCENT_LT-HSC_DN",
#                          "GARCIA_PRAT_LT-HSC_ACTIVATED_VS_QUIESCENT_DN",rownames(nes_mat))
# rownames(nes_mat) = gsub("GARCIA_PRAT_LT-HSC_OE_MYC_VS_LT-HSC_CTRL_DN",
#                          "GARCIA_PRAT_LT-HSC_OE_MYC_VS_CTRL_DN",rownames(nes_mat))
# 
# rownames(nes_mat) = gsub("SOMERVAILLE_MLL_NEGATIVELY_CORRELATED_WITH_LSC_FREQUENCY",
#                          "SOMERVAILLE_MLL_NEG_CORR_LSC_FREQUENCY",rownames(nes_mat))
# rownames(nes_mat) = gsub("VAN_GALEN_COMBINED_TUMOR_DERIVED_GMP_SIGNATURE",
#                          "VAN_GALEN_COMBINED_TUMOR_DERIVED_GMP",rownames(nes_mat))
# rownames(nes_mat) = gsub("VAN_GALEN_COMBINED_NORMAL_DERIVED_GMP_SIGNATURE",
#                          "VAN_GALEN_COMBINED_NORMAL_DERIVED_GMP",rownames(nes_mat))
# rownames(nes_mat) = gsub("VAN_GALEN_MALIGNANT_MONOCYTE_VS_NORMAL_MONOCYTE_UP",
#                          "VAN_GALEN_MALIGNANT_VS_NORMAL_MONOCYTE_UP",rownames(nes_mat))
# rownames(nes_mat) = gsub("VAN_GALEN_MALIGNANT_MYELOID_VS_NORMAL_MYELOID_UP",
#                          "VAN_GALEN_MALIGNANT_VS_NORMAL_MYELOID_UP",rownames(nes_mat))
# order row 

ht <- Heatmap(
  nes_mat,
  name = "NES",
  col = col_fun,
  na_col = "grey95",
  cluster_columns = TRUE,
  clustering_method_columns = "ward.D2",
  cluster_rows = FALSE,          # set TRUE if you also want row clustering
  show_row_dend = FALSE,
  show_column_dend = TRUE,
  top_annotation = col_anno,
  row_names_side = "right",      # pathway names on right
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  # add space for long pathway names
  width = unit(10, "cm"),
  row_names_max_width = unit(18, "cm"),
  heatmap_legend_param = list(title = "NES"),
  cell_fun = function(j, i, x, y, w, h, fill) {
    lab <- sig_mat[i, j]
    if (!is.na(lab) && nzchar(lab)) {
      grid.text(lab, x, y, gp = gpar(fontsize = 11, col = "black"))
    }
  }
)
draw(ht)

png("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/HSC_leuksig_NEW_heatmap.png",
    width = 3600, height = 2800, res = 300)
draw(ht)#, padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()

pdf("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/HSC_leuksig_NEW_heatmap.pdf",
  width = 10,   # inches
  height = 12  # inches
)
draw(ht)
dev.off()



### plot NES for signature ----
#### Long ----
dt = oupGSEA[ID == "HSC_SIG_98"] 
dt[,leading_edge_count := lengths(strsplit(core_enrichment, "/"))]
p = ggplot(
  dt[order(NES)],
  aes(NES, reorder(disease, NES))
) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_segment(aes(x = 0, xend = NES, yend = disease),
               colour = "grey80") +
  geom_point(
    aes(size = leading_edge_count,
        fill = NES),
    shape = 21, colour = "black", stroke = .3
  ) + scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "NES"
  )+
  geom_text(
    aes(label = sprintf("%.1e", p.adjust)),
    hjust = 2, vjust = -0.5,
    size = 2.8
  )+
  scale_size(range = c(3, 10),
             name = "Leading-edge genes") +
  scale_x_continuous(
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    x = "Normalized Enrichment Score (NES)",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title.x = element_text(face = "bold"),
    legend.position = "right"
  )
p
# long
#ggsave(p,width = 5, height = 7, dpi = 600,  filename = "outputs/2_DE/FindSig/GSEA_NES_HSCsig.png",)

#### Wide ----
p <- ggplot(
  dt[order(NES)],
  aes(reorder(disease, NES), NES)
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey60"
  ) +
  geom_segment(
    aes(
      y = 0,
      yend = NES,
      xend = disease
    ),
    colour = "grey80"
  ) +
  geom_point(
    aes(
      size = leading_edge_count,
      fill = NES
    ),
    shape = 21,
    colour = "black",
    stroke = .3
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "NES"
  ) +
  geom_text(
    aes(label = sprintf("%.1e", p.adjust)),
    vjust = -2,
    size = 3.5
  ) +
  scale_size(
    range = c(3, 10),
    name = "Leading-edge genes"
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.20))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    x = NULL,
    y = "Normalized Enrichment Score (NES)"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.title.y = element_text(face = "bold",size = 12),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 12
    )
  )
p <- p +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      barwidth = unit(3, "cm"),
      barheight = unit(0.4, "cm")
    ),
    size = guide_legend(
      title.position = "top",
      nrow = 1
    )
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal"
  )
p
# wide
ggsave(p,width = 8, height = 5, dpi = 600,  filename = "outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/GSEA_NES_HSCsig.png",)
