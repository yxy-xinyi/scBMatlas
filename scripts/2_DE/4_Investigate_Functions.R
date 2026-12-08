library(circlize)
library(ComplexHeatmap)
library(data.table)

seuHSPC = readRDS("outputs/2_DE/seuHSPC_processed.rds")
# Investigating pathways in HSC across diseases
coi = "LMPP"
oupGSEA = readRDS(paste0("outputs/2_DE/FunctionalAnnot/oupGSEA_",coi,"_LFC.RDS"))
oupGSEA[, sig := fifelse(p.adjust < 0.001, "***",
                    fifelse(p.adjust < 0.01,  "**",
                            fifelse(p.adjust < 0.05,  "*", "")))]

# cannonical pathways
sel_pathways <- oupGSEA[
  #p.adjust < 0.05  & category %in% c("hallmark","kegg","reactome", "pid", "bioplanet","biocarta","gpbp","gocc","gomf"),
  #p.adjust < 0.05  & category %in% c("cpg","leuksig"),
  #p.adjust < 0.05  & category %in% c("regulon"),
  p.adjust < 0.05  & category %in% c("celltype","lineage"),
  
  .(
    n_diseases = uniqueN(disease),
    median_NES = median(NES),
    direction_consistent = (all(NES > 0) | all(NES < 0))
  ),
  by = .(ID, Description, category)
][
  n_diseases >= 6 & direction_consistent == TRUE
  & median_NES >0
][order(-n_diseases, -abs(median_NES))]


# Visualizations
dt = oupGSEA[sel_pathways, on = .(ID, category), nomatch = 0L]

#### ggplotver ----
# #dt <- oupGSEA[category == "hallmark"]
# setorder(dt, `disease`, -NES)
# dt[, Pathway := factor(Description, levels = rev(unique(Description)))]
# dt[, Disease := factor(disease, levels = seuHSPC@misc$orderMolDis)]
# p <- ggplot(dt, aes(x = Disease, y = Pathway, fill = NES)) +
#   geom_tile(color = "grey85", linewidth = 0.3) +
#   geom_text(aes(label = sig), size = 4, hjust = 0.5, vjust = 0.75,na.rm = TRUE) +
#   scale_fill_gradient2(
#     low = "#4575B4", mid = "#F7F7F7", high = "#D73027",
#     midpoint = 0, name = "NES"
#   ) +
#   labs(x = NULL, y = NULL) +
#   theme_minimal(base_size = 12) +
#   theme(
#     panel.grid = element_blank(),
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     axis.text.y = element_text(hjust = 1),
#     # key bits: keep y labels fully visible + add right margin
#     plot.margin = margin(t = 10, r = 10, b = 10, l = 10),
#     # and don't clip outside the panel
#     plot.clip = "off"
#   ) +
#   coord_cartesian(clip = "off")
# 
# p

### Complex Heatmap----
# dt <- oupGSEA[category == "reactome"]
# dt <- oupGSEA[category == "hallmark"]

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
  annotation_name_gp = gpar(fontsize = 10)
)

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

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_hallmark_heatmap.png"),
    width = 3200, height = 4200, res = 300)

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_ge7_heatmap.png"),
    width = 4200, height = 3200, res = 300)

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_leuksig_heatmap.png"),
    width = dim(sel_pathways)[1]*200, height = dim(sel_pathways)[1]*150, res = 300)

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_regulon_heatmap.png"),
    width = dim(sel_pathways)[1]*200, height = dim(sel_pathways)[1]*150, res = 300)

draw(ht, padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()




nes_mat <- dcast(
  oupGSEA[category == "hallmark"],
  ID + Description ~ disease,
  value.var = "NES",
  fill = 0
)
# Heatmap
mat <- as.matrix(nes_mat[, -c("ID", "Description")])
rownames(mat) <- nes_mat$Description

Heatmap(
  mat,
  name = "NES",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_method_columns = "ward.D2",
  show_row_names = TRUE
)













# del me ----
oupGSEA = readRDS("outputs/2_DE/FunctionalAnnot/oupGSEA_topCT_LFC.RDS")
pan_mye_dis = c("Prim.AML","mbc.CML","Prim.CMML","Prim.MDS", "Mye.AML",  "Mye.MDS","Mye.CMML","EOBM.AML","Ery.MDS","Ery.CMML","Ery.AML","Ery.CML") # singleton added
panmye = c("Ery.AML", "Ery.CML", "Mye.AML", "Mye.MDS", "Prim.AML", "Prim.CMML", "Prim.MDS", "mbc.CML")   
panlym = c("Lym.AML", "Lym.BALLdn", "Lym.CML", "Lym.CMML")
tmp = oupGSEA[p.adjust < 0.05][NES >0][disease %in% pan_mye_dis]
pw_of_interest = tmp[,.N, by = ID][N>=5]$ID

# Investigate GSEA results 
pm_pathways <- oupGSEA[
  p.adjust < 0.1 & disease %in% panmye & category %in% c("hallmark","kegg","reactome", "pid", "bioplanet","biocarta","gpbp","gocc","gomf"),
  .(
    n_diseases = uniqueN(disease),
    median_NES = median(NES),
    direction_consistent = (all(NES > 0) | all(NES < 0))
  ),
  by = .(ID, Description, category)
][
  n_diseases >= 4 & direction_consistent == TRUE
  & median_NES >0
][order(-n_diseases, -abs(median_NES))]

pm_pathways

pm_leuk_pathways <- oupGSEA[
  p.adjust < 0.05 & disease %in% panmye & category == "leuksig",
  .(
    n_diseases = uniqueN(disease),
    median_NES = median(NES),
    direction_consistent = (all(NES > 0) | all(NES < 0))
  ),
  by = .(ID, Description, category)
][
  n_diseases >= 4 & direction_consistent == TRUE
  & median_NES >0
][order(-n_diseases, -abs(median_NES))]

pm_leuk_pathways

# Visualizations
nes_mat <- dcast(
  oupGSEA[Description %in% pm_pathways$Description],
  ID + Description ~ disease,
  value.var = "NES",
  fill = 0
)
## 1. Heatmap
library(ComplexHeatmap)

mat <- as.matrix(nes_mat[, -c("ID", "Description")])
rownames(mat) <- nes_mat$Description

Heatmap(
  mat,
  name = "NES",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE
)





















oupEnricher = fread("outputs/2_DE/FunctionalAnnot/oupEnricher.txt")
oupEnricher[inpSig == "panmye"][p.adjust < 0.05][Count >=10]$Description

pw_of_interest = oupEnricher[inpSig == "panmye"][p.adjust < 0.05][Count >=10]$Description









# Building Network Graph ----
inpGS_dt = rbindlist(inpGS_lst)
jaccard <- function(a, b) {
  intersection = length(intersect(a, b))
  union = length(a) + length(b) - intersection
  return (intersection/union)
}
overlap_coeff <- function(a, b) {
  intersection = length(intersect(a, b))
  minAB =min(length(a), length(b))
  return (intersection/minAB)
}
# Generate adjacency matrix 
#jaccard_adjm = adjmatrix
#overlap_coeff_adjm = = adjmatrix

adjmatrix = matrix(nrow = length(pw_of_interest), ncol = length(pw_of_interest))
for(i in 1:(length(pw_of_interest)-1)){
  print(i)
  genes1 = inpGS_dt[gs_name == pw_of_interest[i]]$gene_symbol
  for(j in (i+1):length(pw_of_interest)){
    genes2 = inpGS_dt[gs_name == pw_of_interest[j]]$gene_symbol
    adjmatrix[i,j] = jaccard(genes1,genes2)
    adjmatrix[j,i] = adjmatrix[i,j]
  }
}
colnames(adjmatrix) = pw_of_interest; rownames(adjmatrix) = pw_of_interest

# Load to igraph 
require(igraph)
require(ggraph)
inpGraph = graph_from_adjacency_matrix(adjmatrix, weighted=TRUE, mode="undirected", diag = F)
w <- E(inpGraph)$weight
to_drop <- which(!is.na(w) & w <= 0.03)
inpGraph <- delete_edges(inpGraph, to_drop)


#inpGraph <- delete_vertices(inpGraph, V(inpGraph)[degree(inpGraph, mode = "all") == 0])
set.seed(1234); ggGraph <- create_layout(inpGraph, layout = "fr")
p = ggraph(ggGraph) + 
  geom_edge_link(aes(width = weight, edge_alpha = weight), edge_colour = "darkgrey") + 
  geom_node_point(color = "steelblue", size = 5) + 
  geom_node_text(aes(label = name), vjust = 1.8, color = "darkred", size = 2,check_overlap = F) + #check_overlap = TRUE
  scale_x_continuous(expand = expansion(mult = 0.2)) +  # 5% padding on both sides
  scale_y_continuous(expand = expansion(mult = 0.1))  +
  theme_graph(base_size = 10) +
  #ggtitle("Network of Enriched Pathways in Pan-Mye Analysis") +
  scale_edge_width(range = c(1, 5)) 
p

ggsave(p, height = 8, width = 10, file = "outputs/2_DE/selected_network_fr.png")


# test plot regulon ----
## regulons of interest
regulons <- c("Regulon_IRF7", "Regulon_ATF3", "Regulon_STAT5A", "Regulon_STAT6","Regulon_STAT2",
              "Regulon_GATA1","Regulon_GATA2","Regulon_SPI1","Regulon_KLF6", "Regulon_ELF4")

## build long df: one row per (gene, regulon) intersection
reg_long <- do.call(
  rbind,
  lapply(regulons, function(rg) {
    hits <- intersect(subset(inpGS, gs_name == rg)$gene, pm153)
    if (length(hits) == 0) return(NULL)
    data.frame(
      gene    = hits,
      regulon = gsub("^Regulon_", "", rg),
      stringsAsFactors = FALSE
    )
  })
)

## optionally include "None" genes (genes in pm153 with no regulon)
none_genes <- setdiff(pm153, reg_long$gene)
if (length(none_genes) > 0) {
  reg_long <- rbind(
    reg_long,
    data.frame(gene = none_genes, regulon = "None")
  )
}

## keep gene order on y-axis
reg_long$gene <- factor(reg_long$gene, levels = pm153)

library(ggplot2)

ggplot(reg_long, aes(x = regulon, y = gene)) +
  geom_point(color = "steelblue", size = 3) +
  facet_wrap(~ regulon, nrow = 1, scales = "free_x") +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_blank()
  ) +
  labs(title = "pm153 genes separated by regulon")
