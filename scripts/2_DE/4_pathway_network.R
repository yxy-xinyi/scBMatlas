# Version as of 20260115
# Select top pathways from GSEA, plot NES on heatmap
# 


library(circlize)
library(ComplexHeatmap)
library(data.table)

seuHSPC = readRDS("outputs/2_DE/seuHSPC_processed_SCENIC8outof10")
# Investigating pathways in HSC across diseases
coi = "HSC"
oupGSEA = readRDS(paste0("outputs/2_DE/FunctionalAnnot/oupGSEA_",coi,"_LFC.RDS"))
oupGSEA[, sig := fifelse(p.adjust < 0.001, "***",
                         fifelse(p.adjust < 0.01,  "**",
                                 fifelse(p.adjust < 0.05,  "*", "")))]



# Plot NES Heatmap ----
# cannonical pathways
sel_pathways <- oupGSEA[
  # p.adjust < 0.05  & category %in% c("hallmark","kegg","reactome", "pid", "bioplanet","biocarta","gpbp","gocc","gomf"),
  # p.adjust < 0.05  & category %in% c("leuksig"), # "cgp"
  p.adjust < 0.05  & category %in% c("hallmark","kegg","reactome", "pid", "bioplanet","biocarta","gpbp","gocc","gomf","leuksig"),
  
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
dt[ID == "Immune system signaling by interferons, interleukins, prolactin, and growth hormones",
   ID := "signaling by IFN IL PRL and GH"]
dt[ID == "Antigen-activated B-cell receptor generation of second messengers",
   ID := "Antigen-activated BCR second messenger signaling"]

# Upper Case and Underscore
dt[, `:=`(
  Category_norm = toupper(gsub("\\s+", "_", trimws(category))),
  ID_norm       = toupper(gsub("\\s+", "_", trimws(ID)))
)]
# add Category
dt[, ID := fifelse(
  startsWith(ID_norm, paste0(Category_norm, "_")),
  ID_norm,
  paste0(Category_norm, "_", ID_norm)
)]
dt[, c("Category_norm", "ID_norm") := NULL]
canonical_map = dt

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

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_ge7_leuksig_heatmap.png"),
    width = 3600, height = 2800, res = 300)

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_ge7_canno_heatmap.png"),
    width = 3600, height = 2800, res = 300)

png(paste0("outputs/2_DE/FunctionalAnnot/PathwayHeatmaps/",coi,"_ge7_canno_leuksig_heatmap.png"),
    width = 3600, height = 3800, res = 300)

draw(ht, padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()



# Plot Network ----
## take full pathway ----
# inpGS_dt = rbindlist(inpGS_lst)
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
sel_pathways <- oupGSEA[
  p.adjust < 0.05  & category %in% c("hallmark","kegg","reactome", "pid", "bioplanet","biocarta","gpbp","gocc","gomf","leuksig"),
  #p.adjust < 0.05  & category %in% c("cpg"),
  #p.adjust < 0.05  & category %in% c("regulon"),
  #p.adjust < 0.05  & category %in% c("celltype","lineage"),
  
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

pw_of_interest = sel_pathways$ID


## Take leading edge ----
adjmatrix = matrix(nrow = length(pw_of_interest), ncol = length(pw_of_interest))
for(i in 1:(length(pw_of_interest)-1)){
  print(i)
  genes1 = unique(unlist(strsplit(
    oupGSEA[ID == pw_of_interest[i], core_enrichment],
    split = "/"
  ))) 
    #inpGS_dt[gs_name == pw_of_interest[i]]$gene_symbol
  for(j in (i+1):length(pw_of_interest)){
    genes2 = unique(unlist(strsplit(
      oupGSEA[ID == pw_of_interest[j], core_enrichment],
      split = "/"
    ))) 
    adjmatrix[i,j] = jaccard(genes1,genes2)
    adjmatrix[j,i] = adjmatrix[i,j]
  }
}

# map/rename pathways
dt = oupGSEA[sel_pathways, on = .(ID, category), nomatch = 0L]
dt[ID == "Immune system signaling by interferons, interleukins, prolactin, and growth hormones",
   ID := "signaling by IFN IL PRL and GH"]
dt[ID == "Antigen-activated B-cell receptor generation of second messengers",
   ID := "Antigen-activated BCR second messenger signaling"]

# Upper Case and Underscore
dt[, `:=`(
  Category_norm = toupper(gsub("\\s+", "_", trimws(category))),
  ID_norm       = toupper(gsub("\\s+", "_", trimws(ID)))
)]
# add Category
dt[, ID := fifelse(
  startsWith(ID_norm, paste0(Category_norm, "_")),
  ID_norm,
  paste0(Category_norm, "_", ID_norm)
)]
dt[, c("Category_norm", "ID_norm") := NULL]
canonical_map = dt[!duplicated(Description), setNames(ID, Description)]

colnames(adjmatrix) = canonical_map[as.character(pw_of_interest)]; 
rownames(adjmatrix) = canonical_map[as.character(pw_of_interest)]


# Load to igraph 
require(igraph)
require(ggraph)
inpGraph = graph_from_adjacency_matrix(adjmatrix, weighted=TRUE, mode="undirected", diag = F)
w <- E(inpGraph)$weight
to_drop <- which(!is.na(w) & w <= 0.03)
inpGraph <- delete_edges(inpGraph, to_drop)

set.seed(1234)
com <- cluster_louvain(inpGraph, weights = NULL, resolution = 0.8)
V(inpGraph)$community <- factor(membership(com))
V(inpGraph)$comm_size <- sizes(com)[as.character(V(inpGraph)$community)]

#inpGraph <- delete_vertices(inpGraph, V(inpGraph)[degree(inpGraph, mode = "all") == 0])
set.seed(1234); ggGraph <- create_layout(inpGraph, layout = "fr")
p = ggraph(ggGraph) + 
  geom_edge_link(aes(width = weight, edge_alpha = weight), edge_colour = "grey30") + 
  geom_node_point(aes(color = community), size = 6) + 
  geom_node_text(aes(label = name),repel = TRUE, vjust = 1.8, color = "black", size = 3,check_overlap = F) + #check_overlap = TRUE
  scale_x_continuous(expand = expansion(mult = 0.2)) +  # 5% padding on both sides
  scale_y_continuous(expand = expansion(mult = 0.1))  +
  theme_graph(base_size = 10) + scale_color_manual(values = c("steelblue3", "olivedrab","tomato","violet","peru","khaki2"))+
  #ggtitle("Network of Enriched Pathways in Pan-Mye Analysis") +
  scale_edge_width(range = c(1, 5)) 
p
ggsave(p, height = 10, width = 15, file = "outputs/2_DE/FunctionalAnnot/SelPathway_UnionLeadingEdge_network.png")

### Overlay Community on top of network ----
HSC_sig_com = readRDS(file = "outputs/2_DE/FindSig/HSC_TFtargets_Sig_network_community.rds")
dt_gene_com <- data.table(
  gene = names(HSC_sig_com),
  community = as.character(HSC_sig_com)
)
dt_nodes <- data.table(pathway = V(inpGraph)$name)
dt_pathway_gene <- dt[dt_nodes, on = .(ID = pathway), nomatch = 0][
  , .(pathway = ID,
      gene = unique(unlist(strsplit(core_enrichment, split = "/", fixed = TRUE)))),by = ID][
        !is.na(gene) & gene != ""][, .(pathway, gene)]

dt_counts <- dt_pathway_gene[dt_gene_com, on = "gene", nomatch = 0][
  , .(n_genes = .N), by = .(pathway, community)]

# Make sure you keep zeroes for missing combinations (optional but helpful for plotting)
all_coms <- sort(unique(dt_gene_com$community))
dt_counts_full <- CJ(pathway = dt_nodes$pathway, community = all_coms, unique = TRUE)[
  dt_counts, on = .(pathway, community)
][
  is.na(n_genes), n_genes := 0L
]
dt_wide <- dcast(
  dt_counts_full,
  pathway ~ community,
  value.var = "n_genes",
  fill = 0
)

# rename community columns to safe names like n_com_<community>
com_cols <- setdiff(names(dt_wide), "pathway")
setnames(dt_wide, com_cols, paste0("n_com_", make.names(com_cols)))

# assign to graph vertices, aligned by V(name)
idx <- match(V(inpGraph)$name, dt_wide$pathway)

for (cc in setdiff(names(dt_wide), "pathway")) {
  vals <- dt_wide[[cc]][idx]          # aligned to vertex order (may include NA)
  vals <- as.numeric(vals)
  vals[is.na(vals)] <- 0
  inpGraph <- set_vertex_attr(inpGraph, name = cc, value = vals)
}

# Plot modules on Network ----
# # join to igraph vertex attributes by node name
# dt_v <- data.table(name = V(inpGraph)$name)
# dt_v <- dt_v[dt_wide, on = .(name = pathway)]
# 
# # write attributes back to graph
# for (cc in setdiff(names(dt_v), "name")) {
#   V(inpGraph)[name %in% dt_v$name][[cc]] <- dt_v[[cc]]
# }

library(igraph)
library(ggraph)
library(ggplot2)

# reuse the same layout each time
set.seed(1234)
ggGraph <- create_layout(inpGraph, layout = "fr")

plot_for_community <- function(com_id, palette_vals = NULL) {
  attr_name <- paste0("n_com_", make.names(as.character(com_id)))
  #attr_name = "community"
  # default palette from your plot if not provided
  if (is.null(palette_vals)) {
    palette_vals <- c("steelblue3", "olivedrab", "tomato", "violet", "peru", "khaki2")
  }
  
  ggraph(ggGraph) +
    geom_edge_link(aes(width = weight, edge_alpha = weight), edge_colour = "grey30") +
    geom_node_point(
      aes(color = community, size = as.numeric(.data[[attr_name]])),
      alpha = 0.95
    ) +
    geom_node_text(aes(label = name), repel = TRUE, vjust = 1.8, color = "black", size = 3) +
    scale_color_manual(values = palette_vals) +
    scale_edge_width(range = c(1, 5)) +
    scale_size(range = c(2, 12), name = "# genes") +
    scale_x_continuous(expand = expansion(mult = 0.2)) +
    scale_y_continuous(expand = expansion(mult = 0.1)) +
    theme_graph(base_size = 10) +
    labs(
      title = paste("Community", com_id, ": node size = # genes from this community in pathway"),
      size = "# genes"
    )
}

communities_to_plot <- all_coms
plots <- lapply(communities_to_plot, plot_for_community)
names(plots) <- paste0("com_", communities_to_plot)

# Example: show one

ggsave(plots$com_1, height = 10, width = 15, file = "outputs/2_DE/FunctionalAnnot/SelPathway_UnionLeadingEdge_network_com1.png")
ggsave(plots$com_2, height = 10, width = 15, file = "outputs/2_DE/FunctionalAnnot/SelPathway_UnionLeadingEdge_network_com2.png")
ggsave(plots$com_3, height = 10, width = 15, file = "outputs/2_DE/FunctionalAnnot/SelPathway_UnionLeadingEdge_network_com3.png")
