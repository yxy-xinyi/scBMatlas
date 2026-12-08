library(data.table)
library(dplyr)
library(igraph)
library(ggraph)
library(ggplot2)
library(patchwork)
library(Seurat)

HSC_sig_98 <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
TF_info_list <- readRDS("outputs/3_TF/RegNet_May/TF_info_list.rds")
inpReg = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")
# Assign genes to TF/modules based on strongest gene weight
# Assign genes to TF/modules but allows repeats 

MODULE_MAP = TF_info_list$map
MODULE_COLOURS = TF_info_list$col_code

MODULE_COLOURS <- c(
  Myelopoiesis    = "#2F5D8A",
  Stress_Response = "#C96C12",
  TypeI_IFN       = "#B63A44",
  Stemness        = "#4E8F8A"
)

gene_module_map = readRDS(file = "outputs/3_TF/RegNet_May/gene_module_map.rds")

# A. TF-target network ----
node_module <- gene_module_map[, .(module = module[1]), by = gene]
genes_in_network <- unique(c(gene_module_map$gene,gene_module_map$TF))
inpReg_filt = inpReg[TF %in% names(MODULE_MAP)][targets %in% HSC_sig_98$gene]

# --- Build network (same as before) ---
oupNet <- inpReg[TF %in% genes_in_network][targets %in% genes_in_network]

oupNet_undirected <- oupNet %>%
  mutate(
    node1 = pmin(TF, targets),
    node2 = pmax(TF, targets)
  ) %>%
  group_by(node1, node2) %>%
  summarise(weight = sum(geneWeights), .groups = "drop") 

#%>%
# rename(TF = node1, targets = node2)

oupNet_undirected <- oupNet_undirected %>%
  mutate(weight_scaled = log1p(weight))

# --- Build graph ---
g <- graph_from_data_frame(oupNet_undirected, directed = FALSE)

# --- Assign module to vertices, exclude unassigned ---
node_names <- data.table(gene = V(g)$name)
node_names <- merge(node_names, node_module, by = "gene", all.x = TRUE)

unassigned <- node_names[is.na(module)]$gene
if (length(unassigned) > 0) {
  message("Excluding ", length(unassigned), " nodes with no module assignment: ",
          paste(unassigned, collapse = ", "))
  g <- delete_vertices(g, unassigned)
  node_names <- node_names[!is.na(module)]
}

# Ensure vertex attribute order matches graph order
node_names <- node_names[match(V(g)$name, node_names$gene)]
V(g)$module    <- node_names$module
V(g)$is_TF     <- V(g)$name %in% inpReg_filt$TF
V(g)$is_TF_and_sig <- V(g)$name %in% intersect(inpReg_filt$TF, HSC_sig_98$gene)

# --- Layout & plot ---
set.seed(6666) # 2333 1234 5555
lay <- create_layout(g, layout = "fr")
lay$module <- V(g)$module  # ensure module is in layout df

p_full_net <- ggraph(lay) +
  geom_edge_link(color = "grey55") +
  geom_node_point(aes(colour = module), size = 2) +
  geom_node_label(
    aes(
      label  = name,
      fill   = ifelse(is_TF_and_sig, "TF_sig",
                      ifelse(is_TF,         "TF", NA)),
      colour = module
    ),
    size = 5, fontface = "bold", label.size = 0.3,
    repel = TRUE, show.legend = TRUE
  ) +
  scale_colour_manual(name = "Module", values = MODULE_COLOURS) +
  scale_fill_manual(
    name   = "Node type",
    values = c(TF = "wheat", TF_sig = "gold"),
    labels = c(TF = "TF", TF_sig = "TF in Signature"),
    na.value = NA
  ) +
  theme_void()

p_full_net

ggsave(p_full_net, height = 12, width = 20,
       file = "outputs/3_TF/RegNet_May/TFtarget_network.pdf",
       dpi = 300)

ggsave(p_full_net, height = 12, width = 20,
       file = "outputs/3_TF/RegNet_May/TFtarget_network.png",
       dpi = 300)


## Highlight the TFs ----
# add edge IDs
E(g)$edge_id <- seq_along(E(g))

# define whether each edge connects two TFs
edge_ends <- ends(g, E(g), names = FALSE)

E(g)$edge_tf_tf <- V(g)$is_TF[edge_ends[, 1]] & V(g)$is_TF[edge_ends[, 2]]

# recreate layout after adding edge attributes
set.seed(6666)
lay <- create_layout(g, layout = "fr")
lay$module <- V(g)$module
p_full_net <- ggraph(lay) +

  geom_edge_link(
    aes(filter = !edge_tf_tf),
    colour = "grey85",
    width = 0.4
  ) +

  geom_edge_link(
    aes(filter = edge_tf_tf),
    colour = "grey20",
    width = 0.8
  ) +

  geom_node_point(aes(colour = module), size = 2) +

  geom_node_label(
    data = subset(lay, is_TF),
    aes(
      label  = name,
      fill   = ifelse(is_TF_and_sig, "TF_sig", "TF"),
      colour = module
    ),
    size = 5,
    fontface = "bold",
    label.size = 0.3,
    repel = TRUE,
    show.legend = TRUE
  ) +

  scale_colour_manual(name = "Module", values = MODULE_COLOURS) +
  scale_fill_manual(
    name   = "Node type",
    values = c(TF = "wheat", TF_sig = "gold"),
    labels = c(TF = "TF", TF_sig = "TF in Signature")
  ) +
  theme_void()
p_full_net
ggsave(p_full_net, height = 12, width = 20,
       file = "outputs/3_TF/RegNet_May/TFtarget_network_highlightTF.png",
       dpi = 300)


# B. TF-only Network ----
tf.in.network <- names(MODULE_MAP)

oupNet <- inpReg[TF %in% tf.in.network][targets %in% tf.in.network]

## Directed for visualizations ----
oupNet_dir <- oupNet %>%
  mutate(weight_scaled = log1p(geneWeights))

dir_g <- graph_from_data_frame(oupNet_dir, directed = TRUE)

# --- Assign module to vertices, exclude unassigned ---
node_module_TF <- gene_module_map[, .(module = module[1]), by = gene]

node_names_dir <- data.table(gene = V(dir_g)$name)
node_names_dir <- merge(node_names_dir, node_module_TF, by = "gene", all.x = TRUE)

unassigned_dir <- node_names_dir[is.na(module)]$gene
if (length(unassigned_dir) > 0) {
  message("Excluding ", length(unassigned_dir), " nodes with no module assignment: ",
          paste(unassigned_dir, collapse = ", "))
  dir_g <- delete_vertices(dir_g, unassigned_dir)
  node_names_dir <- node_names_dir[!is.na(module)]
}

node_names_dir <- node_names_dir[match(V(dir_g)$name, node_names_dir$gene)]

# Node-level attributes
V(dir_g)$module        <- node_names_dir$module
V(dir_g)$is_TF         <- V(dir_g)$name %in% inpReg_filt$TF
V(dir_g)$is_TF_and_sig <- V(dir_g)$name %in% intersect(inpReg_filt$TF, HSC_sig_98$gene)

# Node-level metrics
V(dir_g)$in_degree  <- igraph::degree(dir_g, mode = "in")
V(dir_g)$out_degree <- igraph::degree(dir_g, mode = "out")

hits                <- hits_scores(dir_g)
V(dir_g)$hub_score  <- hits$hub
V(dir_g)$auth_score <- hits$authority

V(dir_g)$betweenness <- betweenness(dir_g, directed = TRUE)
V(dir_g)$closeness   <- closeness(dir_g, mode = "out")

# --- Layout ---
set.seed(666) #1234
lay <- create_layout(dir_g, layout = "fr")

lay$betweenness <- V(dir_g)$betweenness[match(lay$name, V(dir_g)$name)]
lay$out_degree  <- V(dir_g)$out_degree[match(lay$name, V(dir_g)$name)]
lay$is_TF       <- V(dir_g)$is_TF[match(lay$name, V(dir_g)$name)]
lay$is_TF_sig   <- V(dir_g)$is_TF_and_sig[match(lay$name, V(dir_g)$name)]
lay$module      <- V(dir_g)$module[match(lay$name, V(dir_g)$name)]

# --- Plot ---
p_TF_net <- ggraph(lay) +
  geom_edge_arc(
    aes(edge_width = weight_scaled, edge_alpha = weight_scaled),
    edge_colour = "grey30",
    strength = 0.1,
    arrow = arrow(length = unit(5, "mm"), type = "open"),
    start_cap = circle(6, "mm"),
    end_cap = circle(6, "mm")
  ) +
  scale_edge_width(
    name   = "Regulatory\nweight",
    range  = c(0.3, 2.5),
    breaks = log1p(c(1, 10, 50, 100)),
    labels = c("1", "10", "50", "100")
  ) +
  scale_edge_alpha(
    name   = "Regulatory\nweight",
    range  = c(0.2, 0.8),
    breaks = log1p(c(1, 10, 50, 100)),
    labels = c("1", "10", "50", "100")
  ) +
  geom_node_point(
    data = function(x) filter(x, is_TF),
    aes(colour = module, size = out_degree)
  ) +
  geom_node_label(
    data = function(x) filter(x, is_TF),
    aes(
      label  = name,
      colour = module,
      fill   = ifelse(is_TF_sig, "TF_sig", "TF")
    ),
    size          = 4.2,
    fontface      = "bold",
    label.size    = 0.15,
    label.padding = unit(0.15, "lines"),
    repel         = TRUE,
    show.legend   = FALSE
  ) +
  scale_colour_manual(name = "Module", values = MODULE_COLOURS) +
  scale_fill_manual(values = c(TF = "wheat", TF_sig = "gold"), guide = "none") +
  theme_void() +
  theme(legend.position = "right") +
  guides(
    colour     = guide_legend(title = "Module", override.aes = list(size = 6)),
    size       = guide_legend(title = "Out Degree"),
    edge_width = guide_legend(title = "Regulatory\nWeight"),
    edge_alpha = guide_legend(title = "Regulatory\nWeight")
  )

p_TF_net

ggsave(p_TF_net, height = 9, width = 12,
       file = "outputs/3_TF/RegNet_May/TF_only_network.png",
       dpi = 300)


# Top Target gene (regulated by multiple TF)----

# Row order: genes with most TFs regulating them at top
gene_order_reg <- inpReg_filt[
  , .(n_TFs_regulating = uniqueN(TF)),
  by = targets
][order(-n_TFs_regulating)]$targets

# Column order: TFs regulating most targets
tf_order_reg <- inpReg_filt[
  , .(n_targets = uniqueN(targets)),
  by = TF
][order(-n_targets)]$TF

# Full grid with NA for absent pairs
reg_wide <- dcast(
  inpReg_filt,
  targets ~ TF,
  value.var = "geneWeights",
  fill      = NA_real_
)

# Melt back for ggplot
reg_long <- melt(
  reg_wide,
  id.vars       = "targets",
  measure.vars  = intersect(tf_order_reg, colnames(reg_wide)),
  variable.name = "TF",
  value.name    = "geneWeights"
)

# Apply factor ordering
reg_long[, targets := factor(targets, levels = rev(gene_order_reg))]
reg_long[, TF      := factor(TF,      levels = tf_order_reg)]

# Cap weights for color scale
weight_max <- quantile(reg_long[!is.na(geneWeights)]$geneWeights, 0.95)
reg_long[, weight_capped := pmin(geneWeights, weight_max)]

# Top X genes
topX_reg   <- gene_order_reg[1:20]
# Genes regulated by >= 4 TFs
topX_reg <- inpReg_filt[
  , .(n_TFs_regulating = uniqueN(TF)),
  by = targets
][n_TFs_regulating >= 4][order(-n_TFs_regulating)]$targets

reg_topX   <- reg_long[targets %in% topX_reg]
reg_topX[, targets := factor(targets, levels = rev(topX_reg))]
reg_topX[, TF      := factor(TF,      levels = tf_order_reg)]

# n_TFs label per gene
n_tfs_reg <- inpReg_filt[
  , .(n_TFs_regulating = uniqueN(TF)),
  by = targets
]
reg_topX  <- merge(reg_topX, n_tfs_reg, by = "targets", all.x = TRUE)
reg_topX[is.na(n_TFs_regulating), n_TFs_regulating := 0]
reg_topX[, TF      := factor(TF,      levels = tf_order_reg)]
reg_topX[, targets := factor(targets, levels = rev(topX_reg))]

label_reg <- unique(reg_topX[, .(targets, n_TFs_regulating)])

p <- ggplot(reg_topX, aes(x = TF, y = targets)) +
  # No regulatory link — light grey
  geom_tile(
    data = reg_topX[is.na(geneWeights)],
    fill = "grey92", color = "grey75", linewidth = 0.2
  ) +
  # Regulatory link — colored by weight
  geom_tile(
    data = reg_topX[!is.na(geneWeights)],
    aes(fill = weight_capped), color = "grey75", linewidth = 0.2
  ) +
  # n_TFs label
  geom_text(
    data        = label_reg,
    aes(x       = length(tf_order_reg) + 0.8,
        y       = targets,
        label   = n_TFs_regulating),
    size        = 3,
    hjust       = 0.5,
    color       = "grey20",
    inherit.aes = FALSE
  ) +
  # Column header
  annotate(
    "text",
    x        = length(tf_order_reg) + 0.8,
    y        = length(topX_reg) + 0.8,
    label    = "# TF",
    size     = 3.2,
    hjust    = 0.5,
    fontface = "bold",
    color    = "grey20"
  ) +
  scale_fill_viridis(
    option    = "plasma",
    direction = -1,
    name      = "Regulon\nweight",
    limits    = c(0, weight_max),
    breaks    = pretty(c(0, weight_max), n = 4),
    labels    = function(x) ifelse(x == weight_max,
                                   paste0(">", round(weight_max, 1)),
                                   round(x, 1)),
    na.value  = "grey92"
  ) +
  scale_x_discrete(expand = expansion(add = c(0.5, 1.8))) +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.2))) +
  labs(
    title    = "TF–target regulatory weights (SCENIC regulon)",
    subtitle = paste0(
      "Genes ordered by number of regulating TFs (SCENIC regulons)",
      "\u25c7 Light grey = no regulatory link  ",
      "\u25c7 Color intensity = regulon weight"
    ),
    x = "Transcription Factor",
    y = "Target Gene"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y      = element_text(size = 7),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.title       = element_text(face = "bold", size = 13),
    plot.subtitle    = element_text(size = 8, color = "grey45", lineheight = 1.4),
    legend.position  = "right"
  )

p

ggsave(
  "outputs/3_TF/RegNet_May/Top_regulated_targets_heatmap.png",
  p, width = 6, height = 6, dpi = 300
)
