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


# for each gene in HSC_sig_98
inpReg_filt = inpReg[TF %in% names(MODULE_MAP)][targets %in% HSC_sig_98$gene]

genes_in_network = unique(c(inpReg_filt$targets, names(MODULE_MAP)))

gene_module_map <- data.table(gene = genes_in_network)
best_tf <- inpReg_filt[order(-geneWeights),
                       .SD[1], by = targets]
gene_module_map[, TF := fifelse(gene %in% names(MODULE_MAP), 
                                gene, best_tf$TF[match(gene, best_tf$targets)])]
gene_module_map[, module := MODULE_MAP[TF]]

saveRDS(gene_module_map, file = "outputs/3_TF/RegNet_May/gene_module_map.rds")


# Try 2: assign based on sum geneWeights in module ----
# add module/theme to each TF-target edge
dt <- copy(inpReg_filt)
dt[, theme := MODULE_MAP[TF]]

# sum weights by target gene and theme
gene_theme_scores <- dt[
  !is.na(theme),
  .(theme_score = sum(geneWeights, na.rm = TRUE)),
  by = .(gene = targets, theme)
]

# assign each gene to theme with highest total score
gene_theme_assignment <- gene_theme_scores[
  order(gene, -theme_score)
][
  , .SD[1],
  by = gene
]

gene_theme_assignment[gene == "PIM1"]
setdiff(paste(gene_theme_assignment$gene, gene_theme_assignment$theme), paste(gene_module_map$gene, gene_module_map$module))

# Try 3: assign purely based on TFs----
dt <- copy(inpReg_filt)
# map TF to theme
dt[, theme := MODULE_MAP[TF]]
# create named list: theme -> target genes
theme_gene_list <- dt[
  !is.na(theme),
  .(genes = list(sort(unique(targets)))),
  by = theme
]
theme_gene_list <- setNames(theme_gene_list$genes, theme_gene_list$theme)

theme_gene_list

library(VennDiagram)
library(grid)

# ensure only unique genes per theme
venn_list <- lapply(theme_gene_list, unique)

# plot
grid.newpage()

venn.plot <- venn.diagram(
  x = venn_list,
  filename = NULL,
  fill = c("#4E79A7", "#F28E2B", "#59A14F", "#E15759"),
  alpha = 0.5,
  cex = 1.2,
  cat.cex = 1.2,
  cat.fontface = "bold",
  margin = 0.1
)

grid.draw(venn.plot)
