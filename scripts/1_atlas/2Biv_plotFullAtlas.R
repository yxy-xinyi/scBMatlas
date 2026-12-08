rm(list = ls())
library(data.table)
library(Seurat)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(dplyr)


# input the seurat object ----
seu <- readRDS("outputs/1_atlas/2B_RefNDis/seuMerge_DN.rds")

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

# remove MM
seu = subset(seu, disease == "MM", invert = T)

saveRDS(seu, "outputs/1_atlas/2B_RefNDis/seuAtlasFull.rds")

# Plot by l3 cell type 
p1_right <- DimPlot(seu, group.by = "l3_celltype", cols = seu@misc$colL3, 
        label = TRUE,repel = TRUE, raster = FALSE, pt.size = 0.3)+
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.6, "cm"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) + labs(title = "Cell Types") & coord_fixed()

p1_bot <- DimPlot(seu, group.by = "l3_celltype", cols = seu@misc$colL3, 
              label = TRUE, repel = TRUE, raster = FALSE, 
              shuffle = TRUE, pt.size = 0.3) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.6, "cm"),
    legend.key.height = unit(0.3, "cm"),    # tighten row height
    legend.spacing.y = unit(0.1, "cm"),     # reduce space between rows
    legend.margin = margin(0, 0, 0, 0),     # remove outer margin
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  ) + 
  labs(title = "Cell Types") + 
  coord_fixed() +
  guides(color = guide_legend(nrow = 6, byrow = TRUE, override.aes = list(size = 3)))

ggsave(p1_bot, filename = "outputs/1_atlas/2B_RefNDis/Plots/FullAtlas_UMAP_l3celltype_bottomLegend.png",
       width = 6.5, height = 8, dpi = 600
)

ggsave(p1_right, filename = "outputs/1_atlas/2B_RefNDis/Plots/FullAtlas_UMAP_l3celltype.png",
   width = 8, height = 6, dpi = 600
)



# get cluster centroids
centroids <- seu@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  mutate(cluster = seu@meta.data$l3_celltype) %>%
  group_by(cluster) %>%
  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2))

p1_botNL_v1 <- DimPlot(seu, group.by = "l3_celltype", cols = seu@misc$colL3,
                    raster = FALSE, shuffle = TRUE, pt.size = 0.3) +
  geom_label(
    data = centroids,
    aes(x = umap_1, y = umap_2, label = cluster, fill = cluster, color = cluster),
    fontface = "bold",
    size = 3,
    label.r = unit(0.4, "lines"),
    label.size = 0.8,              # outline thickness
    alpha = 0.4,                   # semi-transparent fill
    show.legend = FALSE
  ) +
  # solid text layer on top
  geom_text(
    data = centroids,
    aes(x = umap_1, y = umap_2, label = cluster),
    color = "black",
    fontface = "bold", size = 3, show.legend = FALSE
  ) +
  scale_fill_manual(values = seu@misc$colL3) +
  scale_color_manual(values = seu@misc$colL3) +  # outline matches cluster color
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) +
  labs(title = "Cell Types") +
  coord_fixed()


p1_botNL_v2 <- DimPlot(seu, group.by = "l3_celltype", cols = seu@misc$colL3,
                    raster = FALSE, shuffle = TRUE, pt.size = 0.3) +
  geom_label_repel(
    data = centroids,
    aes(x = umap_1, y = umap_2, label = cluster, fill = cluster,
        color = after_scale(fill)),
    color = "black",
    fontface = "bold",
    size = 3,
    label.r = unit(0.4, "lines"),
    label.size = 0.8,
    show.legend = FALSE,
    max.overlaps = Inf,
    force = 2,
    seed = 42
  ) +
  scale_fill_manual(values = alpha(seu@misc$colL3, 0.4)) +
  scale_color_manual(values = seu@misc$colL3) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) +
  labs(title = "Cell Types") +
  coord_fixed()

ggsave(p1_botNL_v1, filename = "outputs/1_atlas/2B_RefNDis/Plots/FullAtlas_UMAP_l3celltype_noLegend_v1.png",
       width = 6.5, height = 8, dpi = 600
)
ggsave(p1_botNL_v2, filename = "outputs/1_atlas/2B_RefNDis/Plots/FullAtlas_UMAP_l3celltype_noLegend_v2.png",
       width = 6.5, height = 8, dpi = 600
)

# Plot Disease Samples ----
seuDis = subset(seu, disease != "ctrl")

# Plot by disease 
p2 <- DimPlot(seuDis, group.by = "disease", cols = seu@misc$colDisease, 
              shuffle = TRUE,repel = TRUE, raster = FALSE, pt.size = 0.3)+
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.6, "cm"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) + labs(title = "Diseases") & coord_fixed()

ggsave(p2, filename = "outputs/1_atlas/2B_RefNDis/Plots/FullAtlas_UMAP_disease.png",
       width = 8, height = 8, dpi = 600
)


# Plot by mapping score
seuDis@meta.data$dis5 <- case_when(
  grepl("CML", seuDis@meta.data$disease)  ~ "CML",
  grepl("AML", seuDis@meta.data$disease)  ~ "AML",
  grepl("CMML", seuDis@meta.data$disease) ~ "CMML",
  grepl("MDS", seuDis@meta.data$disease)  ~ "MDS",
  grepl("BALL", seuDis@meta.data$disease) ~ "BALL",
  TRUE ~ seuDis@meta.data$disease
)

split_levels <- levels(factor(seuDis@meta.data$dis5))
p3 <- FeaturePlot(seuDis, split.by = "dis5", features = "predicted.l3_celltype.score",
                  raster = FALSE, combine = FALSE)

p3 <- mapply(function(p, label) {
  p + 
    ggtitle(label) +
    coord_fixed() +
    scale_color_viridis_c(option = "plasma") +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.title.x = element_text(),  # restore x axis title on all panels
      axis.title.y.right = element_blank()
    )
}, p3, split_levels, SIMPLIFY = FALSE)

ggsave(
  wrap_plots(p3, ncol = 5) + plot_layout(guides = "collect") &
    plot_annotation(title = "Cell Type Mapping Score by Disease") &
    theme(legend.position = "right",
          legend.key.height = unit(2, "cm"),  # controls bar length
          legend.key.width = unit(0.5, "cm"),  # controls bar thickness
          plot.title = element_text(hjust = 0.5, size = 18, face = "bold")
          ),
  filename = "outputs/1_atlas/2B_RefNDis/Plots/FullAtlas_UMAP_mappingScore.png",
  width = 24, height = 6, dpi = 600
)


# Cell Type Marker Bubble Plot ----
## cell type marker as function ----

plot_compartment_dotplot <- function(
    seu,
    group.by          = "l3_celltype",
    compartment_genes,
    comp_colours,
    save_path,
    dot.scale         = 6,
    col.min           = -2.5,
    col.max           =  2.5,
    width             = 16,
    height            = 8,
    dpi               = 300
) {
  
  # ── 1. Build ordered, deduplicated gene list ────────────────────────────────
  all_genes_ordered <- c()
  gene_compartment  <- c()
  seen              <- character(0)
  
  for (comp in names(compartment_genes)) {
    for (g in compartment_genes[[comp]]) {
      if (!g %in% seen) {
        all_genes_ordered <- c(all_genes_ordered, g)
        gene_compartment  <- c(gene_compartment,  comp)
        seen              <- c(seen, g)
      }
    }
  }
  
  # ── 2. Keep only genes present in the Seurat object ────────────────────────
  keep              <- all_genes_ordered %in% rownames(seu)
  gene_compartment  <- gene_compartment[keep]
  all_genes_ordered <- all_genes_ordered[keep]
  
  if (length(all_genes_ordered) == 0)
    stop("None of the supplied genes were found in rownames(seu).")
  
  # ── 3. Dot plot ─────────────────────────────────────────────────────────────
  p <- DotPlot(
    seu,
    features  = all_genes_ordered,
    group.by  = group.by,
    cols      = c("lightgrey", "#C0392B"),
    dot.scale = dot.scale,
    col.min   = col.min,
    col.max   = col.max
  ) +
    theme(
      axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                      size = 7, face = "bold", colour = "black"),
      axis.text.y      = element_text(size = 9, colour = "black"),
      axis.title       = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      legend.position  = "right",
      legend.key.size  = unit(0.4, "cm"),
      legend.title     = element_text(size = 8, face = "bold"),
      legend.text      = element_text(size = 7),
      plot.margin      = margin(t = 30, r = 5, b = 5, l = 5, unit = "pt")
    ) +
    scale_color_distiller(palette = "RdYlBu", name = "Avg. Expr.\n(scaled)") +
    guides(
      size   = guide_legend(title = "% Expressed",
                            override.aes = list(colour = "grey40")),
      colour = guide_colourbar(barwidth = 0.8, barheight = 5,
                               title.position = "top")
    )
  
  # ── 4. Compartment annotation bar ──────────────────────────────────────────
  gene_df <- data.frame(
    gene        = all_genes_ordered,
    compartment = gene_compartment,
    pos         = seq_along(all_genes_ordered),
    stringsAsFactors = FALSE
  )
  
  comp_spans <- gene_df %>%
    group_by(compartment) %>%
    summarise(xmin = min(pos) - 0.5,
              xmax = max(pos) + 0.5,
              .groups = "drop") %>%
    mutate(compartment = factor(compartment, levels = names(comp_colours)))
  
  annotation_bar <- ggplot(comp_spans,
                           aes(xmin = xmin, xmax = xmax,
                               ymin = 0,    ymax = 1,
                               fill = compartment)) +
    geom_rect(colour = "white", linewidth = 0.6) +
    geom_text(aes(x = (xmin + xmax) / 2, y = 0.5, label = compartment),
              size = 2.8, fontface = "bold", colour = "white") +
    scale_fill_manual(values = comp_colours) +
    scale_x_continuous(limits = c(0.5, length(all_genes_ordered) + 0.5),
                       expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    theme_void() +
    theme(legend.position = "none",
          plot.margin     = margin(0, 0, 0, 0))
  
  # ── 5. Combine & save ───────────────────────────────────────────────────────
  final_plot <- annotation_bar / p +
    plot_layout(heights = c(0.04, 1))
  
  ggsave(
    save_path,
    plot   = final_plot,
    width  = width,
    height = height,
    units  = "in",
    dpi    = dpi
  )
  
  message("✓ Saved: ", save_path)
  invisible(final_plot)
}


compartment_genes <- list(
  "HSPC"    = c("CD34","CRHBP","AVP","C1QTNF4","MPO","AZU1","ELANE",
                "ACY3","PRSS2","DNTT","VPREB1",
                "MYCT1","APOC1","GP9","ITGA2B","CSF2RA","HDC","CLC"),
  "Myeloid" = c("IRF7","JCHAIN","STMN1","AXL","CD1C","ENHO","FCER1A",
                "CLEC9A","BATF3","CLEC10A","ITGAM","CD14","FCGR3A","CX3CR1",
                "CD93","CP","SPP1","RNASE1","MARCO"),
  "MegaEry" = c("MIF","CNRIP1","CTSE","RHCE","TSPO",
                "HBG1","HBG2","PPBP","GP1BA","PBX1"),
  "B cell"  = c("MME","CD69","CD19","MS4A1",
                "TCL1A","FCER2","TNFRSF13B","ARHGAP24","TNFRSF17"),
  "T / NK"  = c("CD3E","CD7","CD4","CCR7","LEF1",
                "FOXP3","TNFRSF4","CCR6","KLRB1",
                "CD8A","CD8B","GZMK","GZMB","IFIT1","IFIT3","ISG15",
                "GNLY","SPINK2","KIT","XCL1","TNFRSF18","AREG",
                "KLRC1","NCAM1","KLRC2")
)

comp_colours <- c(
  "HSPC"    = "#EDABEF",
  "Myeloid" = "#fc955d",
  "MegaEry" = "#E64B35",
  "B cell"  = "#3C5488",
  "T / NK"  = "#00A087"
)

# --- call for different objects / paths ---
plot_compartment_dotplot(
  seu               = seu,
  group.by          = "l3_celltype",
  compartment_genes = compartment_genes,
  comp_colours      = comp_colours,
  save_path         = "outputs/1_atlas/2B_RefNDis/Plots/dotplot_allcells.png",
  width = 10,
  height = 8
)

seu_disease = subset(seu, disease != "ctrl")
plot_compartment_dotplot(
  seu               = seu_disease,
  group.by          = "l3_celltype",
  compartment_genes = compartment_genes,
  comp_colours      = comp_colours,
  save_path         = "outputs/1_atlas/2B_RefNDis/Plots/dotplot_disease.png",
  width             = 10,   # optional overrides
  height            = 8
)
rm(seu_disease);gc()

seu_ctrl = subset(seu, disease != "ctrl")
plot_compartment_dotplot(
  seu               = seu_ctrl,
  group.by          = "l3_celltype",
  compartment_genes = compartment_genes,
  comp_colours      = comp_colours,
  save_path         = "outputs/1_atlas/2B_RefNDis/Plots/dotplot_ctrl.png",
  width             = 10,   # optional overrides
  height            = 8
)
rm(seu_ctrl);gc() 





