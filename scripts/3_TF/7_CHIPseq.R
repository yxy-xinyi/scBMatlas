library(data.table)
library(GenomicRanges)
library(GenomeInfoDb)
library(AnnotationHub)
library(ensembldb)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)

library(ggplot2)
library(viridis)


# User inputs ----
inpReg <- fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")
inpSig <- readRDS("outputs/2_DE/FindSig/HSC_sig_98.rds")
remap_file <- "inputs/CHIP-seq/remap2022_all_macs2_hg38_v1_0.bed.gz"
sel_TF = c("SPI1","CEBPA","CEBPB","CEBPD","ELF4",
           "JUNB","KLF2","KLF6","STAT6", "ATF4",
           "IRF7","STAT1","IRF2","FLI1","GATA2")
promoter_upstream   <- 2000
promoter_downstream <- 500

healthy_hematopoietic <- c(
  "monocyte", "monocyte_IFNg-LPS", "monocyte_INFg", "monocyte_MACROPHAGE",
  "primary-monocyte_donorA_ncMO", "primary-monocyte_18h_donorO",
  "primary-monocyte_LPS-4h_donorO", "primary-monocyte_4h_donorO",
  
  "primary-neutrophil_donorF", "primary-neutrophil_donorE",
  "macrophage_D7_donorP", "macrophage_IL4", "macrophage_IFNG",
  
  "DC", "DC_LPS", "DC_96h_donorM", "dendrite",
  "BDMC_donorH", "BDMC_donorG",
  "primary-B-cell_donorA", "primary-B-cell_donorC",
  "CD4", "CD4_fly-DNA", 
  "CD14", "CD14_INFG", "CD14_LPS", "CD14_INFG_LPS",
  "CD34_DMSO", "CD34_ACY957","CD34_FETAL"
)

leukemic_cell_lines <- c(
  "K-562", "K-562_NABUT", "K-562_SAHA",
  "THP-1", "THP-1_EtOH_24h", "THP-1_EtOH_8h", "THP-1_EtOH_2h",
  "THP-1_1-25D_24h", "THP-1_1-25D_8h", "THP-1_1-25D_2h", 
  "THP-1_DIFF", "THP-1_eGFP-Pam3csk-4h", "THP-1_NS1-Pam3csk-4h",
  "THP-1_eGFP-Pam3csk-0h", "THP-1_NS1-Pam3csk-0h",
  "HL-60", "HL-60_CEBPB_overexpressed",
  "NB4", "U-937", "KG-1",
  "Kasumi-1", "Kasumi-1_E2", "Kasumi-1_CEBPA-ER", 
  "Kasumi-1_CEBPA-ER_E2", "Kasumi-1_SICTR", "Kasumi-1_SIRUNX1ETO",
  "OCI-AML3", "OCI-AML3_JQ1_500nM_24h",
  "MV4-11", "ME-1", "ME-1_CBFB-MYH11-KD", "SKNO-1", "TF1", "EM-3", "SEM",
  "RS4-11", "RS4-11_DEX",
  "CTV-1_DSG", "CTV-1_DSG_SPI1-mut", "CTV-1_FLAG_15perc", 
  "CTV-1_delQ", "CTV-1_delQA", "CTV-1_delA",
  "SET-2_DMSO", "SET-2_cortistatin-A"
)
# Your TF-target pairs (adjust column names to match yours)
# Expected columns: TF, target
inpReg_filt <- inpReg[targets %in% inpSig$gene][TF %in% sel_TF]

# # Duplicate IRF7 rows as IRF3 surrogate
# IRF3 also lacks ChIP evidence, surrogate not used
# irf3_rows <- copy(inpReg_filt[TF == "IRF7"])
# irf3_rows[, TF := "IRF3"]
# # Append to inpReg_filt
# inpReg_filt <- rbindlist(list(inpReg_filt, irf3_rows))

pairs <- inpReg_filt[, .(TF, targets)]  # rename if your columns differ



# 1. Load and parse ReMap BED (once) ----
remap <- fread(remap_file, sep = "\t", header = FALSE)
# BED9 format
setnames(remap, c(
  "chrom", "chromStart", "chromEnd",
  "name", "score", "strand",
  "signalStart", "signalEnd", "rgb"
))

parts <- tstrsplit(remap$name, "\\.", fixed = FALSE)
remap[, dataset   := parts[[1]]]
remap[, TF        := parts[[2]]]
remap[, cell_type := parts[[3]]]

# Filter to only TFs present in your pairs
tfs_of_interest <- unique(pairs$TF)
remap_filt <- remap[TF %in% tfs_of_interest]

# Convert to GRanges (BED is 0-based)
remap_gr <- GRanges(
  seqnames = remap_filt$chrom,
  ranges   = IRanges(start = remap_filt$chromStart + 1,
                     end   = remap_filt$chromEnd),
  TF        = remap_filt$TF,
  cell_type = remap_filt$cell_type,
  dataset   = remap_filt$dataset
)
seqlevelsStyle(remap_gr) <- "UCSC"
remap_gr <- keepStandardChromosomes(remap_gr, pruning.mode = "coarse")

cat("ReMap peaks loaded:", length(remap_gr), "\n")


# 2. Annotate ReMap peaks with ChIPseeker (replaces manual promoter overlap) ----
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

peakAnno <- annotatePeak(
  remap_gr,
  tssRegion  = c(-promoter_upstream, promoter_downstream),  # c(-2000, 500)
  TxDb       = txdb,
  annoDb     = "org.Hs.eg.db",   # adds gene SYMBOL, ENTREZID etc.
  verbose    = FALSE
)

anno_dt <- as.data.table(as.data.frame(peakAnno))


# 3. Filter to promoter peaks overlapping your TF-target pairs ----

# Keep only peaks annotated as promoter
promoter_dt <- anno_dt[grepl("Promoter", annotation)]

# Rename gene symbol column (ChIPseeker calls it SYMBOL)
setnames(promoter_dt, "SYMBOL", "target_gene")

# Keep only TF-target pairs in your network
fullTF_results <- promoter_dt[
  TF %in% sel_TF
][, .(
  TF, target_gene, cell_type,
  peak_chrom  = seqnames,
  peak_start  = start,
  peak_end    = end,
  annotation,                  # e.g. "Promoter (<=1kb)"
  distanceToTSS,               # ChIPseeker gives this for free
  ENSEMBL, geneId
)]
fullTF_results[, isHeme := cell_type %in% healthy_hematopoietic]
fullTF_results[, isLeuk := cell_type %in% leukemic_cell_lines]
fullTF_results[, isLinked := 
                 paste(TF, target_gene) %in% paste(inpReg$TF, inpReg$targets)
]
fullTF_results[, isLinkedSig := 
                 paste(TF, target_gene) %in% paste(pairs$TF, pairs$targets)
]


results_matched <- promoter_dt[
  pairs,
  on     = .(TF, target_gene = targets),
  nomatch = 0
]

results <- results_matched[, .(
  TF, target_gene, cell_type,
  peak_chrom  = seqnames,
  peak_start  = start,
  peak_end    = end,
  annotation,                  # e.g. "Promoter (<=1kb)"
  distanceToTSS,               # ChIPseeker gives this for free
  ENSEMBL, geneId
)]

# per-dataset breakout of the same TF-target promoter peaks (one row per
# peak x ReMap dataset, so a peak called in >1 dataset appears >1 time)
results_by_dataset <- results_matched[, .(
  TF,
  peak_chrom  = seqnames,
  peak_start  = start,
  peak_end    = end,
  target_gene, cell_type,
  annotation,
  distanceToTSS,
  ENSEMBL, geneId,
  dataset
)]
results_by_dataset[, isHeme := cell_type %in% healthy_hematopoietic]
results_by_dataset[, isLeuk := cell_type %in% leukemic_cell_lines]

cat("TF-target pairs with promoter binding evidence:", nrow(results), "\n")

# Tag each peak's cell type as heme / leuk
results[, isHeme := cell_type %in% healthy_hematopoietic]
results[, isLeuk := cell_type %in% leukemic_cell_lines]



# 4. Summary per TF-target pair ----
summary_dt <- results[, .(
  n_peaks         = .N,
  n_cell_types    = uniqueN(cell_type),
  
  n_peaks_heme     = sum(isHeme),
  n_cell_types_heme = uniqueN(cell_type[isHeme]),
  n_peaks_leuk     = sum(isLeuk),
  n_cell_types_leuk = uniqueN(cell_type[isLeuk]),
  
  cell_types      = paste(unique(cell_type), collapse = ";")
), by = .(TF, target_gene)][order(-n_peaks)]

print(summary_dt)

## save results ----

fwrite(results,    "outputs/3_TF/CHIP-seq/TF_target_pair_ReMap_overlaps.tsv",  sep = "\t")
fwrite(summary_dt, "outputs/3_TF/CHIP-seq/TF_target_pair_ReMap_summary.tsv",   sep = "\t")

fwrite(fullTF_results,    "outputs/3_TF/CHIP-seq/TF_alltarget_ReMap_overlaps.tsv",  sep = "\t")

fwrite(results_by_dataset, "outputs/3_TF/CHIP-seq/TF_target_pair_ReMap_datasets.tsv", sep = "\t")

# results = fread("outputs/3_TF/CHIP-seq/TF_target_pair_ReMap_overlaps.tsv",  sep = "\t")
# summary_dt = fread("outputs/3_TF/CHIP-seq/TF_target_pair_ReMap_summary.tsv",   sep = "\t")

# TOTAL
# %target with evidence 
# genes with peaks, excluding TF-target pairs already in pairs if desired
# LEUK + heme
summary_filt <- summary_dt[n_peaks_leuk > 0 | n_peaks_heme >0]
denom <- pairs[, .(n_targets = uniqueN(targets)), by = TF]

# numerator + cell lines + total peaks from summary_dt
stats <- summary_filt[
  , .(n_targets_with_peaks = uniqueN(target_gene),
      `Avg No. cell lines` = mean(n_cell_types_leuk + n_cell_types_heme),
      `Avg No. peaks` = mean(n_peaks_leuk + n_peaks_heme)
  ),by = TF
]

# final table
tf_table <- stats[denom, on = "TF"][
  ,.(
    TF,
    `%target with peaks` = 100 * fifelse(n_targets == 0, NA_real_,
                                         n_targets_with_peaks / n_targets
    ),`Avg No. cell lines`,`Avg No. peaks`)]

tf_table[order(-`%target with peaks`)]$TF

# VIZ 1. Heatmap matrix — which TF-target pairs have binding evidence ----

# All TF x gene combinations across the FULL grid
all_TFs   <- unique(pairs$TF)
all_genes <- unique(pairs$targets)
all_grid  <- CJ(TF = all_TFs, target_gene = all_genes)

# Tag which pairs are in the network
all_grid <- merge(all_grid, pairs[, .(TF, target_gene = targets, in_network = TRUE)],
                  by = c("TF", "target_gene"), all.x = TRUE)
all_grid[is.na(in_network), in_network := FALSE]

heatmap_dt <- merge(
  all_grid,
  summary_dt[, .(TF, target_gene, n_peaks, n_peaks_heme, n_peaks_leuk)],
  by = c("TF", "target_gene"), all.x = TRUE
)
# Replace NA with 0 for all three columns
for (col in c("n_peaks", "n_peaks_heme", "n_peaks_leuk")) {
  heatmap_dt[is.na(get(col)), (col) := 0]
}

heatmap_dt$n_peaks_imm = heatmap_dt$n_peaks_leuk + heatmap_dt$n_peaks_heme
heatmap_dt = heatmap_dt[TF != "IRF3"]
heatmap_dt$TF = factor(heatmap_dt$TF, levels = rev(tf_table[order(-`%target with peaks`)]$TF))


plot_tf_heatmap <- function(heatmap_dt, fill_col, title_suffix, file_suffix) {
  
  peak_max <- quantile(heatmap_dt[get(fill_col) > 0][[fill_col]], 0.95)
  heatmap_dt <- copy(heatmap_dt)
  heatmap_dt[, n_peaks_capped := pmin(get(fill_col), peak_max)]
  
  heatmap_dt[, state := fcase(
    in_network == TRUE  & get(fill_col) > 0,  "Binding evidence",
    in_network == TRUE  & get(fill_col) == 0, "Expected, no evidence",
    in_network == FALSE,                       "Not a target"
  )]
  
  p <- ggplot(heatmap_dt, aes(x = target_gene, y = TF)) +
    geom_tile(
      data = heatmap_dt[state == "Not a target"],
      fill = "grey92", color = "white", linewidth = 0.3
    ) +
    geom_tile(
      data = heatmap_dt[state == "Expected, no evidence"],
      fill = "grey45", color = "white", linewidth = 0.3
    ) +
    geom_tile(
      data = heatmap_dt[state == "Binding evidence"],
      aes(fill = n_peaks_capped), color = "white", linewidth = 0.3
    ) +
    scale_fill_viridis(
      option    = "plasma",
      direction = -1,
      name      = "N peaks",
      limits    = c(1, peak_max),
      breaks    = pretty(c(1, peak_max), n = 4),
      labels    = function(x) ifelse(x == peak_max, paste0(">", round(peak_max)), round(x))
    ) +
    labs(
      title    = paste("ChIP-seq binding evidence at target gene promoters", title_suffix),
      subtitle = paste0(
        "Promoter = TSS -", promoter_upstream, "/+", promoter_downstream, " bp  |  ReMap 2022\n",
        "\u25c7 Light grey = not a predicted target  ",
        "\u25c7 Dark grey = predicted but no ChIP evidence  ",
        "\u25c7 Color = N peaks"
      ),
      x = "Target Gene",
      y = "Transcription Factor"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x   = element_text(angle = 45, hjust = 1, size = 7),
      axis.text.y   = element_text(size = 12, face = "bold"),
      panel.grid    = element_blank(),
      panel.background  = element_rect(fill = "white", color = NA),
      plot.background   = element_rect(fill = "white", color = NA),
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 8, color = "grey45", lineheight = 1.4),
      legend.position = "right"
    )
  return(p)
}

# Generate all three heatmaps ----

p_all  <- plot_tf_heatmap(heatmap_dt, "n_peaks",      "| All cell types",             "all")
p_heme <- plot_tf_heatmap(heatmap_dt, "n_peaks_heme", "| Healthy hematopoietic only", "heme")
p_leuk <- plot_tf_heatmap(heatmap_dt, "n_peaks_leuk", "| Leukemic cell lines only",   "leuk")
p_imm <- plot_tf_heatmap(heatmap_dt, "n_peaks_imm", "| Leukemic + Healthy hematopoietic cell lines",   "imm")

ggsave(paste0("outputs/3_TF/CHIP-seq/REMAP_TF_target_peaks_heatmap_allheme.png"),
  p_imm, width = 14, height = 10
)

fwrite(heatmap_dt, file = "outputs/3_TF/CHIP-seq/heatmap_dt.txt")



# VIZ 2a. Barplot — number of peaks per TF ----

tf_bar <- summary_dt[, .(total_peaks = sum(n_peaks), n_targets = .N), by = TF][order(-total_peaks)]

p2a <- ggplot(tf_bar, aes(x = reorder(TF, total_peaks), y = total_peaks, fill = n_targets)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_targets), hjust = -0.2, size = 3) +
  scale_fill_viridis(option = "cividis", name = "N targets\nwith evidence") +
  coord_flip() +
  labs(
    title = "Total promoter peaks per TF",
    x     = NULL,
    y     = "Total peaks"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/3_TF/CHIP-seq/REMAP2a_peaks_per_TF.png", p2a, width = 7, height = 5)


# VIZ 2b. Barplot — number of peaks per target gene ----

gene_bar <- summary_dt[, .(total_peaks = sum(n_peaks), n_TFs = uniqueN(TF)), by = target_gene][order(-total_peaks)]

p2b <- ggplot(gene_bar[1:30], aes(x = reorder(target_gene, total_peaks), y = total_peaks, fill = n_TFs)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_TFs), hjust = -0.2, size = 3) +
  scale_fill_viridis(option = "plasma", name = "N TFs\nbinding") +
  coord_flip() +
  labs(
    title    = "Top 30 target genes by total promoter peaks",
    subtitle = "Label = number of distinct TFs binding",
    x        = NULL,
    y        = "Total peaks"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/3_TF/CHIP-seq/REMAP2b_peaks_per_target.png", p2b, width = 7, height = 8)


# VIZ 2c. Heatmap — TFs as columns, genes as rows, value = n_peaks ----


# Wide matrix: one row per gene, one column per TF
heatmap_wide <- dcast(
  summary_dt,
  target_gene ~ TF,
  value.var = "n_peaks",
  fill      = 0
)

# Row order: genes with most TFs binding at top
gene_order <- summary_dt[
  n_peaks > 0,
  .(n_TFs_binding = uniqueN(TF)),
  by = target_gene
][order(-n_TFs_binding)]$target_gene

# Genes with zero evidence across all TFs go at the bottom
genes_no_evidence <- setdiff(unique(pairs$targets), gene_order)
gene_order_full   <- c(gene_order, genes_no_evidence)

# Column order: TFs with most targets binding at left
tf_order <- summary_dt[
  n_peaks > 0,
  .(n_genes_bound = uniqueN(target_gene)),
  by = TF
][order(-n_genes_bound)]$TF

# Apply ordering
heatmap_wide[, target_gene := factor(target_gene, levels = rev(gene_order_full))]
tf_cols <- intersect(tf_order, colnames(heatmap_wide))  # only TFs present

# Melt back for ggplot
heatmap_long <- melt(
  heatmap_wide,
  id.vars     = "target_gene",
  measure.vars = tf_cols,
  variable.name = "TF",
  value.name    = "n_peaks"
)
heatmap_long[, TF := factor(TF, levels = tf_cols)]

# Cap for color scale
peak_max_2c <- quantile(heatmap_long[n_peaks > 0]$n_peaks, 0.95)
heatmap_long[, n_peaks_capped := pmin(n_peaks, peak_max_2c)]

topX_genes <- gene_order[1:20]

heatmap_topX <- heatmap_long[target_gene %in% topX_genes]
heatmap_topX[, target_gene := factor(target_gene, levels = rev(topX_genes))]

# Add n_TFs_binding to heatmap_topX
n_tfs_col <- summary_dt[
  n_peaks > 0,
  .(n_TFs_binding = uniqueN(TF)),
  by = target_gene
]
heatmap_topX <- merge(heatmap_topX, n_tfs_col, by = "target_gene", all.x = TRUE)
heatmap_topX[is.na(n_TFs_binding), n_TFs_binding := 0]

# Re-apply factor ordering after merge
heatmap_topX[, TF          := factor(TF,          levels = tf_order)]
heatmap_topX[, target_gene := factor(target_gene, levels = rev(topX_genes))]

# Get one row per gene for the label (avoid duplicates per TF)
label_dt <- unique(heatmap_topX[, .(target_gene, n_TFs_binding)])

p2c <- ggplot(heatmap_topX, aes(x = TF, y = target_gene)) +
  geom_tile(
    data      = heatmap_topX[n_peaks == 0],
    fill      = "grey92", color = "grey75", linewidth = 0.2
  ) +
  geom_tile(
    data      = heatmap_topX[n_peaks > 0],
    aes(fill  = n_peaks_capped), color = "grey75", linewidth = 0.2
  ) +
  # N TFs label on the right
  geom_text(
    data  = label_dt,
    aes(x = length(tf_order) + 0.8, y = target_gene, label = n_TFs_binding),
    size  = 3,
    hjust = 0.5,
    color = "grey20",
    inherit.aes = FALSE
  ) +  # Column header for the n_TFs column
  annotate(
    "text",
    x     = length(tf_order) + 0.8,
    y     = length(topX_genes) + 0.8,   # just above the top row
    label = "# TF",
    size  = 3.2,
    hjust = 0.5,
    fontface = "bold",
    color = "grey20"
  ) +
  scale_fill_viridis(
    option    = "plasma",
    direction = -1,
    name      = "N peaks",
    limits    = c(1, peak_max_2c),
    breaks    = pretty(c(1, peak_max_2c), n = 4),
    labels    = function(x) ifelse(x == peak_max_2c,
                                   paste0(">", round(peak_max_2c)),
                                   round(x))
  ) +
  # Expand x axis to make room for the label column
  scale_x_discrete(expand = expansion(add = c(0.5, 1.8))) +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.2))) +  # top padding for header
  labs(
    title    = "Promoter ChIP-seq peaks per TF–gene pair",
    subtitle = paste0(
      "Genes ordered by number of TFs with binding evidence  |  ReMap 2022\n",
      "\u25c7 Light grey = no peaks detected  ",
      "\u25c7 Right column = No. of TFs with binding evidence"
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
p2c

ggsave(
  "outputs/3_TF/CHIP-seq/REMAP2c_TF_gene_peaks_heatmap.png",
  p2c, width = 6, height = 6, dpi = 300
)

# VIZ 3. ChIPseeker genomic distribution plots


# 3a. Pie chart of genomic annotation categories
plotAnnoPie(peakAnno)

# 3b. Bar chart version (cleaner for publications)
plotAnnoBar(peakAnno)

# 3c. Distance to TSS distribution
plotDistToTSS(peakAnno,
              title = "Distribution of peaks relative to TSS")

# Save ChIPseeker plots to PDF
pdf("outputs/3_TF/CHIP-seq/REMAP3_ChIPseeker_genomic_distribution.pdf", width = 8, height = 6)
plotAnnoPie(peakAnno)
plotAnnoBar(peakAnno)
plotDistToTSS(peakAnno)
dev.off()


