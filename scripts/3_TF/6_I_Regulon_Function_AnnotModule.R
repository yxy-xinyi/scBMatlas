# Adapted from MolSub/RegNet_May_scripts/I_Regulon_Function_AnnotModule.R

# pathway annotation for the identified TF modules
library(Seurat)
library(data.table)
library(AUCell)
library(patchwork)
library(ggplot2)
library(clusterProfiler)
set.seed(123)

# input
coi = "HSC"
inpReg = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")
MODULE_MAP <- c(
  SPI1  = "Myelopoiesis", CEBPA = "Myelopoiesis",
  CEBPB = "Myelopoiesis", CEBPD = "Myelopoiesis",
  ELF4  = "Myelopoiesis",
  JUNB  = "Stress_Response", KLF2  = "Stress_Response",
  KLF6  = "Stress_Response", STAT6 = "Stress_Response", 
  ATF4  = "Stress_Response", 
  IRF7  = "TypeI_IFN", STAT1 = "TypeI_IFN",   
  IRF2  = "TypeI_IFN", 
  FLI1  = "Stemness", GATA2 = "Stemness"
)

MODULE_COLOURS <- c(
  Myelopoiesis = "#4E79A7",
  Stress_Response = "#F28E2B",
  TypeI_IFN    = "#E15759",
  Stemness ="#76B7B2"
)

TF_info_list = list(map = MODULE_MAP,
                    col_code = MODULE_COLOURS)
saveRDS(TF_info_list, file = "outputs/3_TF/RegNet_May/TF_info_list.rds")

# bioplanet pid hallmark reactome 
inpGS_lst = list()
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Hallmark_h.all.v2024.1.Hs.symbols.gmt")
inpGS$gs = "HALLMARK"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$hallmark = inpGS
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Pid_gene_set_library_crisp.gmt")
inpGS$gs = "PID"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$pid = inpGS
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/Reactome_Pathways_2024_enrichr.txt")
inpGS$gs = "REACTOME"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$reactome = inpGS
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/BioPlanet_2019_enrichr.txt")
inpGS$gs = "BIOPLANET"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$bioplanet = inpGS

# KEGG 
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/KEGG_MEDICUS_c2.cp.kegg_medicus.v2024.1.Hs.symbols.gmt")
inpGS$gs = "KEGG"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$kegg = inpGS
# TFT
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/TFT_c3.tft.gtrd.v2024.1.Hs.symbols.gmt")
inpGS$gs = "TFT"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$tft = inpGS
# GOBP
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/GO_Biological_Process_2025_enrichr.txt")
inpGS$gs = "GOBP"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$gobp = inpGS
# GOCC
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/GO_Cellular_Component_2025_enrichr.txt")
inpGS$gs = "GOCC"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$gocc = inpGS
# GOMF
inpGS = read.gmt("inputs/GSEA/FinalGeneSets/GO_Molecular_Function_2025_enrichr.txt")
inpGS$gs = "GOMF"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$gomf = inpGS

inpGS = read.gmt("inputs/GSEA/FinalGeneSets/LeukSigCurated.gmt")
inpGS$gs = "LEUKSIG"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$leuksig = inpGS

inpGS = fread("inputs/GSEA/long_format/geneset_refatlas_linmarker.txt")# Lineage markers 
inpGS$gs_name = paste0("LINEAGE_",inpGS$gs_name)
inpGS$gs = "LINEAGE"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$lineage = inpGS
inpGS = fread("inputs/GSEA/long_format/geneset_refatlas_ctmarker.txt")# cell type markers 
inpGS$gs_name = paste0("CELLTYPE_",inpGS$gs_name)
inpGS$gs = "CELLTYPE"; colnames(inpGS) = c("gs_name","gene_symbol","gs")
inpGS_lst$celltype = inpGS

# =============================================================================
# annotate_module_functions()
#
# PURPOSE
#   For each TF of interest (defined in MODULE_MAP), characterise the
#   biological processes enriched among its regulatory targets, then
#   visualise functional similarity / distinctiveness across TFs, grouped
#   and colour-coded by module.
#
# INPUTS
#   inpGS_lst      : named list of data.tables, each with columns
#                    c("gs_name", "gene_symbol", "gs").
#                    "gs" is the collection label (e.g. "Hallmarks", "GO_BP").
#   inpReg         : data.table / data.frame with columns
#                    c("TF", "targets", "geneWeights").
#   MODULE_MAP     : named character vector — names = TF symbols,
#                    values = module labels.
#   MODULE_COLOURS : named character vector — names = module labels,
#                    values = hex colour codes.
#   top_n_targets  : integer. Number of top targets per TF ranked by
#                    geneWeights (descending). Default 500.



# OUTPUT
#   A named list:
#     $enrichment_results  : combined data.table of enrichment hits across
#                            all TFs (columns include TF, module, ID,
#                            Description, GeneRatio, BgRatio, pvalue,
#                            p.adjust, geneID, Count, gs_collection).
# =============================================================================
run_module_enrichment <- function(
    inpGS_lst,
    inpReg,
    MODULE_MAP,
    top_n_targets = 500
) {
  
  # ── 0. Dependencies ─────────────────────────────────────────────────────────
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(data.table)
    library(dplyr)
    library(ggplot2)
    library(ggdendro)
    library(patchwork)
    library(tibble)
  })
  
  # ── 1. Prepare gene set table ────────────────────────────────────────────────
  # Combine all collections in inpGS_lst into one data.table,
  # then optionally filter to the requested "gs" collections.
  #
  # inpGS_lst is a list of data.tables each with:
  #   gs_name     — pathway / term identifier used by enricher() as TERM2GENE col 1
  #   gene_symbol — gene identifier used by enricher() as TERM2GENE col 2
  #   gs          — collection label (e.g. "Hallmarks")
  
  gs_combined <- rbindlist(inpGS_lst, use.names = TRUE, fill = TRUE)
  
  
  # TERM2GENE for enricher(): two-column data.frame (term, gene)
  TERM2GENE <- gs_combined[, .(gs_name, gene_symbol)]
  
  # Keep a lookup of term → collection for downstream annotation
  term_collection_map <- unique(gs_combined[, .(gs_name, gs)])
  
  # ── 2. Background universe ───────────────────────────────────────────────────
  universe <- unique(inpReg$targets)
  
  # ── 3. Per-TF enrichment ─────────────────────────────────────────────────────
  # For each TF in MODULE_MAP:
  #   a) Subset inpReg to rows where TF matches.
  #   b) Rank targets by geneWeights descending; take top_n_targets (or all).
  #   c) Run enricher() using the reference code pattern provided.
  #   d) Collect significant results.
  
  tfs_of_interest <- names(MODULE_MAP)
  
  enrich_list <- lapply(tfs_of_interest, function(tf) {
    
    # Subset regulatory network to this TF
    tf_reg <- inpReg[inpReg$TF == tf, ]
    
    if (nrow(tf_reg) == 0) {
      message(sprintf("  [SKIP] %s — no entries in inpReg.", tf))
      return(NULL)
    }
    
    # Rank by geneWeights descending; take top_n_targets
    tf_reg <- tf_reg[order(tf_reg$geneWeights, decreasing = TRUE), ]
    gene_set <- unique(tf_reg$targets)[seq_len(min(top_n_targets,
                                                   length(unique(tf_reg$targets))))]
    
    # Run enrichment
    oup <- tryCatch(
      clusterProfiler::enricher(
        gene         = gene_set,
        universe     = universe,
        TERM2GENE    = TERM2GENE,
        maxGSSize    = 2000,
        minGSSize    = 20,
        pvalueCutoff = 0.05          # retain only FDR < 0.05
      ),
      error = function(e) {
        message(sprintf("  [ERROR] %s enrichment failed: %s", tf, e$message))
        return(NULL)
      }
    )
    
    if (is.null(oup) || nrow(as.data.frame(oup)) == 0) {
      message(sprintf("  [INFO] %s — no significant enrichment.", tf))
      return(NULL)
    }
    
    result <- as.data.table(oup@result)
    result[, TF     := tf]
    result[, module := MODULE_MAP[tf]]
    result
  })
  
  # Combine all TF enrichment results
  enrich_all <- rbindlist(Filter(Negate(is.null), enrich_list), fill = TRUE)
  
  if (nrow(enrich_all) == 0)
    stop("No significant enrichment found for any TF. Consider relaxing pvalueCutoff or checking gene symbol format.")
  
  # Annotate with gene set collection
  enrich_all <- merge(enrich_all, term_collection_map,
                      by.x = "ID", by.y = "gs_name", all.x = TRUE)
  setnames(enrich_all, "gs", "gs_collection")
  
  message(sprintf("  [DONE] %d significant TF x term pairs across %d TFs.",
                  nrow(enrich_all), length(unique(enrich_all$TF))))
  
  enrich_all
}

enrich_all <- run_module_enrichment(inpGS_lst, inpReg, MODULE_MAP, top_n_targets = 500)
saveRDS(enrich_all, "outputs/3_TF/Regulon_Modules/enrich_all.rds")



# 3. Name shortening ----
#    Generic GO-id strip is applied first (inside build), so write keys WITHOUT
#    the trailing (GO:...). Auto fallback handles the bulk; explicit map wins.

auto_short <- function(x, maxlen = 34) {
  x <- sub("^\\[([A-Z])[A-Z]*\\] ", "[\\1] ", x)        # simplify collection prefix
  x <- sub(" \\(GO:[0-9]+\\)$", "", x)     # drop GO id
  ifelse(nchar(x) > maxlen, paste0(substr(x, 1, maxlen - 1), "\u2026"), x)
}


label_rename <- c(
  # --- Myelopoiesis ---
  "[HALLMARK] COMPLEMENT"                                            = "[H] Complement",
  "[REACTOME] ROS and RNS Production in Phagocytes"                   = "[R] ROS/RNS in Phagocytes",
  "[REACTOME] Transcriptional Regulation of Granulopoiesis"          = "[R] Granulopoiesis (TF reg.)",
  "[GOBP] Defense Response to Gram-negative Bacterium"                = "[G] Defense: Gram-neg Bact.",
  "[REACTOME] Chondroitin Sulfate Dermatan Sulfate Metabolism"       = "[R] CS/DS Metabolism",
  # --- Stress ---
  "[HALLMARK] TNFA_SIGNALING_VIA_NFKB"                               = "[H] TNFa via NFKB",
  "[HALLMARK] UNFOLDED_PROTEIN_RESPONSE"                             = "[H] Unfolded Protein Response",
  "[REACTOME] Generation of Second Messenger Molecules"              = "[R] 2nd Messenger Generation",
  "[REACTOME] PERK Regulates Gene Expression"                        = "[G] PERK Regulates GEX",
  "[GOBP] Positive Regulation of Response to Endoplasmic Reticulum Stress" = "[G] ER Stress Response",
  "[GOBP] Positive Regulation of Smooth Muscle Cell Proliferation" = "[G] Smooth Muscle Cell Prolif.",
  "[GOBP] Regulation of Intracellular Signal Transduction"           = "[G] Reg. Intracellular Signaling",
  # --- IFN ---
  "[HALLMARK] INTERFERON_ALPHA_RESPONSE"                             = "[H] IFNa Response",
  "[REACTOME] Interferon Alpha Beta Signaling"                       = "[R] IFNa/b Signaling",
  "[GOBP] Negative Regulation of Viral Genome Replication"           = "[G] Neg. Reg. Viral Replication",
  "[GOBP] Antigen Processing and Presentation of Exogenous Peptide Antigen" = "[G] Antigen process./present. (exog.)",
  # --- Stemness ---
  "[REACTOME] RHO GTPases Activate WASPs and WAVEs"                  = "[R] RHO GTPase on WASP/WAVE",
  "[GOBP] Actin Polymerization or Depolymerization"                  = "[G] Actin (De)polymerization",
  "[REACTOME] Platelet Calcium Homeostasis"                          = "[R] Platelet Calcium Homeostasis",
  "[GOBP] Positive Regulation of Calcium Ion Transport"              = "[G] Calcium Ion Transport"
)

# 4. row_order (top-to-bottom display order), then remap to shortened labels ----

row_order <- list(
  Myelopoiesis = c(
    "[HALLMARK] COMPLEMENT",
    "[REACTOME] ROS and RNS Production in Phagocytes",
    "[GOBP] Myeloid Cell Development (GO:0061515)",
    "[REACTOME] Transcriptional Regulation of Granulopoiesis",
    "[CELLTYPE] CMP",
    "[CELLTYPE] CD14Mono",
    "[REACTOME] Antimicrobial Peptides",
    "[GOBP] Defense Response to Gram-negative Bacterium (GO:0050829)",
    "[REACTOME] Chondroitin Sulfate Dermatan Sulfate Metabolism"
  ),
  Stress_Response = c(
    "[HALLMARK] TNFA_SIGNALING_VIA_NFKB",
    "[REACTOME] Signal Transduction",
    "[CELLTYPE] CD4Mem",
    "[HALLMARK] UNFOLDED_PROTEIN_RESPONSE",
    "[REACTOME] Generation of Second Messenger Molecules",
    "[REACTOME] Regulation of Signaling by CBL",
    "[GOBP] Cellular Response to Ketone (GO:1901655)",
    "[REACTOME] G-protein Beta Gamma Signalling",
    "[GOBP] Regulation of Intracellular Signal Transduction (GO:1902531)",
    "[GOBP] Leukocyte Cell-Cell Adhesion (GO:0007159)",
    "[REACTOME] PERK Regulates Gene Expression",
    "[GOBP] Positive Regulation of Response to Endoplasmic Reticulum Stress (GO:1905898)",
    "[GOBP] Positive Regulation of Smooth Muscle Cell Proliferation (GO:0048661)",
    "[CELLTYPE] CLP"
  ),
  Type_I_IFN = c(
    "[HALLMARK] ALLOGRAFT_REJECTION",
    "[HALLMARK] INTERFERON_ALPHA_RESPONSE",
    "[REACTOME] Interferon Alpha Beta Signaling",
    "[GOBP] Negative Regulation of Viral Genome Replication (GO:0045071)",
    "[GOBP] Negative Regulation of Viral Process (GO:0048525)",
    "[GOBP] Antigen Processing and Presentation of Exogenous Peptide Antigen (GO:0002478)",
    "[CELLTYPE] gdT"
  ),
  Stemness = c(
    "[HALLMARK] APICAL_JUNCTION",
    "[REACTOME] RHO GTPases Activate WASPs and WAVEs",
    "[GOBP] Actin Polymerization or Depolymerization (GO:0008154)",
    "[HALLMARK] COAGULATION",
    "[REACTOME] Platelet Calcium Homeostasis",
    "[GOBP] Positive Regulation of Calcium Ion Transport (GO:0051928)",
    "[GOBP] Regulation of Potassium Ion Transport (GO:0043266)",
    "[CELLTYPE] Platelet",
    "[CELLTYPE] EOBM"
  )
)

# Remap row_order keys the same way labels will be transformed in build,
# so requested order stays aligned with the matrix rownames.
remap_label <- function(v) {
  v <- sub(" \\(GO:[0-9]+\\)$", "", v)                       # generic GO strip
  v <- ifelse(v %chin% names(label_rename), label_rename[v], v)   # explicit map
  v <- sub("^\\[([A-Z])[A-Z]*\\] ", "[\\1] ", v)  
}
row_order <- lapply(row_order, remap_label)
saveRDS(row_order, "outputs/3_TF/Regulon_Modules/row_order.rds")


# 5. Build the portable, plot-ready bundle ----

build_heatmap_bundle <- function(
    enrich_all, MODULE_MAP, MODULE_COLOURS,
    gs_filter, top_n_terms, min_gene_count, padj_cutoff, fdr_cap,
    row_order = NULL, label_rename = NULL, title = NULL
) {
  tfs <- names(MODULE_MAP)
  pe  <- if (!is.null(gs_filter)) enrich_all[gs_collection %in% gs_filter] else copy(enrich_all)
  
  pe[, Description_label := fifelse(
    grepl("^HALLMARK_", Description, ignore.case = TRUE),
    paste0("[HALLMARK] ", sub("^HALLMARK_", "", Description, ignore.case = TRUE)),
    fifelse(grepl("^CELLTYPE_", Description, ignore.case = TRUE),
            paste0("[CELLTYPE] ", sub("^CELLTYPE_", "", Description, ignore.case = TRUE)),
            paste0("[", gs_collection, "] ", Description)))]

  
  # shortening: generic GO strip, then explicit map
  pe[, Description_label := sub(" \\(GO:[0-9]+\\)$", "", Description_label)]
  if (!is.null(label_rename))
    pe[Description_label %chin% names(label_rename),
       Description_label := label_rename[Description_label]]
  pe[, Description_label := sub("^\\[([A-Z])[A-Z]*\\] ", "[\\1] ", Description_label)]
  
  top <- pe[p.adjust < padj_cutoff & Count > min_gene_count][
    order(-FoldEnrichment), .SD[seq_len(min(top_n_terms, .N))],
    by = .(TF, gs_collection)]
  if (nrow(top) == 0) stop("No terms passed padj_cutoff / min_gene_count filters.")
  labs <- unique(top$Description_label)
  
  grid_dt <- CJ(TF = tfs, Description_label = labs)
  sig <- pe[Description_label %in% labs, .(TF, Description_label, p.adjust)]
  # collapse duplicate TF x label (best FDR) to keep dcast 1:1
  sig <- sig[, .(p.adjust = min(p.adjust)), by = .(TF, Description_label)]
  dt  <- merge(grid_dt, sig, by = c("TF", "Description_label"), all.x = TRUE)
  dt[, neglog10_fdr := pmin(-log10(p.adjust), fdr_cap)]
  
  m   <- dcast(dt, Description_label ~ TF, value.var = "neglog10_fdr", fill = NA)
  mat <- as.matrix(m[, -1, with = FALSE]); rownames(mat) <- m$Description_label
  mat <- mat[, tfs, drop = FALSE]
  
  row_split <- NULL
  if (!is.null(row_order)) {
    req   <- unlist(row_order, use.names = FALSE)
    valid <- intersect(req, rownames(mat))
    unl   <- setdiff(rownames(mat), valid)
    mat   <- mat[c(valid, unl), , drop = FALSE]
    row_split <- rep(names(lengths(row_order)), lengths(row_order))[req %in% rownames(mat)]
    if (length(unl)) row_split <- c(row_split, rep("Unlisted", length(unl)))
    row_split <- factor(row_split, levels = c(names(row_order), "Unlisted"))
  }
  
  col_split <- factor(MODULE_MAP[tfs], levels = unique(MODULE_MAP[tfs]))
  
  list(
    mat            = mat,
    row_split      = row_split,
    col_split      = col_split,
    module_vec     = MODULE_MAP[tfs],
    module_colours = MODULE_COLOURS,
    fdr_cap        = fdr_cap,
    title          = title %||% "Functional enrichment per TF"
  )
}

bundle <- build_heatmap_bundle(
  enrich_all, MODULE_MAP, MODULE_COLOURS,
  gs_filter      = c("HALLMARK", "REACTOME", "GOBP", "CELLTYPE"),
  top_n_terms    = 1,
  min_gene_count = 5,
  padj_cutoff    = 0.05,
  fdr_cap        = 5,
  row_order      = row_order,
  label_rename   = label_rename,
  title          = "TF-Regulon Functional Enrichment:\n Hallmark[H], Reactome[R] GOBP[G], Cell Type[C]"
)

saveRDS(bundle, "outputs/3_TF/Regulon_Modules/heatmap_bundle.rds")


library(ComplexHeatmap)
library(circlize)
library(grid)

hm_bundle <- readRDS("outputs/3_TF/Regulon_Modules/heatmap_bundle.rds")

heat_col <- colorRamp2(c(0, hm_bundle$fdr_cap/2, hm_bundle$fdr_cap),
                       c("white", "#F4A582", "#B03A2E"))

ht <- Heatmap(
  hm_bundle$mat,
  name    = paste0("-log10(FDR)\n(cap=", hm_bundle$fdr_cap, ")"),
  col     = heat_col,
  na_col  = "grey80",
  cluster_rows    = is.null(hm_bundle$row_split),   # fixed order if row_split supplied
  cluster_columns = FALSE,
  row_split    = hm_bundle$row_split,
  column_split = hm_bundle$col_split,
  row_names_side      = "right",
  row_names_gp        = gpar(fontsize = 9),
  column_names_rot    = 45,
  column_names_gp     = gpar(fontsize = 9, fontface = "bold"),
  top_annotation = HeatmapAnnotation(
    Module = hm_bundle$module_vec,
    col    = list(Module = hm_bundle$module_colours),
    annotation_name_side = "left"),
  rect_gp = gpar(col = "white", lwd = 0.8),
  heatmap_legend_param = list(
    at     = c(0, hm_bundle$fdr_cap/2, hm_bundle$fdr_cap),
    labels = c("0", as.character(hm_bundle$fdr_cap/2), paste0(">", hm_bundle$fdr_cap))),
  column_title    = hm_bundle$title,
  column_title_gp = gpar(fontsize = 11)
)

for (dev in c("png", "pdf")) {
  f <- sprintf("outputs/3_TF/Regulon_Modules/TFmodule_pathway_heatmap.%s", dev)
  if (dev == "png") png(f, width = 8, height = 10, units = "in", res = 300)
  else              pdf(f, width = 8, height = 10)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
       merge_legends = TRUE,align_heatmap_legend   = "heatmap_top",
       align_annotation_legend = "heatmap_top")
  dev.off()
}
