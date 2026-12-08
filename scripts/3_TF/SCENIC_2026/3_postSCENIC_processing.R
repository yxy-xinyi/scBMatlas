library(reticulate)
library(data.table)

use_python("/usr/bin/python3")    # py_config()
os <- import("os")
py_run_string("r.os.environ['OMP_NUM_THREADS'] = '4'")
py_open <- import_builtins()$open
pickle <- import("pickle")
fd <- import("frozendict")

py_to_r(my_frozendict)# Extract Regulons for 5 runs
# Extract target genes ----
regTable_all = list()
for (iseed in c(11, 13, 17, 19, 23, 29, 31, 37, 41, 43)){
  file_conn <- py_open(paste0("outputs/3_TF/SCENIC_outputs/5runs/oupHSPC_downsamp_seed",iseed,".scenic.regulons.pkl"), "rb")
  data <- pickle$load(file_conn)
  file_conn$close()  # Close the file connection
  regTable = data.table()
  for(i in seq_along(data)){
    tmp = data[[i]]
    items <- reticulate::iterate(tmp$gene2weight$items())
    gene_weights <- setNames(
      as.numeric(sapply(items, `[[`, 2)),
      sapply(items, `[[`, 1)
    )
    targets = unlist(tmp$genes)
    tmp = data.table(regulon = tmp$name, TF = tmp$transcription_factor, 
                     score = tmp$score, nTargets = length(targets), # score: how significant the TF binding motif is enriched 
                     targets = targets, seed = iseed, geneWeights = gene_weights[targets])
    regTable = rbindlist(list(regTable, tmp))
  }
  regTable_all = rbindlist(list(regTable, regTable_all)) #unlist(strsplit(regTable[regulon == "STAT5A(+)"]$target, split="\\|"))
}

# Count targets per TF in each seed 
tf_seed_counts <- regTable_all[
, .(n_genes = uniqueN(targets)),
by = .(TF, seed)
]

tf_seed_counts[TF == "STAT5A"]

# Take target genes that appear in all three random seeds
regTable_all$TF_gene = paste0(regTable_all$TF,"_",regTable_all$targets)
keep = names(table(regTable_all$TF_gene)[table(regTable_all$TF_gene)>=8]) # 2026 run is 5 outof9
regTable_all_keep = regTable_all[TF_gene %in% keep]
tmp = unique(regTable_all_keep$TF_gene)
regMap_new = data.table(TF = tstrsplit(tmp, "_")[[1]], targets = tstrsplit(tmp, "_")[[2]])

fwrite(regMap_new, file = "outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10.txt")

# aggregate the scores across runs 
regTable_summary <- regTable_all_keep[, .(
  geneWeights = median(geneWeights)
), by = .(TF, targets)]
fwrite(regTable_summary, file = "outputs/3_TF/SCENIC_outputs/regulon_target_map_8outof10_withWeights.txt")

## Extract target genes (old runs)----
# regTable_all_old = list()
# for (iseed in c(54321, 18112, 43872)){
#   file_conn <- py_open(paste0("outputs/SCENIC/oupHSPC_seed",iseed,"/oupHSPC_downsamp_panMye_seed",iseed,".scenic.regulons.pkl"), "rb")
#   data <- pickle$load(file_conn)
#   file_conn$close()  # Close the file connection
#   regTable = data.table()
#   for(i in seq_along(data)){
#     tmp = data[[i]]
#     tmp = data.table(regulon = tmp$name, TF = tmp$transcription_factor, 
#                      score = tmp$score, nTargets = length(unlist(tmp$genes)),
#                      targets = unlist(tmp$genes), seed = iseed)
#     regTable = rbindlist(list(regTable, tmp))
#   }
#   regTable_all_old = rbindlist(list(regTable, regTable_all_old)) #unlist(strsplit(regTable[regulon == "STAT5A(+)"]$target, split="\\|"))
# }
# # Take target genes that appear in all three random seeds
# regTable_all_old$TF_gene = paste0(regTable_all_old$TF,"_",regTable_all_old$targets)
# keep = names(table(regTable_all_old$TF_gene)[table(regTable_all_old$TF_gene)==3])
# regTable_all_old = regTable_all_old[TF_gene %in% keep]
# 
# regMap_old = unique(regTable_all_old[, .(TF, targets)])
# fwrite(regMap_old, file = "outputs/3_TF/SCENIC_outputs/regulon_target_map_old.txt")

regMap_old = fread("outputs/3_TF/SCENIC_outputs/regulon_target_map_old.txt")

# Check overlapping TFs
# Unique TF sets
tfs_old <- unique(regMap_old$TF)
tfs_new <- unique(regMap_new$TF)
# Number of TFs overlapping
overlap_tfs <- intersect(tfs_old, tfs_new)
print(c(length(overlap_tfs), length(tfs_old), length(tfs_new)))

# Calculate Jaccard...
# Build target sets per TF
old_sets <- regMap_old[TF %in% overlap_tfs, .(old_targets = list(unique(targets))), by = TF]
new_sets <- regMap_new[TF %in% overlap_tfs, .(new_targets = list(unique(targets))), by = TF]

# Join and compute Jaccard
jac_dt <- merge(old_sets, new_sets, by = "TF", all = FALSE)

jac_dt[, `:=`(
  n_old = lengths(old_targets),
  n_new = lengths(new_targets),
  n_intersect = mapply(function(a,b) length(intersect(a,b)), old_targets, new_targets),
  n_union     = mapply(function(a,b) length(union(a,b)),     old_targets, new_targets)
)]

jac_dt[, jaccard := fifelse(n_union == 0, NA_real_, n_intersect / n_union)]

# Per-TF Jaccard table
jac_dt[, .(TF, n_old, n_new, n_intersect, n_union, jaccard)][order(-jaccard)]
jac_dt[, .(
  n_overlap_tfs = .N,
  mean_jaccard = mean(jaccard, na.rm = TRUE),
  median_jaccard = median(jaccard, na.rm = TRUE)
)]
jac_dt[TF %in% c("IRF7","STAT5A","ATF3","KLF6","GATA1","GATA2")]
jac_dt[TF %in% c("IRF5","STAT2","ATF4","ELF4","GATA1","GATA2")]
