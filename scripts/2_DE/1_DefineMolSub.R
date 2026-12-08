rm(list = ls())
library(Seurat)
library(data.table)
library(ggplot2)

colDisease = c("#E8D4C0", "#58D858", "#88A040", "#D8A0D8", 
               "#FF8C00", "#C84090", "#E04040", "#C85858",
               "#E6C820", "#4090E6", "#5070D8", "#3850C8", 
               "#00B8C8", "#303080", "#206880")
names(colDisease) = c("ctrl","BALLdn","MM","CMML",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")

colL3v2 = c("#dda0dd","#4682b4","#D85D7E","#556b2f","#008080",
            "#f4a460","#7b68ee","#87cefa")
names(colL3v2) = c("HSC","LMPP","MEP","CMP","GMP","EOBM","CLP","ProB")


axis_map <- data.table(
  celltype = c("HSC","LMPP","MEP","CMP","GMP","EOBM","CLP","ProB"),
  primitive = c( 1.5,  0.5,  0.1,  0.0,  0.0,  0.0,  0.0,  0.0),
  lymphoid  = c( 0.0,  0.1,  0.0,  0.0,  0.0,  0.0,  1.0,  1.0),
  myeloid   = c( 0.0,  0.0,  0.0,  1.5,  0.5,  0.1,  0.0,  0.0),
  erythroid = c( 0.5,  0.0,  1.5,  0.0,  0.0,  0.0,  0.0,  0.0)
)

# V1: without Mixed group ----
inpProp = fread("outputs/2_DE/seuHSPC_prop.txt") #outputs/25Nov2025/MyeLymSep/seuHSPC_prop.txt")
inpProp = inpProp[disease != "MM" & disease != "ctrl"]
inpPropCLR = dcast.data.table(inpProp, celltype~sample, value.var = "clr_prop")
inpPropCLR = as.matrix(data.frame(inpPropCLR[,-1],
                                  row.names = inpPropCLR$celltype, check.names = FALSE))

dt2 <- merge(inpProp, axis_map, by = "celltype")

dt2[, `:=`(
  primitive_score = raw_prop * primitive,
  lymphoid_score  = raw_prop * lymphoid,
  myeloid_score   = raw_prop * myeloid,
  erythroid_score   = raw_prop * erythroid
)]

axis_scores <- dt2[, .(
  primitive = sum(primitive_score),
  lymphoid  = sum(lymphoid_score),
  myeloid   = sum(myeloid_score),
  erythroid = sum(erythroid_score)
), by = .(sample, disease)]


axis_cols <- c("primitive", "lymphoid", "myeloid","erythroid")

axis_scores[, molgrp :=
              axis_cols[max.col(.SD, ties.method = "first")],
            .SDcols = axis_cols
]

# top axis label
axis_scores[, molgrp := axis_cols[max.col(.SD, ties.method = "first")],
            .SDcols = axis_cols]

axis_scores[, molgrp := fcase(
  molgrp == "primitive", "Prim",
  molgrp == "myeloid",   "Mye",
  molgrp == "lymphoid",  "Lym",
  molgrp == "erythroid",  "Ery",
  molgrp == "Mixed",  "Mixed")
]
axis_scores[, molgrp_dis := paste0(molgrp, ".",disease)]

axis_scores$disease5 = axis_scores$disease
axis_scores$disease5[which(axis_scores$disease %in% c("AML","pedAML","sAML","tAML"))] = "AML"
axis_scores$disease5[which(axis_scores$disease %in% c("aCML","bCML","clbcCML","cmbcCML", "lbcCML","mbcCML"))] = "CML"

axis_scores[, molgrp_dis5 := paste0(molgrp, ".",disease5)]


axis_scores[sample == "Penter23-MDS-MNA-8007"]

# add back axis score to inpProp
inpProp[axis_scores, molgrp := i.molgrp, on = "sample"]

# Prep for plotting
smeta <- unique(inpProp[, .(sample, disease, molgrp)])
setkey(smeta, sample)

mol_order <- c("Prim", "Mye", "Ery", "Lym")
colLin <- c("#9291C9","#44A1A0","#B56576","#7392B7") #C09BD8, #556b2f
names(colLin) <- mol_order
smeta[, molgrp := factor(molgrp, levels = mol_order)]

# get patient order 
patOrdrALL <- c()
for (g in levels(na.omit(smeta$molgrp))) {
  patList <- smeta[molgrp == g, sample]
  if (length(patList) == 0) next
  if (length(patList) == 1) {
    patOrdrALL <- c(patOrdrALL, patList)
  } else {
    hc <- hclust(dist(t(inpPropCLR[, patList, drop = FALSE])), method = "ward.D2")
    patOrdrALL <- c(patOrdrALL, hc$labels[hc$order])
  }
}

#smeta[, sample := factor(as.character(sample), levels = patOrdrALL)]
inpProp[, sample := factor(as.character(sample), levels = patOrdrALL)]

molstrip_y_start = 101; molstrip_y_end = 109; molstrip_y_text = 105
disstrip_y_start = 110; disstrip_y_end = 120; disstrip_y_text = 115


## per-sample disease strip (works even when diseases are mixed) 
annot_sample <- data.table(sample = patOrdrALL)
annot_sample[smeta, disease := i.disease, on = "sample"]
annot_sample[, x := seq_len(.N)]
annot_sample[, `:=`(start = x - 0.5, end = x + 0.5)]

## disease text annotation blocks (label contiguous disease runs) 
annot_disease <- copy(annot_sample)
annot_disease[, run := rleid(disease)]
annot_disease <- annot_disease[, .(
  start = min(start),
  end   = max(end),
  disease = disease[1],
  xmid = (min(start) + max(end))/2
), by = run]

## mol group text annotation blocks (label contiguous disease runs) 
annot_mol <- data.table(sample = patOrdrALL)
annot_mol[smeta, molgrp := molgrp, on = "sample"]
annot_mol[, x := seq_len(.N)]

annot_mol[, `:=`(
  start = x - 0.5,
  end   = x + 0.5,
  ymin  = molstrip_y_start, 
  ymax  = molstrip_y_end
)]

annot_mol_text <- copy(annot_mol)
annot_mol_text[, run := rleid(molgrp)]
annot_mol_text <- annot_mol_text[, .(
  start = min(start),
  end   = max(end),
  molgrp = molgrp[1],
  xmid = (min(start) + max(end))/2
), by = run]

hclust_segments <- function(hc) {
  n <- length(hc$order); m <- nrow(hc$merge)
  leaf_x <- integer(n); leaf_x[hc$order] <- seq_len(n)
  node_x <- numeric(m); node_h <- hc$height
  get_x <- function(i) if (i < 0) leaf_x[-i] else node_x[i]
  get_h <- function(i) if (i < 0) 0 else node_h[i]
  for (i in seq_len(m)) node_x[i] <- mean(c(get_x(hc$merge[i,1]), get_x(hc$merge[i,2])))
  segs <- vector("list", m*3L); k <- 1L
  for (i in seq_len(m)) {
    a <- hc$merge[i,1]; b <- hc$merge[i,2]
    xa <- get_x(a); xb <- get_x(b)
    ha <- get_h(a); hb <- get_h(b); hp <- node_h[i]
    segs[[k]] <- data.frame(x=xa,y=ha,xend=xa,yend=hp); k <- k+1L
    segs[[k]] <- data.frame(x=xb,y=hb,xend=xb,yend=hp); k <- k+1L
    segs[[k]] <- data.frame(x=min(xa,xb),y=hp,xend=max(xa,xb),yend=hp); k <- k+1L
  }
  do.call(rbind, segs)
}

# build dendrogram per molgrp block and place them in global x coordinates
seg_list <- list()

for (g in levels(na.omit(smeta$molgrp))) {
  patList <- smeta[molgrp == g, sample]
  patList <- patList[patList %in% patOrdrALL]
  
  if (length(patList) <= 1) next
  
  hc <- hclust(dist(t(inpPropCLR[, patList, drop = FALSE])), method = "ward.D2")
  seg_g <- as.data.table(hclust_segments(hc))
  
  # map local dendrogram x (1..k, continuous) -> global x positions (in patOrdrALL)
  leaf_global <- match(hc$labels[hc$order], patOrdrALL)
  k <- length(leaf_global)
  
  f <- approxfun(x = seq_len(k), y = leaf_global, method = "linear", rule = 2)
  seg_g[, `:=`(x = f(x), xend = f(xend))]
  
  # lift dendrogram above strip
  seg_g[, `:=`(y = 5*y + disstrip_y_end, yend = 5*yend + disstrip_y_end)]
  
  seg_list[[g]] <- seg_g
}

seg <- rbindlist(seg_list, fill = TRUE)

# sanity check
stopifnot(all(c("x","y","xend","yend") %in% names(seg)))

p1 <- ggplot() +
  
  ## Plot prop
  geom_col(data = inpProp,
           aes(sample, 100*raw_prop, fill = celltype)) +
  ## molecular lineage strip
  geom_rect(data = annot_mol,
            aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax),
            fill = colLin[as.character(annot_mol$molgrp)]) +
  
  ## disease strip
  geom_rect(data = annot_sample,
            aes(xmin = start, xmax = end, ymin = disstrip_y_start, ymax = disstrip_y_end),
            fill = colDisease[as.character(annot_sample$disease)]) +
  
  # Text
  geom_text(data = annot_mol_text,
            aes(x = xmid, y = molstrip_y_text, label = molgrp),
            size = 6) +
  geom_text(data = annot_disease,
            aes(x = xmid, y = disstrip_y_text, label = disease),
            size = 3, angle = 90) +
  
  scale_x_discrete(limits = patOrdrALL, drop = FALSE) +  
  scale_fill_manual(values = colL3v2) +
  theme_classic(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        axis.ticks.x = element_blank()) +
  scale_y_continuous("Celltype Proportion",
                     breaks = c(0,20,40,60,80,100),
                     limits = c(0, NA),
                     expand = c(0, 3))  +
  
  geom_segment(data = seg,
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 1) 

save(inpProp, annot_mol, annot_mol_text, annot_sample, annot_disease,
     seg, patOrdrALL, file = "outputs/2_DE/HSPC_propDendro.RData")

p1
ggsave(p1, height = 12, width = 18, file = "outputs/2_DE/HSPC_propDendro.png")



inpProp[axis_scores, molgrp_dis5 := i.molgrp_dis5, on = "sample"]

# TABLE1 ----
dt = inpProp
# remove EOBM singleton from Ery.AML
dt <- dt[sample != "Lasry23-pedAML-F13-AML055"]
overall_summary <- dt[, .(
  mean_prop = mean(raw_prop)   # equal sample weighting
), by = .(molgrp_dis5, celltype)]

overall_top3 <- overall_summary[
  order(molgrp_dis5, -mean_prop)
][
  , head(.SD, 3), by = molgrp_dis5
]

overall_top3[, rank := seq_len(.N), by = molgrp_dis5]

overall_top3_wide <- dcast(
  overall_top3,
  molgrp_dis5 ~ rank,
  value.var = c("celltype", "mean_prop")
)
overall_top3_wide
nsamp <- dt[, .(n_sample = uniqueN(sample)), by = molgrp_dis5]
overall_top3_wide <- nsamp[overall_top3_wide, on = "molgrp_dis5"]

# rename singleton "Lasry23-pedAML-F13-AML055" to EOBM.AML
inpProp[sample == "Lasry23-pedAML-F13-AML055"]
inpProp[sample == "Lasry23-pedAML-F13-AML055", molgrp_dis5 := "EOBM.AML"]
fwrite(inpProp,file = "outputs/2_DE/MolSubMap_Prop.txt")
fwrite(overall_top3_wide, file = "outputs/2_DE/MolGrp_CT_of_interest.txt")



# [BACKUP] Adding MM ----
inpProp = fread("outputs/2_DE/seuHSPC_prop.txt")
inpProp = inpProp[disease != "ctrl"]
inpPropCLR = dcast.data.table(inpProp, celltype~sample, value.var = "clr_prop")
inpPropCLR = as.matrix(data.frame(inpPropCLR[,-1],
                                  row.names = inpPropCLR$celltype, check.names = FALSE))


dt2 <- merge(inpProp, axis_map, by = "celltype")

dt2[, `:=`(
  primitive_score = raw_prop * primitive,
  lymphoid_score  = raw_prop * lymphoid,
  myeloid_score   = raw_prop * myeloid,
  erythroid_score   = raw_prop * erythroid
)]

axis_scores <- dt2[, .(
  primitive = sum(primitive_score),
  lymphoid  = sum(lymphoid_score),
  myeloid   = sum(myeloid_score),
  erythroid = sum(erythroid_score)
), by = .(sample, disease)]


axis_cols <- c("primitive", "lymphoid", "myeloid","erythroid")

axis_scores[, molgrp :=
              axis_cols[max.col(.SD, ties.method = "first")],
            .SDcols = axis_cols
]

# top axis label
axis_scores[, molgrp := axis_cols[max.col(.SD, ties.method = "first")],
            .SDcols = axis_cols]

axis_scores[, molgrp := fcase(
  molgrp == "primitive", "Prim",
  molgrp == "myeloid",   "Mye",
  molgrp == "lymphoid",  "Lym",
  molgrp == "erythroid",  "Ery",
  molgrp == "Mixed",  "Mixed")
]
axis_scores[, molgrp_dis := paste0(molgrp, ".",disease)]

axis_scores$disease5 = axis_scores$disease
axis_scores$disease5[which(axis_scores$disease %in% c("AML","pedAML","sAML","tAML"))] = "AML"
axis_scores$disease5[which(axis_scores$disease %in% c("aCML","bCML","clbcCML","cmbcCML", "lbcCML","mbcCML"))] = "CML"

axis_scores[, molgrp_dis5 := paste0(molgrp, ".",disease5)]


axis_scores[sample == "Penter23-MDS-MNA-8007"]

# add back axis score to inpProp
inpProp[axis_scores, molgrp := i.molgrp, on = "sample"]

# Prep for plotting
smeta <- unique(inpProp[, .(sample, disease, molgrp)])
setkey(smeta, sample)

mol_order <- c("Prim", "Mye", "Ery", "Lym")
colLin <- c("#9291C9","#44A1A0","#B56576","#7392B7") #C09BD8, #556b2f
names(colLin) <- mol_order
smeta[, molgrp := factor(molgrp, levels = mol_order)]

# get patient order 
patOrdrALL <- c()
for (g in levels(na.omit(smeta$molgrp))) {
  patList <- smeta[molgrp == g, sample]
  if (length(patList) == 0) next
  if (length(patList) == 1) {
    patOrdrALL <- c(patOrdrALL, patList)
  } else {
    hc <- hclust(dist(t(inpPropCLR[, patList, drop = FALSE])), method = "ward.D2")
    patOrdrALL <- c(patOrdrALL, hc$labels[hc$order])
  }
}

#smeta[, sample := factor(as.character(sample), levels = patOrdrALL)]
inpProp[, sample := factor(as.character(sample), levels = patOrdrALL)]

molstrip_y_start = 101; molstrip_y_end = 109; molstrip_y_text = 105
disstrip_y_start = 110; disstrip_y_end = 120; disstrip_y_text = 115


## per-sample disease strip (works even when diseases are mixed) 
annot_sample <- data.table(sample = patOrdrALL)
annot_sample[smeta, disease := i.disease, on = "sample"]
annot_sample[, x := seq_len(.N)]
annot_sample[, `:=`(start = x - 0.5, end = x + 0.5)]

## disease text annotation blocks (label contiguous disease runs) 
annot_disease <- copy(annot_sample)
annot_disease[, run := rleid(disease)]
annot_disease <- annot_disease[, .(
  start = min(start),
  end   = max(end),
  disease = disease[1],
  xmid = (min(start) + max(end))/2
), by = run]

## mol group text annotation blocks (label contiguous disease runs) 
annot_mol <- data.table(sample = patOrdrALL)
annot_mol[smeta, molgrp := molgrp, on = "sample"]
annot_mol[, x := seq_len(.N)]

annot_mol[, `:=`(
  start = x - 0.5,
  end   = x + 0.5,
  ymin  = molstrip_y_start, 
  ymax  = molstrip_y_end
)]

annot_mol_text <- copy(annot_mol)
annot_mol_text[, run := rleid(molgrp)]
annot_mol_text <- annot_mol_text[, .(
  start = min(start),
  end   = max(end),
  molgrp = molgrp[1],
  xmid = (min(start) + max(end))/2
), by = run]

# build dendrogram per molgrp block and place them in global x coordinates
seg_list <- list()

for (g in levels(na.omit(smeta$molgrp))) {
  patList <- smeta[molgrp == g, sample]
  patList <- patList[patList %in% patOrdrALL]
  
  if (length(patList) <= 1) next
  
  hc <- hclust(dist(t(inpPropCLR[, patList, drop = FALSE])), method = "ward.D2")
  seg_g <- as.data.table(hclust_segments(hc))
  
  # map local dendrogram x (1..k, continuous) -> global x positions (in patOrdrALL)
  leaf_global <- match(hc$labels[hc$order], patOrdrALL)
  k <- length(leaf_global)
  
  f <- approxfun(x = seq_len(k), y = leaf_global, method = "linear", rule = 2)
  seg_g[, `:=`(x = f(x), xend = f(xend))]
  
  # lift dendrogram above strip
  seg_g[, `:=`(y = 5*y + disstrip_y_end, yend = 5*yend + disstrip_y_end)]
  
  seg_list[[g]] <- seg_g
}

seg <- rbindlist(seg_list, fill = TRUE)

# sanity check
stopifnot(all(c("x","y","xend","yend") %in% names(seg)))

p2 <- ggplot() +
  
  ## Plot prop
  geom_col(data = inpProp,
           aes(sample, 100*raw_prop, fill = celltype)) +
  ## molecular lineage strip
  geom_rect(data = annot_mol,
            aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax),
            fill = colLin[as.character(annot_mol$molgrp)]) +
  
  ## disease strip
  geom_rect(data = annot_sample,
            aes(xmin = start, xmax = end, ymin = disstrip_y_start, ymax = disstrip_y_end),
            fill = colDisease[as.character(annot_sample$disease)]) +
  
  # Text
  geom_text(data = annot_mol_text,
            aes(x = xmid, y = molstrip_y_text, label = molgrp),
            size = 6) +
  geom_text(data = annot_disease,
            aes(x = xmid, y = disstrip_y_text, label = disease),
            size = 3, angle = 90) +
  
  scale_x_discrete(limits = patOrdrALL, drop = FALSE) +  
  scale_fill_manual(values = colL3v2) +
  theme_classic(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        axis.ticks.x = element_blank()) +
  scale_y_continuous("Celltype Proportion",
                     breaks = c(0,20,40,60,80,100),
                     limits = c(0, NA),
                     expand = c(0, 3))  +
  
  geom_segment(data = seg,
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 1) 

ggsave(p2, height = 12, width = 18, file = "outputs/2_DE/HSPC_propDendro_wMM.png")
