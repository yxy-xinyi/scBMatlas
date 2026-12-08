
# define some color palette
colCtype = c( "#dda0dd","#cd5c5c","#556b2f","#4682b4","#7b68ee","#f0e68c","#ff8c00","#87cefa","#ffff54",
              "#800000","#228b22",
              "#ffd700","#8b4513","#f4a460","#483d8b","#3cb371","#1e90ff","#00ced1","#9acd32","#0000ff",
              "#808000","#b03060","#daa520","#800080",
              "#008080","#00fa9a","#8fbc8f","#ba55d3","#afeeee","#deb887","#8a2be2","#dc143c","#ffc0cb","#000080",
              "#adff2f",
              "#964B02","#00ff00","#ff0000","#ffa07a","#ff1493","#ff00ff","#696969","#32cd32","#7fffd4")


# QC ----
checkQC <- function(inpUMIs, QCvals = c(1.2e3, 3e4, 5e2, 5e3, 15), plotpath){
  require(data.table)
  umi_lowlim = QCvals[1] # lower bound for cell nUMI cutoff
  umi_uplim =  QCvals[2] # upper bound for cell nUMI cutoff
  gene_dip =  QCvals[3] # lower bound for cell nGene cutoff
  gene_upp =  QCvals[4] # upper bound for cell nGene cutoff
  mt_perc =  QCvals[5] # mitochondria gene percentage cutoof 
  
  oupQCcell <- data.table(
    sampleID = colnames(inpUMIs),
    library = tstrsplit(colnames(inpUMIs), "_")[[1]],
    nUMI = colSums(inpUMIs),
    nGene = colSums(inpUMIs != 0),
    # percentage of mitochondria genes
    pctMT = colSums(inpUMIs[grep("^MT-", rownames(inpUMIs)),])) 
  oupQCcell$pctMT <- 100 * oupQCcell$pctMT / oupQCcell$nUMI
  return(oupQCcell)
}


plotQC <- function(oupQCcell, QCvals = c(1.2e3, 3e4, 5e2, 5e3, 15),
                   xlimMax1 = 21e3, xlimMax2 = 3e3, xlimMax3 = 20,
                   plotpath, StudyName, colLib = NULL){
  require(data.table)
  require(ggplot2)
  require(RColorBrewer)
  colGEX = c("grey85", brewer.pal(7, "Reds"))      # color for gene expression
  colCcy = c("black", "blue", "darkorange")        # color for cellcycle phase
  plotTheme <- theme_classic(base_size = 18)
  if(is.null(colLib)){
    colLib = colorRampPalette(brewer.pal(10, "Paired"))(uniqueN(oupQCcell$library))
  }
  
  umi_lowlim = QCvals[1] # lower bound for cell nUMI cutoff
  umi_uplim =  QCvals[2] # upper bound for cell nUMI cutoff
  gene_dip =  QCvals[3] # lower bound for cell nGene cutoff
  gene_upp =  QCvals[4] # upper bound for cell nGene cutoff
  mt_perc =  QCvals[5] # mitochondria gene percentage cutoff
  
  # Plot cell QC metrics (all output goes into images folder)
  p1 <- ggplot(oupQCcell, aes(nUMI, fill = library)) + 
    geom_histogram(binwidth = 100, color = "black") + xlim(c(0,xlimMax1)) + 
    geom_vline(xintercept = c(umi_lowlim,umi_uplim), color = "red", linetype = "dashed")+ 
    annotate("text", x=umi_lowlim, y=2000, label=umi_lowlim, angle=90, size=8, color="blue") +
    annotate("text", x=umi_uplim, y=2000, label=umi_uplim, angle=90, size=8, color="blue") +
    xlab("No. UMIs") + scale_fill_manual(values = colLib) + plotTheme
  p2 <- ggplot(oupQCcell, aes(nGene, fill = library)) + 
    geom_histogram(binwidth = 50, color = "black") + xlim(c(0,xlimMax2)) + 
    geom_vline(xintercept = c(gene_dip,gene_upp), color = "red", linetype = "dashed")+ 
    annotate("text", x=gene_dip, y=3000, label=gene_dip, angle=90, size=8, color="blue") +
    annotate("text", x=gene_upp, y=3000, label=gene_upp, angle=90, size=8, color="blue") +
    xlab("No. Detected Genes") + scale_fill_manual(values = colLib) + plotTheme
  p3 <- ggplot(oupQCcell, aes(pctMT, fill = library)) + 
    geom_histogram(binwidth = 0.5, color = "black") + xlim(c(0,xlimMax3)) + 
    geom_vline(xintercept = c(mt_perc), color = "red", linetype = "dashed")+ 
    annotate("text", x=mt_perc, y=5000, label=mt_perc, angle=90, size=8, color="blue") +
    xlab("Percentage MT Genes") + scale_fill_manual(values = colLib) + plotTheme
  ggsave(p1 + p2 + p3 + guide_area() + plot_layout(ncol = 1, guides = "collect"), 
         width = 12, height = 20, filename = paste0(plotpath, "/", StudyName, "_QC.png")) 
  return(p1 + p2 + p3)
}


applyQC <- function(inpUMIs, oupQCcell, QCvals = c(1.2e3, 3e4, 5e2, 5e3, 15),
                    removeZeroGene = TRUE){
  require(data.table)
  umi_lowlim = QCvals[1] # lower bound for cell nUMI cutoff
  umi_uplim =  QCvals[2] # upper bound for cell nUMI cutoff
  gene_dip =  QCvals[3] # lower bound for cell nGene cutoff
  gene_upp =  QCvals[4] # upper bound for cell nGene cutoff
  mt_perc =  QCvals[5] # mitochondria gene percentage cutoof 
  
  oupQCcell <- oupQCcell[nUMI > umi_lowlim] 
  oupQCcell <- oupQCcell[nUMI < umi_uplim]
  oupQCcell <- oupQCcell[nGene > gene_dip]
  oupQCcell <- oupQCcell[nGene < gene_upp]
  oupQCcell <- oupQCcell[pctMT < mt_perc]
  inpUMIs <- inpUMIs[, as.character(oupQCcell$sampleID)]
  
  if(removeZeroGene)
    inpUMIs <- inpUMIs[rowSums(inpUMIs) > 0, ]
  
  return(inpUMIs)
}

# Seurat Pipeline ----

# SeuSCTtoClust <- function(seu, nHVG = 3000, nDim = 50, res = 5, useCodingGene = TRUE,
#                           codingPath = "inputs/ensembl108hg_geneInfo.txt"){
#   
#   require(Seurat)
#   seu <- SCTransform(seu, method = "glmGamPoi", vst.flavor = "v2")
#   
#   if(useCodingGene){
#     coding_map <- fread(codingPath)
#     protein_coding <- coding_map[biotype == "protein_coding"]$geneName
#     
#     tmp = seu@assays[["SCT"]]@SCTModel.list[["model1"]]@feature.attributes
#     tmp = data.table(gene = rownames(tmp), tmp)
#     ptcd_tmp = tmp[gene %in% protein_coding]
#     ptcd_tmp = ptcd_tmp[order(-residual_variance)]
#     og_feature_attr = seu@assays[["SCT"]]@SCTModel.list[["model1"]]@feature.attributes
#     VariableFeatures(seu) <- ptcd_tmp$gene[1:nHVG]
#   }
#   
#   seu <- RunPCA(seu)
#   seu <- RunUMAP(seu, dims = 1:nDim)
#   seu <- FindNeighbors(seu, dims = 1:nDim)
#   seu <- FindClusters(seu, resolution = res)
#   
#   seu$cluster <- seu[[paste0("SCT_snn_res.", res)]]
#   Idents(seu) <- seu$cluster
#   
#   return(seu)
# }

# SeuLNtoClust <- function(seu, nHVG = 2000, nDim = 50, res = 2, useCodingGene = TRUE,
#                          codingPath = "inputs/ensembl108hg_geneInfo.txt"){
#   require(Seurat)
#   require(data.table)
#   seu <- NormalizeData(seu, verbose = FALSE)  
#   seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = nHVG,verbose = FALSE)
# 
#   if(useCodingGene){
#     coding_map <- fread(codingPath)
#     protein_coding <- coding_map[biotype == "protein_coding"]$geneName
#     
#     tmp = seu@assays[["RNA"]]@meta.features
#     tmp = data.table(gene = rownames(tmp), tmp)
#     ptcd_tmp = tmp[gene %in% protein_coding]
#     ptcd_tmp = ptcd_tmp[order(-vst.variance.standardized)]
#     VariableFeatures(seu) <- ptcd_tmp$gene[1:nHVG]
#   }
# 
#   seu <- ScaleData(seu, verbose = FALSE)  
#   seu <- RunPCA(seu, verbose = FALSE)
#   seu <- RunUMAP(seu, dims = 1:nDim, verbose = FALSE)
#   seu <- FindNeighbors(seu, dims = 1:nDim, verbose = FALSE)
#   seu <- FindClusters(seu, resolution = res, verbose = FALSE)
#   
#   seu$cluster <- seu[[paste0("RNA_snn_res.", res)]]
#   Idents(seu) <- seu$cluster
#   
#   return(seu)
# }

SeuSCTtoClust <- function(seu, nHVG = 3000, nDim = 50, res = 5){
  
  require(Seurat)
  
  seu <- SCTransform(seu, method = "glmGamPoi", vst.flavor = "v2", verbose = FALSE)
  seu@assays$RNA = NULL
  seu <- RunPCA(seu, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:nDim, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:nDim, verbose = FALSE)
  seu <- FindClusters(seu, resolution = res, verbose = FALSE)
  
  seu$cluster <- seu[[paste0("SCT_snn_res.", res)]]
  Idents(seu) <- seu$cluster
  
  return(seu)
}

SeuLNtoClust <- function(seu, nHVG = 2000, nDim = 50, res = 2){
  require(Seurat)
  require(data.table)

  seu <- NormalizeData(seu, verbose = FALSE)  
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = nHVG, verbose = FALSE)
  
  seu <- ScaleData(seu, verbose = FALSE)  
  seu <- RunPCA(seu, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:nDim, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:nDim, verbose = FALSE)
  seu <- FindClusters(seu, resolution = res, verbose = FALSE)
  
  seu$cluster <- seu[[paste0("RNA_snn_res.", res)]]
  Idents(seu) <- seu$cluster
  
  return(seu)
}

SeuLNtoPlot <- function(seu, nHVG = 2000, nDim = 50){
  require(Seurat)
  require(data.table)
  
  seu <- NormalizeData(seu, verbose = FALSE)  
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = nHVG, verbose = FALSE)
  
  seu <- ScaleData(seu, verbose = FALSE)  
  seu <- RunPCA(seu, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:nDim, verbose = FALSE)
  
  return(seu)
}
## Cluster evaluation ----

sil_score <- function(seu, clust_cat, dims = 1:50){
  # clust_cat = "orig.ident": treat each donor as a sample and 
  # calculate the cluster overlap between samples for batch effect 
  
  ## Perform downsampling when needed 
  Idents(seu) <- seu[[clust_cat]][,1]
  seu.subcat <- subset(seu, downsample = 300) # max 300 cells per cluster (based on Idents)
  
  library(cluster)
  dims <- 1:50
  dist.matrix <- dist(x = Embeddings(object = seu.subcat[["pca"]])[, dims])
  clusters <- seu.subcat[[clust_cat]][,1]
  sil <- silhouette(x = as.numeric(x = as.factor(x = clusters)), dist = dist.matrix)
  
  avg_silhouette <- aggregate(sil[, "sil_width"], by = list(clusters),FUN = mean)
  
  return (list(sil, avg_silhouette))
}

calinhara <- function(x,clustering,cn=max(clustering)){
  x <- as.matrix(x)
  p <- ncol(x)
  n <- nrow(x)
  cln <- rep(0,cn)
  W <- matrix(0,p,p)
  for (i in 1:cn)
    cln[i] <- sum(clustering==i) # |Ik|
  #print(cln)
  for (i in 1:cn) {
    clx <- x[clustering==i,] # all xi in cluster k
    cclx <- cov(as.matrix(clx))  #?
    print(cclx)
    if (cln[i] < 2) 
      cclx <- 0 
    W <- W + ((cln[i] - 1) * cclx)
  }
  S <- (n - 1) * cov(x)
  B <- S - W
  out <- (n-cn)*sum(diag(B))/((cn-1)*sum(diag(W)))
  out
}


bic <- function(x, clustering, cn=max(clustering)){
  loglikelihood <- 0
  N <- dim(x)[1]
  G <- dim(x)[2]
  nParam <- N + G*cn
  for (k in 1:cn){
    clx <- x[clustering ==k,] # X_cluster
    Ik <- length(clx)
    uk <- rowMeans(clx)
    vark <- sum((clx - uk)^2/(Ik-1))
    
    loglikelihood = loglikelihood + Ik * log(Ik) - Ik * log(N) 
    - Ik * G/2 *log(2*pi*vark) - (Ik - 1)/2
  }
  bic = loglikelihood - nParam/2*log(N)
}

# NOT FORMALIZED YET, BASIC IDEA IS TO CHECK DISTANCE TO CLUSTER CENTER AND SEE IF THERE IS A BIMODAL DISTRIBUTION
checkCluster <- function(obj){
  hist(sqrt(colSums((t(obj@reductions$pca@cell.embeddings[obj$seurat_clusters == 47, ]) - 
                       colMeans(obj@reductions$pca@cell.embeddings[obj$seurat_clusters == 47, ]))**2)))
  
  for(i in 0:49){
    tmp = sqrt(colSums((t(obj@reductions$pca@cell.embeddings[obj$seurat_clusters == i, ]) - 
                          colMeans(obj@reductions$pca@cell.embeddings[obj$seurat_clusters == i, ]))**2))
    print(paste0(i, ": ", median(tmp), " / ", quantile(tmp, 0.9)))
  }
  
  
  DimPlot(obj, cols = c(rep("grey",42), "red",rep("grey", 7)), group.by = "seurat_clusters" ,
          shuffle = TRUE, raster = FALSE)
}



## Integration ----
### log normalozation + integration ----

logNorm_rPCA <- function(seu, nfeatures = 3000, ndims = 50, resol = 0.5, ref=NULL, plotpath){
  # Normalization within each group
  sample.list <- SplitObject(seu, split.by = "orig.ident")
  
  sample.list <- lapply(X = sample.list, FUN = function(x) {
    x <- NormalizeData(x)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000)
  })
  
  features <- SelectIntegrationFeatures(object.list = sample.list)
  sample.list <- lapply(X = sample.list, FUN = function(x) {
    x <- ScaleData(x, features = features, verbose = FALSE)
    x <- RunPCA(x, features = features, verbose = FALSE)
  })
  
  # integration across the samples
  anchors <- FindIntegrationAnchors(object.list = sample.list, anchor.features = features, reduction = "rpca", reference = ref)
  seu.combined <- IntegrateData(anchorset = anchors)
  DefaultAssay(seu.combined) <- "integrated"
  
  seu.combined <- ScaleData(seu.combined, verbose = FALSE)
  seu.combined <- RunPCA(seu.combined, npcs = 30, verbose = FALSE)
  seu.combined <- RunUMAP(seu.combined, reduction = "pca", dims = 1:ndims)
  seu.combined <- FindNeighbors(seu.combined, reduction = "pca", dims = 1:ndims)
  seu.combined <- FindClusters(seu.combined, resolution = resol)
  
  p1<- DimPlot(seu.combined, reduction = "umap", group.by = "orig.ident", raster=FALSE)
  p2<- DimPlot(seu.combined, reduction = "umap", raster=FALSE)
  ggsave(p1 + p2 + plot_layout(guides = "collect"), 
         width = 10, height = 4, filename = paste0(plotpath,"logNorm_rPCA_DimPlot.png"))
  return(seu.combined)
}
### SCT normalization + Integration ----

sct_rPCA <- function(seu, nfeatures = 3000, ndim = 50, ref, plotpath){
  sample.list <- SplitObject(seu, split.by = "orig.ident")
  
  sample.list <- lapply(X = sample.list, FUN = SCTransform, method = "glmGamPoi", vst.flavor = "v2")
  
  features <- SelectIntegrationFeatures(object.list = sample.list, nfeatures = nfeatures)
  sample.list <- PrepSCTIntegration(object.list = sample.list, anchor.features = features)
  sample.list <- lapply(X = sample.list, FUN = RunPCA, features = features)
  
  anchors <- FindIntegrationAnchors(object.list = sample.list, normalization.method = "SCT",
                                    anchor.features = features, dims = 1:30, reduction = "rpca", k.anchor = 20,
                                    reference = ref)
  all.genes <- rownames(seu)
  seuT.combined <- IntegrateData(anchorset = anchors, normalization.method = "SCT", dims = 1:ndim, features.to.integrate = all.genes)
  seuT.combined <- RunPCA(seuT.combined, verbose = FALSE)
  seuT.combined <- RunUMAP(seuT.combined, reduction = "pca", dims = 1:ndim)
  
  seuT.combined <- FindNeighbors(seuT.combined, dims = 1:ndim)
  seuT.combined <- FindClusters(seuT.combined, resolution = 0.5, verbose = FALSE)
  
  p1 <- DimPlot(seuT.combined, reduction = "umap", group.by = "orig.ident")
  p2 <- DimPlot(seuT.combined, reduction = "umap")
  ggsave(p1+ p2 + plot_layout(guides = "collect"), width = 10, height = 4, 
         filename = paste0(plotpath,"sct_rPCA_DimPlot.png"))
}

# Automated annotation: AutoAnnot ----
AutoAnnot <- function(seu, marker_list){
  require(Seurat)
  seu <- AddModuleScore(seu, marker_list, name = "AZIMUTH", assay = "RNA")
  colnames(seu@meta.data)[grep("^AZIMUTH",colnames(seu@meta.data))] <- names(marker_list)
  # seu <- AddModuleScore_UCell(seu, marker_list, assay = "RNA")
  # colnames(seu@meta.data)[grep("UCell",colnames(seu@meta.data))] <- names(marker_list)
  clusterGMS <- seu@meta.data[c("cluster", names(marker_list))]
  n_cluster <- length(unique(clusterGMS$cluster))
  
  ### Extract highest score
  clusterGMS = data.table(cellID = rownames(clusterGMS), clusterGMS)
  clusterGMS = melt.data.table(clusterGMS, id.vars = c("cellID","cluster"), 
                               variable.name = "celltype")
  clusterGMS = clusterGMS[, .(meanScore = mean(value)), by = c("cluster", "celltype")]
  clusterGMS[, rank := frank(-meanScore), by = "cluster"] # inplace
  clusterGMS = clusterGMS[rank == 1]
  clusterGMS[meanScore < 0]$celltype = "unknown"
  Annot1 <- clusterGMS[,c("cluster", "celltype")]
  
  
  
  # ### keep only one cell type
  # dt_all <- NULL
  # for(i in 0:(n_cluster-1)){
  #   i <- as.character(i)
  #   curClust <- subset(clusterGMS, cluster == i)
  #   GSMs <- colMeans(curClust[,-1])
  #   GSMs <- GSMs[order(GSMs, decreasing = T)]
  #   
  #   if(GSMs[1] <0)
  #     cur_celltype <- "unknown"
  #   else
  #     cur_celltype <- names(GSMs[1])
  #   
  #   thisrow <- data.table(cluster = i, celltype = cur_celltype,
  #                         score1 = GSMs[1], celltype2 = names(GSMs[2]), score2 = GSMs[2], 
  #                         s1s2ratio =GSMs[2]/GSMs[1])
  #   dt_all <- rbind(dt_all, thisrow)
  # }
  # Annot1 <- dt_all[,c("cluster", "celltype")]
  
  
  ctCountTable <-  data.table(cellTypes = names(marker_list), counts = rep(0,length(marker_list)))
  for (i in 1:n_cluster){
    curCellType <- Annot1[i,celltype]
    if (curCellType %in% ctCountTable$cellTypes){
      ctCountTable[cellTypes == curCellType ,"counts"] <- 
        ctCountTable[cellTypes == curCellType ,counts]+1
      Annot1[i,"count"] <- ctCountTable[cellTypes == curCellType ,counts]
    }else{
      new_row <- data.table(cellTypes = curCellType, counts = 1)
      ctCountTable <- rbind(ctCountTable, new_row)
      Annot1[i,"count"] <- ctCountTable[cellTypes == curCellType ,counts]
    }
  }
  
  tmpMap <-  paste0(Annot1$celltype, Annot1$count)
  names(tmpMap) <- Annot1$cluster
  seu$celltype_num <- as.character(tmpMap[as.character(seu$cluster)])
  #seu$celltype_num <- factor(seu$celltype_num, levels = tmpMap)
  Idents(seu) <- seu$celltype_num
  
  tmpMap <-  Annot1$celltype
  names(tmpMap) <- Annot1$cluster
  seu$celltype <- as.character(tmpMap[as.character(seu$cluster)])
  #seu$celltype <- factor(seu$celltype, levels = names(marker_list))
  
  #clusterGMS <- clusterGMS[clusterGMS(match(clusterGMS$celltype, marker_list))]
  
  #return(list(seu,dt_all,ctCountTable))
  return(seu)
}

AutoAnnot_UCell <- function(seu, marker_list, assay = "RNA"){
  # PUT THE DESIRED CLUSTERING INFO IN seu$cluster
  require(Seurat)
  require(UCell)
  
  if(names(seu@assays)[1] == "RNA")
    seu <- AddModuleScore_UCell(seu, marker_list, assay = "RNA")
  if(names(seu@assays)[1] =="SCT")
    seu <- AddModuleScore_UCell(seu, marker_list, assay = "SCT")
  if(assay != "RNA")
    seu <- AddModuleScore_UCell(seu, marker_list, assay = assay)
  
  colnames(seu@meta.data)[grep("UCell",colnames(seu@meta.data))] <- names(marker_list)
  clusterGMS <- seu@meta.data[c("cluster", names(marker_list))]
  n_cluster <- length(unique(clusterGMS$cluster))
  
  ### Extract highest score
  clusterGMS = data.table(cellID = rownames(clusterGMS), clusterGMS)
  clusterGMS = melt.data.table(clusterGMS, id.vars = c("cellID","cluster"), 
                               variable.name = "celltype")
  clusterGMS = clusterGMS[, .(meanScore = mean(value)), by = c("cluster", "celltype")]
  clusterGMS[, rank := frank(-meanScore), by = "cluster"] # inplace
  clusterGMS = clusterGMS[rank == 1]
  clusterGMS[meanScore < 0]$celltype = "unknown"
  Annot1 <- clusterGMS[,c("cluster", "celltype")]
  
  ctCountTable <-  data.table(cellTypes = names(marker_list), counts = rep(0,length(marker_list)))
  for (i in 1:n_cluster){
    curCellType <- Annot1[i,celltype]
    if (curCellType %in% ctCountTable$cellTypes){
      ctCountTable[cellTypes == curCellType ,"counts"] <- 
        ctCountTable[cellTypes == curCellType ,counts]+1
      Annot1[i,"count"] <- ctCountTable[cellTypes == curCellType ,counts]
    }else{
      new_row <- data.table(cellTypes = curCellType, counts = 1)
      ctCountTable <- rbind(ctCountTable, new_row)
      Annot1[i,"count"] <- ctCountTable[cellTypes == curCellType ,counts]
    }
  }
  
  tmpMap <-  paste0(Annot1$celltype, Annot1$count)
  names(tmpMap) <- Annot1$cluster
  seu$celltype_num <- as.character(tmpMap[as.character(seu$cluster)])
  #seu$celltype_num <- factor(seu$celltype_num, levels = tmpMap)
  Idents(seu) <- seu$celltype_num
  
  tmpMap <-  Annot1$celltype
  names(tmpMap) <- Annot1$cluster
  seu$celltype <- as.character(tmpMap[as.character(seu$cluster)])

  return(seu)
}

# Cluster Pseudo-bulk Correlation ----
PseudobulkCorr <- function(seu, clust_col = "celltype_num"){
  require(Seurat)
  
  tmp = AverageExpression(seu, group.by = clust_col)$RNA
  tmp = tmp[VariableFeatures(seu), ]
  tmp = cor(as.matrix(tmp))
  pheatmap(tmp)
  
  tmp = matrix(0, nrow = uniqueN(seu[[clust_col]]), ncol = 30)
  rownames(tmp) = unique(seu[[clust_col]])
  for(i in rownames(tmp)){
    tmp[i,] = colMeans(Embeddings(seu)[seu[[clust_col]] == i, 1:30])
  }
  tmp = cor(t(as.matrix(tmp)))
  p <- pheatmap(tmp, clustering_method = "ward.D2")
  return(p)
}

CrossDatasetLFCcorr <- function(all_dataset_names = c("Luecken21a","Luecken21b","Oetjen18","Hay18")){
  oupMarkers = data.table()
  for (iStudy in all_dataset_names){
    print(paste0(date(), ": running ", iStudy))
    seu <- readRDS(paste0("outputs/0_preproc/1_seu_objects/", iStudy, "_seu.rds"))
    seu$DEgrp = paste0(seu$l1_celltype_manual, "_", seu$l2_celltype)
    seu$DEgrp = factor(seu$DEgrp)
    tmpOut = do.call(
      rbind, mclapply(levels(seu$DEgrp)[grep("^HSPC", levels(seu$DEgrp))], function(i){
        tmpOut = FoldChange(seu, ident.1 = i, group.by = "DEgrp", pseudocount.use = 0.1)
        tmpOut = data.table(study = iStudy, celltype = i, gene = rownames(tmpOut), tmpOut)
        return(tmpOut)
      }, mc.cores = 10))
    oupMarkers = rbindlist(list(oupMarkers, tmpOut))
  }
  oupMarkers[, rank := frank(-avg_log2FC), by = c("celltype","study")]
  
  
  
  genes.in.all = oupMarkers[, .N, by = c("study","gene")][, .N, by = "gene"][N == 4]$gene
  genes.to.keep = unique(oupMarkers[avg_log2FC > 2]$gene)
  genes.to.keep = intersect(genes.to.keep, genes.in.all)
  
  ggData = oupMarkers[gene %in% genes.to.keep][study != "Luecken21b"]
  ggData$celltype = paste0(ggData$study, "_", ggData$celltype)
  ggData = dcast.data.table(ggData, celltype ~ gene, value.var = "avg_log2FC")
  ggData = as.matrix(data.frame(ggData[,-1], row.names = ggData$celltype))
  ggData = cor(t(ggData))
  pheatmap(ggData, fontsize = 8, cutree_rows = 10,
           height = 20, width = 20,
           filename = "corTNK.pdf")
}


# Marker Gene Analysis ----
# groupID are the cluster assignments and need to be factored with levels
FastAllMarkers_V4 <- function(obj, groupID, assay = "RNA", gex.slot = "data", 
                           logTrans = c("log1p","log","log2","log10"), 
                           pseudoCount = 0.1, exprThresh = 0,
                           chunkSize = 100, nCores = 4){
  require(data.table)
  require(parallel)
  # Do checks, make contrasts, split genes into chunks
  if(!logTrans[1] %in% c("log1p","log","log2","log10")){
    stop("logTrans not supported!")
  }
  inpID = data.table(cellID = rownames(obj@meta.data),
                     groupID = obj@meta.data[[groupID]])
  tmpGrp = inpID[, .(nC = length(cellID)), by = "groupID"]
  nChunk = nrow(obj) %/% chunkSize
  if(nrow(obj) %% chunkSize > 5){nChunk = nChunk + 1} 
  # Merge last chunk if too small
  tmpChunk1 = seq(1, nChunk * chunkSize, chunkSize)
  tmpChunk2 = tmpChunk1 + chunkSize - 1
  tmpChunk2[nChunk] = nrow(obj)
  
  # Compute pairwise DE results
  # Adapted from limma::rankSumTestWithCorrelation
  oupDE = mclapply(seq(nChunk), function(iChunk){
    # Extract geneExpr, convert to data.table, transform accordingly
    tmpExp1 = slot(obj@assays[[assay]], gex.slot)[
      tmpChunk1[iChunk]:tmpChunk2[iChunk], ]
    tmp = rownames(tmpExp1)
    tmpExp1 = as(tmpExp1, "TsparseMatrix")     # Convert to data.table
    tmpExp1 = data.table(geneID = tmp[tmpExp1@i + 1], 
                         groupID = inpID$groupID[tmpExp1@j + 1], 
                         N = 1, x = tmpExp1@x)
    if(logTrans[1] == "log1p"){
      tmpExp1$x = expm1(tmpExp1$x)
    } else if(logTrans[1] == "log"){
      tmpExp1$x = exp(tmpExp1$x) - pseudoCount
    } else if(logTrans[1] == "log2"){
      tmpExp1$x = 2^(tmpExp1$x) - pseudoCount
    } else if(logTrans[1] == "log10"){
      tmpExp1$x = 10^(tmpExp1$x) - pseudoCount
    }
    
    # Get summary stats (propExpr, meanExpr, medExpr0, N0)
    oupSumm = CJ(levels(inpID$groupID), tmp)
    colnames(oupSumm) = c("groupID", "geneID")
    oupSumm = tmpGrp[oupSumm, on = "groupID"]            # merge1
    tmp = tmpExp1[, .(N = sum(N), meanExpr = sum(x)), 
                  by = c("groupID", "geneID")]
    oupSumm = tmp[oupSumm, on = c("groupID", "geneID")]  # merge2 
    tmp = tmpExp1[x > exprThresh, 
                  .(propExpr = sum(N)),   #, medExpr0 = median(x)), 
                  by = c("groupID", "geneID")]
    oupSumm = tmp[oupSumm, on = c("groupID", "geneID")]  # merge3
    oupSumm[is.na(oupSumm)] = 0
    oupSumm$propExpr = oupSumm$propExpr / oupSumm$nC
    # oupSumm$medExpr0 = log2(oupSumm$medExpr0 + 1)
    oupSumm$N = oupSumm$nC - oupSumm$N    # $N is number of zeroes
    oupSumm$meanExpr = oupSumm$meanExpr / oupSumm$nC
    oupSumm$meanExpr = log2(oupSumm$meanExpr + pseudoCount)
    
    # Continue setup for one vs all DE
    tmp = oupSumm[, c("geneID", "groupID", "N"), with = FALSE]
    tmp$x = 0
    tmpExp1 = rbindlist(list(tmpExp1, tmp[N > 0]))
    tmpExp1$x = frankv(tmpExp1$x, ties.method = "dense") 
    # Convert to int for fast sort later
    tmpExp1$Na = 0
    
    # Loop through each cluster
    oupDE = data.table()
    nn = nrow(inpID)
    for(iGrp in unique(tmpExp1$groupID)){
      # Subset data and convert to ranks
      tmpP = tmpExp1
      tmpP[groupID == iGrp]$Na = tmpP[groupID == iGrp]$N
      setkey(tmpP, geneID, x)
      tmpP = tmpP[, .(nC = sum(N), nCA = sum(Na)), by = c("geneID", "x")]
      tmpP = tmpP[, xx := cumsum(nC) - (nC-1)/2, by = "geneID"] # rank
      
      # Perform Wilcoxon test
      tmpP = tmpP[, .(U = sum(xx*nCA), sig2 = sum(nC*(nC+1)*(nC-1))),
                  by = "geneID"]
      n1 = tmpGrp[groupID == iGrp]$nC; n2 = nn - n1
      tmpP$U = n1*(nn+1)/2 - tmpP$U
      tmpP$sig2 = tmpP$sig2 / (nn*(nn+1)*(nn-1))
      tmpP$sig2 = n1*n2*(nn+1)/12 * (1 - tmpP$sig2)
      tmpP$logP = abs(tmpP$U - sign(tmpP$U) * 0.5) / sqrt(tmpP$sig2)
      
      # Final output
      tmpP = data.table(group = iGrp, 
                        tmpP[, c("geneID", "logP"), with = FALSE])
      oupDE = rbindlist(list(oupDE, tmpP))
    }
    
    # Generate BG info
    oupSummBg = data.table()
    for(iGrp in unique(tmpExp1$groupID)){
      tmp = oupSumm[groupID != iGrp]
      tmp$propExpr = tmp$propExpr * tmp$nC
      tmp$meanExpr = (2^tmp$meanExpr - pseudoCount) * tmp$nC
      tmp = tmp[, .(pct.2  = sum(propExpr),
                    bgExpr = sum(meanExpr)), by = "geneID"]
      tmp$pct.2  = tmp$pct.2  / (nn - tmpGrp[groupID == iGrp]$nC)
      tmp$bgExpr = tmp$bgExpr / (nn - tmpGrp[groupID == iGrp]$nC)
      tmp$bgExpr = log2(tmp$bgExpr + pseudoCount)
      tmp$group = iGrp
      oupSummBg = rbindlist(list(oupSummBg, tmp))
    }
    
    # Append LFC info
    tmp = oupSumm[, c("groupID", "geneID", "propExpr", "meanExpr"), with = F]
    colnames(tmp) = c("group", "geneID", "pct.1", "avg_log2FC")
    oupDE = tmp[oupDE, on = c("group", "geneID")]
    oupDE = oupSummBg[oupDE, on = c("group", "geneID")]
    oupDE$avg_log2FC = oupDE$avg_log2FC - oupDE$bgExpr
    oupDE$logP = - pnorm(oupDE$logP, lower.tail = FALSE,
                         log.p = TRUE) - log(2)
    oupDE[is.na(logP)]$logP = 0
    oupDE = oupDE[, c("group", "geneID", "avg_log2FC", 
                      "pct.1", "pct.2", "logP"), with = FALSE]
    # Bonferroni correction & Compile outputs
    oupDE$logPadj = oupDE$logP - log(nrow(obj))
    oupDE[logPadj < 0]$logPadj = 0
    return(oupDE)
  }, mc.cores = nCores)
  
  # Recompile
  oupDE = rbindlist(oupDE)
  oupDE$group = factor(oupDE$group)
  if(!is.null(levels(obj@meta.data[[groupID]]))){
    tmp = levels(obj@meta.data[[groupID]])
    oupDE$group = factor(oupDE$group, levels = tmp)
  }
  return(oupDE)
}


FastAllMarkers_V5 <- function(obj, groupID, assay = "RNA", gex.slot = "data", 
                              logTrans = c("log1p","log","log2","log10"), 
                              pseudoCount = 0.1, exprThresh = 0,
                              chunkSize = 100, nCores = 4){
  require(data.table)
  require(parallel)
  # Do checks, make contrasts, split genes into chunks
  if(!logTrans[1] %in% c("log1p","log","log2","log10")){
    stop("logTrans not supported!")
  }
  inpID = data.table(cellID = rownames(obj@meta.data),
                     groupID = obj@meta.data[[groupID]])
  tmpGrp = inpID[, .(nC = length(cellID)), by = "groupID"]
  nChunk = nrow(obj) %/% chunkSize
  if(nrow(obj) %% chunkSize > 5){nChunk = nChunk + 1} 
  # Merge last chunk if too small
  tmpChunk1 = seq(1, nChunk * chunkSize, chunkSize)
  tmpChunk2 = tmpChunk1 + chunkSize - 1
  tmpChunk2[nChunk] = nrow(obj)
  
  # Compute pairwise DE results
  # Adapted from limma::rankSumTestWithCorrelation
  oupDE = mclapply(seq(nChunk), function(iChunk){
    # Extract geneExpr, convert to data.table, transform accordingly
    if(class(obj@assays[[1]]) == "Assay5"){
      # Seurat 5
      tmpExp1 = LayerData(object = obj, assay = assay, layer = gex.slot)[
        tmpChunk1[iChunk]:tmpChunk2[iChunk], ]
    } else {
      # Seurat 4 and below
      # tmpExp1 = slot(obj@assays[[assay]], gex.slot)[
      #   tmpChunk1[iChunk]:tmpChunk2[iChunk], ]
      tmpExp1 = GetAssayData(object = obj, assay = assay, slot = gex.slot)[
        tmpChunk1[iChunk]:tmpChunk2[iChunk], ]
    }
    tmp = rownames(tmpExp1)
    tmpExp1 = as(tmpExp1, "TsparseMatrix")     # Convert to data.table
    tmpExp1 = data.table(geneID = tmp[tmpExp1@i + 1], 
                         groupID = inpID$groupID[tmpExp1@j + 1], 
                         N = 1, x = tmpExp1@x)
    if(logTrans[1] == "log1p"){
      tmpExp1$x = expm1(tmpExp1$x)
    } else if(logTrans[1] == "log"){
      tmpExp1$x = exp(tmpExp1$x) - pseudoCount
    } else if(logTrans[1] == "log2"){
      tmpExp1$x = 2^(tmpExp1$x) - pseudoCount
    } else if(logTrans[1] == "log10"){
      tmpExp1$x = 10^(tmpExp1$x) - pseudoCount
    }
    
    # Get summary stats (propExpr, meanExpr, medExpr0, N0)
    oupSumm = CJ(levels(inpID$groupID), tmp)
    colnames(oupSumm) = c("groupID", "geneID")
    oupSumm = tmpGrp[oupSumm, on = "groupID"]            # merge1
    tmp = tmpExp1[, .(N = sum(N), meanExpr = sum(x)), 
                  by = c("groupID", "geneID")]
    oupSumm = tmp[oupSumm, on = c("groupID", "geneID")]  # merge2 
    tmp = tmpExp1[x > exprThresh, 
                  .(propExpr = sum(N)),   #, medExpr0 = median(x)), 
                  by = c("groupID", "geneID")]
    oupSumm = tmp[oupSumm, on = c("groupID", "geneID")]  # merge3
    oupSumm[is.na(oupSumm)] = 0
    oupSumm$propExpr = oupSumm$propExpr / oupSumm$nC
    # oupSumm$medExpr0 = log2(oupSumm$medExpr0 + 1)
    oupSumm$N = oupSumm$nC - oupSumm$N    # $N is number of zeroes
    oupSumm$meanExpr = oupSumm$meanExpr / oupSumm$nC
    oupSumm$meanExpr = log2(oupSumm$meanExpr + pseudoCount)
    
    # Continue setup for one vs all DE
    tmp = oupSumm[, c("geneID", "groupID", "N"), with = FALSE]
    tmp$x = 0
    tmpExp1 = rbindlist(list(tmpExp1, tmp[N > 0]))
    tmpExp1$x = frankv(tmpExp1$x, ties.method = "dense") 
    # Convert to int for fast sort later
    tmpExp1$Na = 0
    
    # Loop through each cluster
    oupDE = data.table()
    nn = nrow(inpID)
    for(iGrp in unique(tmpExp1$groupID)){
      # Subset data and convert to ranks
      tmpP = tmpExp1
      tmpP[groupID == iGrp]$Na = tmpP[groupID == iGrp]$N
      setkey(tmpP, geneID, x)
      tmpP = tmpP[, .(nC = sum(N), nCA = sum(Na)), by = c("geneID", "x")]
      tmpP = tmpP[, xx := cumsum(nC) - (nC-1)/2, by = "geneID"] # rank
      
      # Perform Wilcoxon test
      tmpP = tmpP[, .(U = sum(xx*nCA), sig2 = sum(nC*(nC+1)*(nC-1))),
                  by = "geneID"]
      n1 = tmpGrp[groupID == iGrp]$nC; n2 = nn - n1
      tmpP$U = n1*(nn+1)/2 - tmpP$U
      tmpP$sig2 = tmpP$sig2 / (nn*(nn+1)*(nn-1))
      tmpP$sig2 = n1*n2*(nn+1)/12 * (1 - tmpP$sig2)
      tmpP$logP = abs(tmpP$U - sign(tmpP$U) * 0.5) / sqrt(tmpP$sig2)
      
      # Final output
      tmpP = data.table(group = iGrp, 
                        tmpP[, c("geneID", "logP"), with = FALSE])
      oupDE = rbindlist(list(oupDE, tmpP))
    }
    
    # Generate BG info
    oupSummBg = data.table()
    for(iGrp in unique(tmpExp1$groupID)){
      tmp = oupSumm[groupID != iGrp]
      tmp$propExpr = tmp$propExpr * tmp$nC
      tmp$meanExpr = (2^tmp$meanExpr - pseudoCount) * tmp$nC
      tmp = tmp[, .(pct.2  = sum(propExpr),
                    bgExpr = sum(meanExpr)), by = "geneID"]
      tmp$pct.2  = tmp$pct.2  / (nn - tmpGrp[groupID == iGrp]$nC)
      tmp$bgExpr = tmp$bgExpr / (nn - tmpGrp[groupID == iGrp]$nC)
      tmp$bgExpr = log2(tmp$bgExpr + pseudoCount)
      tmp$group = iGrp
      oupSummBg = rbindlist(list(oupSummBg, tmp))
    }
    
    # Append LFC info
    tmp = oupSumm[, c("groupID", "geneID", "propExpr", "meanExpr"), with = F]
    colnames(tmp) = c("group", "geneID", "pct.1", "avg_log2FC")
    oupDE = tmp[oupDE, on = c("group", "geneID")]
    oupDE = oupSummBg[oupDE, on = c("group", "geneID")]
    oupDE$avg_log2FC = oupDE$avg_log2FC - oupDE$bgExpr
    oupDE$logP = - pnorm(oupDE$logP, lower.tail = FALSE,
                         log.p = TRUE) - log(2)
    oupDE[is.na(logP)]$logP = 0
    oupDE = oupDE[, c("group", "geneID", "avg_log2FC", 
                      "pct.1", "pct.2", "logP"), with = FALSE]
    # Bonferroni correction & Compile outputs
    oupDE$logPadj = oupDE$logP - log(nrow(obj))
    oupDE[logPadj < 0]$logPadj = 0
    return(oupDE)
  }, mc.cores = nCores)
  
  # Recompile
  oupDE = rbindlist(oupDE)
  oupDE$group = factor(oupDE$group)
  if(!is.null(levels(obj@meta.data[[groupID]]))){
    tmp = levels(obj@meta.data[[groupID]])
    oupDE$group = factor(oupDE$group, levels = tmp)
  }
  return(oupDE)
}

Old_FastAllMarkers <- function(obj, groupID, assay = "RNA", gex.slot = "data", 
                           logTrans = c("log1p","log","log2","log10"), 
                           pseudoCount = 1, exprThresh = 0,
                           chunkSize = 100, nCores = 4){
  require(data.table)
  require(parallel)
  # Do checks, make contrasts, split genes into chunks
  if(!logTrans[1] %in% c("log1p","log","log2","log10")){
    stop("logTrans not supported!")
  }
  inpID = data.table(cellID = rownames(obj@meta.data),
                     groupID = obj@meta.data[[groupID]])
  tmpGrp = inpID[, .(nC = length(cellID)), by = "groupID"]
  nChunk = nrow(obj) %/% chunkSize
  if(nrow(obj) %% chunkSize > 5){nChunk = nChunk + 1} 
  # Merge last chunk if too small
  tmpChunk1 = seq(1, nChunk * chunkSize, chunkSize)
  tmpChunk2 = tmpChunk1 + chunkSize - 1
  tmpChunk2[nChunk] = nrow(obj)
  
  # Compute pairwise DE results
  # Adapted from limma::rankSumTestWithCorrelation
  oupDE = mclapply(seq(nChunk), function(iChunk){
    # Extract geneExpr, convert to data.table, transform accordingly
    tmpExp1 = slot(obj@assays[[assay]], gex.slot)[
      tmpChunk1[iChunk]:tmpChunk2[iChunk], ]
    tmp = rownames(tmpExp1)
    tmpExp1 = as(tmpExp1, "TsparseMatrix")    # Convert to data.table
    tmpExp1 = data.table(geneID = tmp[tmpExp1@i + 1], 
                         groupID = inpID$groupID[tmpExp1@j + 1], 
                         N = 1, x = tmpExp1@x)
    if(logTrans[1] == "log1p"){
      tmpExp1$x = expm1(tmpExp1$x)
    } else if(logTrans[1] == "log"){
      tmpExp1$x = exp(tmpExp1$x) - pseudoCount
    } else if(logTrans[1] == "log2"){
      tmpExp1$x = 2^(tmpExp1$x) - pseudoCount
    } else if(logTrans[1] == "log10"){
      tmpExp1$x = 10^(tmpExp1$x) - pseudoCount
    }
    
    # Get summary stats (propExpr, meanExpr, medExpr0, N0)
    oupSumm = CJ(levels(inpID$groupID), tmp)
    colnames(oupSumm) = c("groupID", "geneID")
    oupSumm = tmpGrp[oupSumm, on = "groupID"]            # merge1
    tmp = tmpExp1[, .(N = sum(N), meanExpr = sum(x)), 
                  by = c("groupID", "geneID")]
    oupSumm = tmp[oupSumm, on = c("groupID", "geneID")]  # merge2 
    tmp = tmpExp1[x > exprThresh, 
                  .(propExpr = sum(N)),   #, medExpr0 = median(x)), 
                  by = c("groupID", "geneID")]
    oupSumm = tmp[oupSumm, on = c("groupID", "geneID")]  # merge3
    oupSumm[is.na(oupSumm)] = 0
    oupSumm$propExpr = oupSumm$propExpr / oupSumm$nC
    # oupSumm$medExpr0 = log2(oupSumm$medExpr0 + 1)
    oupSumm$N = oupSumm$nC - oupSumm$N    # $N is number of zeroes
    oupSumm$meanExpr = oupSumm$meanExpr / oupSumm$nC
    oupSumm$meanExpr = log2(oupSumm$meanExpr + 1)
    
    # Continue setup for one vs all DE
    tmp = oupSumm[, c("geneID", "groupID", "N"), with = FALSE]
    tmp$x = 0
    tmpExp1 = rbindlist(list(tmpExp1, tmp[N > 0]))
    tmpExp1$x = frankv(tmpExp1$x, ties.method = "dense") 
    # Convert to int for fast sort later
    tmpExp1$Na = 0
    
    # Loop through each cluster
    oupDE = data.table()
    nn = nrow(inpID)
    for(iGrp in unique(tmpExp1$groupID)){
      # Subset data and convert to ranks
      tmpP = tmpExp1
      tmpP[groupID == iGrp]$Na = tmpP[groupID == iGrp]$N
      setkey(tmpP, geneID, x)
      tmpP = tmpP[, .(nC = sum(N), nCA = sum(Na)), by = c("geneID", "x")]
      tmpP = tmpP[, xx := cumsum(nC) - (nC-1)/2, by = "geneID"] # rank
      
      # Perform Wilcoxon test
      tmpP = tmpP[, .(U = sum(xx*nCA), sig2 = sum(nC*(nC+1)*(nC-1))),
                  by = "geneID"]
      n1 = tmpGrp[groupID == iGrp]$nC; n2 = nn - n1
      tmpP$U = n1*(nn+1)/2 - tmpP$U
      tmpP$sig2 = tmpP$sig2 / (nn*(nn+1)*(nn-1))
      tmpP$sig2 = n1*n2*(nn+1)/12 * (1 - tmpP$sig2)
      tmpP$logP = abs(tmpP$U - sign(tmpP$U) * 0.5) / sqrt(tmpP$sig2)
      
      # Final output
      tmpP = data.table(group = iGrp, 
                        tmpP[, c("geneID", "logP"), with = FALSE])
      oupDE = rbindlist(list(oupDE, tmpP))
    }
    
    # Generate BG info
    oupSummBg = data.table()
    for(iGrp in unique(tmpExp1$groupID)){
      tmp = oupSumm[groupID != iGrp]
      tmp$propExpr = tmp$propExpr * tmp$nC
      tmp$meanExpr = (2^tmp$meanExpr - 1) * tmp$nC
      tmp = tmp[, .(pct.2  = sum(propExpr),
                    bgExpr = sum(meanExpr)), by = "geneID"]
      tmp$pct.2  = tmp$pct.2  / (nn - tmpGrp[groupID == iGrp]$nC)
      tmp$bgExpr = tmp$bgExpr / (nn - tmpGrp[groupID == iGrp]$nC)
      tmp$bgExpr = log2(tmp$bgExpr + 1)
      tmp$group = iGrp
      oupSummBg = rbindlist(list(oupSummBg, tmp))
    }
    
    # Append LFC info
    tmp = oupSumm[, c("groupID", "geneID", "propExpr", "meanExpr"), with = F]
    colnames(tmp) = c("group", "geneID", "pct.1", "avg_log2FC")
    oupDE = tmp[oupDE, on = c("group", "geneID")]
    oupDE = oupSummBg[oupDE, on = c("group", "geneID")]
    oupDE$avg_log2FC = oupDE$avg_log2FC - oupDE$bgExpr
    oupDE$logP = - pnorm(oupDE$logP, lower.tail = FALSE,
                         log.p = TRUE) - log(2)
    oupDE[is.na(logP)]$logP = 0
    oupDE = oupDE[, c("group", "geneID", "avg_log2FC", 
                      "pct.1", "pct.2", "logP"), with = FALSE]
    # Bonferroni correction & Compile outputs
    oupDE$logPadj = oupDE$logP - log(nrow(obj))
    oupDE[logPadj < 0]$logPadj = 0
    return(oupDE)
  }, mc.cores = nCores)
  
  # Recompile
  oupDE = rbindlist(oupDE)
  oupDE$group = factor(oupDE$group)
  if(!is.null(levels(obj@meta.data[[groupID]]))){
    tmp = levels(obj@meta.data[[groupID]])
    oupDE$group = factor(oupDE$group, levels = tmp)
  }
  return(oupDE)
}


# Plotting related functions ----
p_to_asterisks <- function(p) {
  sapply(p, function(x) {
    if (is.na(x)) {
      return(NA_character_)
    } else if (x < 0.001) {
      return("***")
    } else if (x < 0.01) {
      return("**")
    } else if (x < 0.05) {
      return("*")
    } else {
      return("")
    }
  })
}

# clr normalization ----
custom_clr = function(x) {
  return(log1p(x =  x / (expm1(x = sum(log1p(x = x[x > 0]), na.rm = TRUE) / length(x = x)))))
}

