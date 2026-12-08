library(Seurat)
library(SeuratData)
library(SeuratDisk)

LueA_seu <- readRDS("outputs/0_preproc/1_seu_objects/Luecken21a_seu.rds")

Idents(LueA_seu) <- factor(LueA_seu$l2_celltype)

LueA_seu@assays[["ncRNA"]] = NULL

LueA_seu <- subset(LueA_seu, downsample= 200)

# write matrix data (gene expression counts) 
counts_matrix <- GetAssayData(LueA_seu, assay='RNA', slot='counts')
writeMM(counts_matrix, file=paste0(file='outputs/0_preproc/h5ad_export/matrix.mtx'))

# write dimensional reduction matrix (PCA)
write.csv (LueA_seu@reductions$pca@cell.embeddings, 
           file='outputs/0_preproc/h5ad_export/pca.csv', quote=F, row.names=F)

# write gene names
write.table(data.frame('gene'=rownames(counts_matrix)),
            file='outputs/0_preproc/h5ad_export/gene_names.csv',
            quote=F,row.names=F,col.names=F)

# save metadata table:
LueA_seu$barcode <- colnames(LueA_seu)
LueA_seu$UMAP_1 <- LueA_seu@reductions$umap@cell.embeddings[,1]
LueA_seu$UMAP_2 <- LueA_seu@reductions$umap@cell.embeddings[,2]
LueA_seu$celltype <-  LueA_seu$l2_celltype
for (i in(c(colnames(LueA_seu@meta.data)[grep("l1", colnames(LueA_seu@meta.data))], colnames(LueA_seu@meta.data)[grep("l2", colnames(LueA_seu@meta.data))]))){
  LueA_seu@meta.data[,i] <- NULL
}
write.csv(LueA_seu@meta.data, file='outputs/0_preproc/h5ad_export/metadata.csv', 
          quote=F, row.names=F)
