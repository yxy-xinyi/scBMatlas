# library(reticulate)
# os <- import("os")
# py_run_string("r.os.environ['OMP_NUM_THREADS'] = '20'")
# #Specify core = 20!!!!

# rpca and cca is not running through in this script. check out 1Bii debug.


import scanpy as sc
import scanpy.external as sce
import scanorama
import scvi
from scvi.model.utils import mde
import scib as scib
import warnings
import glob
import re
import os
import sys; sys.path.insert(0, "scripts")  # helper.py lives in scripts/; run from scBMatlas root
import helper
import anndata


# ### 1. Start python-based integration
# ## Scanaroma
adata = sc.read_h5ad('outputs/1_atlas/1B_preIntBenchmark/spy_unint_2k.h5ad')
sc.tl.pca(adata)
# container scanorama_integrate is the old version, does not allow batch_size specifications
helper.new_scanorama_integrate(adata, key = 'study', approx = False, batch_size = 2000)
adata.write_h5ad(filename = 'outputs/1_atlas/1B_preIntBenchmark/spy_scana_2k.h5ad')
## scVI
adata = sc.read_h5ad('outputs/1_atlas/1B_preIntBenchmark/spy_unint_2k.h5ad')
scvi.model.SCVI.setup_anndata(adata, layer='counts', batch_key='study')
# Special param used for large dataset scvi training
vae = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
vae.train()
adata.obsm["X_scVI"] = vae.get_latent_representation()
adata.obsm["X_mde"]  = mde(adata.obsm["X_scVI"])
adata.write_h5ad(filename = 'outputs/1_atlas/1B_preIntBenchmark/spy_scvi_2k.h5ad')

print("Write scVI done.")



## 2. Start benchmarking
# Read in unintegrated
warnings.filterwarnings("ignore")
adata = scib.preprocessing.read_seurat("outputs/1_atlas/1B_preIntBenchmark/seu_unint.rds")
repDict = {
  "regress": "X_pca",
  "rpca": "X_pca",
  "cca": "X_pca",
  "fastmnn": "MNN",
  "harmony": "HARMONY",
  "scana": "X_scanorama",
  "scvi": "X_scVI"
}

tally_path = "outputs/1_atlas/1B_preIntBenchmark/tallyScib"
if not os.path.exists(tally_path):
  os.makedirs(tally_path)
  
## Start looping python-based
for i in ['scvi','scana']:
  print("Generating txt file for:", i)
  adata_int = sc.read_h5ad('outputs/1_atlas/1B_preIntBenchmark/spy_'+i+'_2k.h5ad')
  sc.pp.neighbors(adata_int, use_rep = repDict[i])
  oup = scib.metrics.metrics(adata, adata_int, batch_key = 'study',
            label_key = 'l2_celltype', embed = repDict[i], cluster_key = 'cluster',
            ari_=True, nmi_=True, silhouette_=True, pcr_=True, cell_cycle_=True,
            isolated_labels_=True, isolated_labels_f1_=True, isolated_labels_asw_=True,
            graph_conn_=True, kBET_=True, lisi_graph_=True, ilisi_=True, clisi_=True,
            hvg_score_=False, trajectory_=False, organism='human', n_cores=20)
  oup.to_csv('outputs/1_atlas/1B_preIntBenchmark/tallyScib/scib_'+i+'_2k.txt')

print("Python-based methods done.")

# ## Start looping R-based
for i in ['regress','fastmnn','harmony','rpca','cca']:
  print("Generating txt file for:", i)
  adata_int = scib.preprocessing.read_seurat('outputs/1_atlas/1B_preIntBenchmark/seu_'+i+'_2k.rds')
  # rpca and cca died at read_seurat. Tried on RStudio and it worked. Investigate the rpy2 warning.
  sc.pp.neighbors(adata_int, use_rep = repDict[i])
  print("sc.pp.neighbors done")
  oup = scib.metrics.metrics(adata, adata_int, batch_key = 'study',
            label_key = 'l2_celltype', embed = repDict[i], cluster_key = 'cluster',
            ari_=True, nmi_=True, silhouette_=True, pcr_=True, cell_cycle_=True,
            isolated_labels_=True, isolated_labels_f1_=True, isolated_labels_asw_=True,
            graph_conn_=True, kBET_=True, lisi_graph_=True, ilisi_=True, clisi_=True,
            hvg_score_=False, trajectory_=False, organism='human', n_cores=20)
  print("oup done")
  print(type(oup))
  oup.to_csv('outputs/1_atlas/1B_preIntBenchmark/tallyScib/scib_'+i+'_2k.txt')


print("R-based methods done.")

print(paste0(date(), " - 1Bii done."))
