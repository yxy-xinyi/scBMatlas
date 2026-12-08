import pickle
import pandas as pd
from pyscenic.utils import modules_from_adjacencies, load_motifs
from pyscenic.prune import prune2df, df2regulons
from pyscenic.rss import regulon_specificity_scores


# # Extract regulons for HSPC use case
#for iseed in [13, 17, 19, 23, 29]:
for iseed in [11, 31, 37, 41, 43]:
  df = load_motifs(f'outputs/3_TF/SCENIC_outputs/5runs/oupHSPC_downsamp_seed{iseed}.scenic.regulons.csv')
  regulons = df2regulons(df)
  with open(f'outputs/3_TF/SCENIC_outputs/5runs/oupHSPC_downsamp_seed{iseed}.scenic.regulons.pkl', "wb") as f:
    pickle.dump(regulons, f)
