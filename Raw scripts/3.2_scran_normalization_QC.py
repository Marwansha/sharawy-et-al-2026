#!/usr/bin/env python
import numpy as np
import doubletdetection
import tarfile
import matplotlib.pyplot as plt
import os
import argparse
import sys
import pandas as pd
import scanpy as sc
import argparse
import leidenalg
from scipy import sparse

import scranPY

# Corrected argument parsing
parser = argparse.ArgumentParser()
parser.add_argument("-n", "--number", required=True, type=int, help="adataGF_number")
args = parser.parse_args()

# Adjusted path
##os.chdir('/pasteur/zeus/projets/p02/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/cellbender')

# Corrected loop range
for pool_num in range(args.number, args.number + 1):
    file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L{pool_num}_CR7/outs/filtered_feature_bc_matrix.h5"

    adata = sc.read_10x_h5(file_path)
    adata.var_names_make_unique()
    print(f'done reading_h5_of_library{pool_num}')
adata.obs["library"]=str(args.number)
def dd(adata):
    clf = doubletdetection.BoostClassifier(
        n_iters=50,
        clustering_algorithm="louvain",
        standard_scaling=True,
        pseudocount=0.1,
        n_jobs=-1,
    )
    
    raw_counts = adata.X
    zero_genes = (np.sum(raw_counts, axis=0) == 0).A.ravel()
    raw_counts = raw_counts[:, ~zero_genes]
    d_d = clf.fit(raw_counts).predict(p_thresh=1e-16, voter_thresh=0.49)
    print("fit done")
    doublet_score = clf.doublet_score()
    adata.obs["doublet_dd"] = d_d
    adata.obs["dd_score"] = doublet_score
    adata.obs["dd_score"] = adata.obs["dd_score"].astype(int)
    # Corrected path
    f = doubletdetection.plot.convergence(clf, save=f'/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/doublets/dd_figures/convergence_test_{args.number}.pdf', show=True, p_thresh=1e-16, voter_thresh=0.49)
    return adata
adata = dd(adata)
################################################################

demux_df = pd.read_csv(f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/02_demultiplexing/new/L{pool_num}/{pool_num}_pile.best", sep='\s')

demux_df['sample_id'] = demux_df.apply(lambda row: row['SNG.BEST.GUESS'] if row['DROPLET.TYPE'] == 'SNG'
                                               else ('DBL'), axis=1)
barcode_to_sample_id = dict(zip(demux_df['BARCODE'], demux_df['sample_id']))
adata.obs['sample_id'] = adata.obs.index.map(barcode_to_sample_id)


barcode_dict= dict(zip(demux_df['BARCODE'], demux_df['DROPLET.TYPE']))
adata.obs['type'] = adata.obs.index.map(barcode_dict)
########
llk_dict= dict(zip(demux_df['BARCODE'], demux_df['DIFF.LLK.SNG.DBL']))
adata.obs['diff_LLK'] = adata.obs.index.map(llk_dict)
########

# Create 'demuxlet_DBL' labels
adata.obs["demuxlet_DBL"] = "SNG"
adata.obs.loc[adata.obs['sample_id'] == 'doublet', "demuxlet_DBL"] = "DBL"


# mitochondrial genes, "MT-" for human, "Mt-" for mouse
adata.var["mt"] = adata.var_names.str.startswith("MT-")
# ribosomal genes
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
# hemoglobin genes
adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True
)

adata.obs.drop(columns=['pct_counts_in_top_50_genes', 'pct_counts_in_top_100_genes', 'pct_counts_in_top_200_genes', 'pct_counts_in_top_500_genes',"log1p_total_counts_hb"],inplace=True)

for pool_num in range(args.number, args.number + 1):
    df_scr =pd.read_csv(f"/pasteur/zeus/projets/p02/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/doublets/scrublet/L{pool_num}.csv")
    adata.obs["scr"]=df_scr.scr.values
    adata.obs["scr_score"]=df_scr.scr_score.values




lower_lim = np.quantile(adata.obs.n_genes_by_counts.values, 0.02)
adata.obs["low_counts"] ="false"

adata.obs.loc[adata.obs.n_genes_by_counts < lower_lim,"low_counts"]="Low"

adata.obs["Cryptic_doublet"] ="false"
adata.obs.loc[(adata.obs.demuxlet_DBL == "SNG") & ((adata.obs.doublet_dd == 1.0) | (adata.obs.scr == True)), "Cryptic_doublet"] = "DBL"

# Corrected loop range and path
for pool_num in range(args.number, args.number + 1):
    adata.var_names_make_unique()
    adata.write_h5ad(f"/pasteur/zeus/projets/p02/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/Pre_QC/adata{pool_num}.h5ad")
    print(f'done saving preqc{pool_num}')

adata = adata[adata.obs.pct_counts_mt < 20]
adata = adata[adata.obs.demuxlet_DBL =="SNG"]
adata = adata[adata.obs.low_counts =="false"]
adata = adata[adata.obs.Cryptic_doublet =="false"]

print("sum of non mapped removed cells {adata.obs['sample_id'].isna().sum()}")
adata = adata[~adata.obs['sample_id'].isna()]

adata.obs.drop("Cryptic_doublet", axis=1, inplace=True)
adata.obs.drop("low_counts", axis=1, inplace=True)

adata_pp = adata.copy()

sc.pp.normalize_total(adata_pp)
sc.pp.log1p(adata_pp)
sc.pp.highly_variable_genes(adata_pp, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata_pp = adata_pp[:, adata_pp.var.highly_variable]
print('normalize for scran')
sc.pp.pca(adata_pp, n_comps=15)
sc.pp.neighbors(adata_pp,n_neighbors=80)
sc.tl.leiden(adata_pp, key_added="groups",resolution=0.35)
print(adata_pp.obs.groups.value_counts())
adata.obs["groups"]= adata_pp.obs.groups
del adata_pp

adata.X=adata.X.toarray()
scranPY.compute_sum_factors(adata, clusters='groups', parallelize=True, algorithm='CVXPY', max_size=3000, plotting=True,
    lower_bound=0.4, normalize_counts=True, log1p=True ,layer="scran")
print(f'done scran_gene{pool_num}')

adata.layers["scran"]= sparse.csr_matrix(adata.layers["scran"])
adata.layers["scran"]=adata.layers["scran"].astype("float32")

df=pd.read_csv("/pasteur/zeus/projets/p02/LabExMI/singleCell/V3/design_experiments_V3/MIV3_singleCell_DonorsPerLIB_V3.tsv",sep="\t")
filtered_df = df[df['LIB'] == f'L{args.number}']

# Print the filtered DataFrame
print(filtered_df)
filtered_df['genotyping_ID'] = filtered_df['genotyping_ID'].str.replace('_', '-')

# Create a dictionary mapping the adjusted genotyping_ID to cond
condition_map = filtered_df.set_index('genotyping_ID')['cond'].to_dict()
adata.obs['condition'] = adata.obs['sample_id'].map(condition_map)
adata.obs['condition'] = adata.obs['condition'].astype('category')

expected_categories = ['COV', 'IAV', 'NS']

# Check for categories not in the expected list
unexpected_categories = adata.obs['condition'].cat.categories.difference(expected_categories)

if not unexpected_categories.empty:
    print("Found unexpected categories:", unexpected_categories)
else:
    print("gg_All categories are as expected")
    
print('done adding condition coloumn layer')


print(f"sum of non mapped condition cells {adata.obs['condition'].isna().sum()}")


# Corrected loop range and path
for pool_num in range(args.number, args.number + 1):
    adata.var_names_make_unique()
    adata.write_h5ad(f"/pasteur/zeus/projets/p02/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/Post_QC/adata{pool_num}.h5ad")

    print(f'done saving {pool_num}')
