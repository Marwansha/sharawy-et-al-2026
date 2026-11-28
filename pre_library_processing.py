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


parser = argparse.ArgumentParser()
parser.add_argument("-n", "--number", required=True, type=int, help="adataGF_number")
args = parser.parse_args()

# Adjusted path


# Corrected loop range
for pool_num in range(args.number, args.number + 1):
    if 152 < pool_num < 169:
        file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L{pool_num}_CR7_withP/outs/filtered_feature_bc_matrix.h5"
    
        adata = sc.read_10x_h5(file_path,gex_only=False)
        adata.var_names_make_unique()
        adata.obs["library"]=str(args.number)
        print(f'done reading_h5_of_library{pool_num}_CITESEQ')
        antibody_features= adata[:, adata.var["feature_types"] == "Antibody Capture"].var.index
        feature_counts = adata[:, adata.var.index.isin(antibody_features)].X.toarray()  
        for i, feature in enumerate(antibody_features):
            adata.obs[feature] = feature_counts[:, i]
                
        adata=adata[:,~( adata.var["feature_types"] == "Antibody Capture")].copy()    
        
    else:
        file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L{pool_num}_CR7/outs/filtered_feature_bc_matrix.h5"
    
        adata = sc.read_10x_h5(file_path)
        adata.var_names_make_unique()
        print(f'done reading_h5_of_library{pool_num}')
        adata.obs["library"]=str(args.number)
        

print("pre_dd")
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

demux_df = pd.read_csv(f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/02_demultiplexing/new/L{pool_num}/{pool_num}_pile.best", sep='\s+')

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
adata.obs.loc[adata.obs['sample_id'] == 'DBL', "demuxlet_DBL"] = "DBL"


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
    df_scr =pd.read_csv(f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/doublets/scrublet/L{pool_num}.csv",index_col="Unnamed: 0")
    adata.obs["scr"]=df_scr.scr.values
    adata.obs["scr_score"]=df_scr.scr_score.values




adata.obs["low_counts"] ="false"

adata.obs.loc[adata.obs.n_genes_by_counts < 500,"low_counts"]="Low_no_genes"

adata.obs["Cryptic_doublet"] ="false"
adata.obs.loc[(adata.obs.demuxlet_DBL == "SNG") & ((adata.obs.doublet_dd == 1.0) & (adata.obs.scr == True)), "Cryptic_doublet"] = "DBL"

# Corrected loop range and path
for pool_num in range(args.number, args.number + 1):
    adata.var_names_make_unique()
    adata.write_h5ad(f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/Pre_QC/adata{pool_num}.h5ad")
    print(f'done saving preqc{pool_num}')



