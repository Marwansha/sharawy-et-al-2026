#!/usr/bin/env python
import numpy as np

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
parser.add_argument("-n", "--number", required=True, type=int, help="adata_preQC_number")
args = parser.parse_args()

# Adjusted path


# Corrected loop range
for pool_num in range(args.number, args.number + 1):
    file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/03_Pre_QC/adata{pool_num}.h5ad"
    
    adata=sc.read_h5ad(file_path)
    print(adata)
    demux_df = pd.read_csv(f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/02_demultiplexing/new/L{pool_num}/{pool_num}_pile.best", sep='\t')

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
    adata.obs["Cryptic_doublet"] ="SNG"
    adata.obs.loc[(adata.obs.demuxlet_DBL == "SNG") & ((adata.obs.doublet_dd == 1.0) & (adata.obs.scr == True)), "Cryptic_doublet"] = "DBL"
    #adata.obs['Cryptic_doublet'] = adata.obs['Cryptic_doublet'].cat.add_categories(["genetic_DBL"])
    adata.obs.loc[adata.obs.demuxlet_DBL == "DBL" , "Cryptic_doublet"] = "genetic_DBL"

    # Filtering the data according to the specified conditions
    adata = adata[adata.obs.pct_counts_mt < 20].copy()
    adata = adata[adata.obs.low_counts == "false"].copy()
    adata = adata[adata.obs.Cryptic_doublet == "SNG"].copy()
    adata = adata[(adata.obs.total_counts > 1500) & (adata.obs.pct_counts_hb < 10)].copy()  
    
    # Remove entries with missing 'sample_id' / demuxket didnt find the droplet
    adata = adata[~(adata.obs['sample_id'].isna())].copy()
    
    # Drop the 'low_counts' column
    adata.obs.drop("low_counts", axis=1, inplace=True)
    
    # Store raw data in layers
    adata.layers["raw"] = adata.X
    
    adata_pp = adata.copy()
########   

###   100 knn 0.25 for 146 , rest 0.3 res 100 knn to overcome scran htreseshid for minimumn 30 cell per culster 
    sc.pp.normalize_total(adata_pp)
    sc.pp.log1p(adata_pp)
    sc.pp.highly_variable_genes(adata_pp, min_mean=0.0125, max_mean=3, min_disp=0.5)
    adata_pp = adata_pp[:, adata_pp.var.highly_variable]
    print('normalize for scran')
    sc.pp.pca(adata_pp, n_comps=30)
    sc.pp.neighbors(adata_pp,n_neighbors=200)
    sc.tl.leiden(adata_pp, key_added="groups",resolution=0.15)
    print(adata_pp.obs.groups.value_counts())
    adata.obs["groups"]= adata_pp.obs.groups
    del adata_pp
    
    adata.X=adata.X.toarray()
    scranPY.compute_sum_factors(adata, clusters='groups', parallelize=True, algorithm='CVXPY', max_size=3000, plotting=True,
        lower_bound=0.4, normalize_counts=True, log1p=True ,layer="scran")
    print(f'done scran_gene{pool_num}')
    adata.layers["scran"]= sparse.csr_matrix(adata.layers["scran"])
    adata.layers["scran"]=adata.layers["scran"].astype("float32")
    
    adata.obs.drop("groups", axis=1, inplace=True)
    df=pd.read_csv("/pasteur/helix/projects/LabExMI/singleCell/V3/design_experiments_V3/results/MIV3_singleCell_DonorsPerLIB_V5.tsv",sep="\t")
    df['sex'] =df.sex.replace({0: "female", 1: "male"})
    df['age'] = df['age'].replace({0: "30-40", 1: "40-50", 2: "50-60", 3: "60-70", 4: "70-80"})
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
    
    
    age_map = filtered_df.set_index('genotyping_ID')['age'].to_dict()
    adata.obs['age_group'] = adata.obs['sample_id'].map(age_map)
    adata.obs['age_group'] = adata.obs['age_group'].astype('category')
    
    sex_map = filtered_df.set_index('genotyping_ID')['sex'].to_dict()
    adata.obs['sex'] = adata.obs['sample_id'].map(sex_map)
    adata.obs['sex'] = adata.obs['sex'].astype('category')
    
    
    RUN_map= filtered_df.set_index('genotyping_ID')['RUN'].to_dict()
    adata.obs['run'] = adata.obs['sample_id'].map(RUN_map)
    adata.obs['run'] = adata.obs['run'].astype('category')
    
    
    RUN_map= filtered_df.set_index('genotyping_ID')['wgs_ID'].to_dict()
    adata.obs['wgs_ID'] = adata.obs['sample_id'].map(RUN_map)
    adata.obs['wgs_ID'] = adata.obs['wgs_ID'].astype('category')
    
    adata.X=adata.layers["raw"]
    
    adata.write_h5ad(f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/04_Post_QC/adata{pool_num}.h5ad")
