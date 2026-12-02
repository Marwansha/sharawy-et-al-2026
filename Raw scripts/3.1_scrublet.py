#!/usr/bin/env python
import scanpy as sc
import scrublet as scr
import os
import argparse
import  pandas as pd
print("done")


parser = argparse.ArgumentParser()
parser.add_argument("-n", "--number", required=True, type=int, help="adata_no")
args = parser.parse_args()

###only work with version3.7.16 idk why
#import os

# Corrected loop range
for pool_num in range(args.number, args.number + 1):
    #file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L{pool_num}_CR7/outs/filtered_feature_bc_matrix.h5"
    file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L{pool_num}_CR7_withP/outs/filtered_feature_bc_matrix.h5"
    adata = sc.read_10x_h5(file_path)

    scrub_log = scr.Scrublet(adata.X, expected_doublet_rate=0.1)
    doublet_scores_log, predicted_doublets_log = scrub_log.scrub_doublets(n_prin_comps=30, 
                                                                         mean_center=False, 
                                                                         normalize_variance=False,
                                                                         log_transform=True)
    predicted_doublets_log = scrub_log.call_doublets(threshold=0.2)
    adata.obs["scr"]=predicted_doublets_log
    adata.obs["scr_score"]=scrub_log.doublet_scores_obs_
    
    
    
    output_path = os.path.join("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/doublets/scrublet/", f"L{pool_num}.csv")
    adata.obs[["scr", "scr_score"]].to_csv(output_path)
    ##adata.obs.loc[:,["scr","scr_score"]].to_csv(f"/pasteur/zeus/projets/p02/LabExMI/singleCell/V3/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/dd_scrublet/{pool_num}csv")



