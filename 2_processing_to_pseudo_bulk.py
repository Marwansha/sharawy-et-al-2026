#!/usr/bin/env python
"""
From per-library Cell Ranger output to ONE annotated-ready AnnData object
(simplified overview: paths, logging and plotting omitted on purpose)

Tools: scanpy, scrublet, DoubletDetection, scranPY, SAM (scanpy.external), decoupler
Input per library: filtered_feature_bc_matrix.h5 + demuxlet output (.best)
"""

import numpy as np, pandas as pd, scanpy as sc, scanpy.external as sce
import scrublet as scr, doubletdetection, scranPY
import decoupler as dc
from scipy import sparse


# ------------------------------------------------------------------------------
# PART A - PER LIBRARY (run once for each of the libraries)
# ------------------------------------------------------------------------------

# 1. Load the filtered count matrix
adata = sc.read_10x_h5("filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()

# 2. Doublet detection, method 1: Scrublet
scrub = scr.Scrublet(adata.X, expected_doublet_rate=0.1)
scrub.scrub_doublets(n_prin_comps=30, mean_center=False,
                     normalize_variance=False, log_transform=True)
adata.obs["scr"] = scrub.call_doublets(threshold=0.2)
adata.obs["scr_score"] = scrub.doublet_scores_obs_

# 3. Doublet detection, method 2: DoubletDetection
clf = doubletdetection.BoostClassifier(n_iters=50, clustering_algorithm="louvain",
                                       standard_scaling=True, pseudocount=0.1)
adata.obs["doublet_dd"] = clf.fit(adata.X).predict(p_thresh=1e-16, voter_thresh=0.49)

# 4. Add demuxlet results: donor ID, singlet/doublet call, log-likelihood
#    Genetic doublets (called by demuxlet) are labelled "DBL"
demux = pd.read_csv("demuxlet_output.best", sep=r"\s+")
adata.obs["sample_id"] = adata.obs_names.map(
    dict(zip(demux.BARCODE, np.where(demux["DROPLET.TYPE"] == "SNG",
                                     demux["SNG.BEST.GUESS"], "DBL"))))

# 5. QC metrics (mitochondrial, ribosomal, hemoglobin genes)
adata.var["mt"]   = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"]   = adata.var_names.str.contains("^HB[^(P)]")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True)

# 6. Flag "cryptic" doublets = same-donor doublets that demuxlet cannot see:
#    called singlet by demuxlet but doublet by BOTH Scrublet and DoubletDetection
# 7. Filter cells
cryptic = (adata.obs.sample_id != "DBL") & (adata.obs.doublet_dd == 1) & (adata.obs.scr)
adata = adata[
    ~cryptic                                   # remove cryptic doublets
    & (adata.obs.sample_id != "DBL")           # remove demuxlet doublets
    & adata.obs.sample_id.notna()              # remove cells demuxlet could not assign
    & (adata.obs.n_genes_by_counts >= 500)     # remove low-gene cells
    & (adata.obs.total_counts > 1500)
    & (adata.obs.pct_counts_mt < 20)
    & (adata.obs.pct_counts_hb < 10)
].copy()

# 8. Keep raw counts
adata.layers["raw"] = adata.X.copy()

# 9. scran normalization (per library)
#    quick clustering -> pooled size factors per cluster -> log-normalized layer
pp = adata.copy()
sc.pp.normalize_total(pp); sc.pp.log1p(pp)
sc.pp.highly_variable_genes(pp, min_mean=0.0125, max_mean=3, min_disp=0.5)
pp = pp[:, pp.var.highly_variable]
sc.pp.pca(pp, n_comps=30)
sc.pp.neighbors(pp, n_neighbors=200)
sc.tl.leiden(pp, key_added="groups", resolution=0.15)
adata.obs["groups"] = pp.obs["groups"]
adata.X = adata.X.toarray()
scranPY.compute_sum_factors(adata, clusters="groups", layer="scran",
                            normalize_counts=True, log1p=True)
adata.layers["scran"] = sparse.csr_matrix(adata.layers["scran"]).astype("float32")
adata.X = adata.layers["raw"]

# 10. Add donor/experiment metadata from the design table
#     (condition NS/IAV/COV, age group, sex, run, WGS ID), matched on donor ID
# 11. Save one h5ad per library


# ------------------------------------------------------------------------------
# PART B - CONCATENATE ALL LIBRARIES INTO ONE OBJECT
# ------------------------------------------------------------------------------
libraries = [sc.read_h5ad(f"adata{i}.h5ad") for i in range(1, 193) if i != 176]
adata = sc.concat(libraries, join="outer")      # union of genes across libraries
adata.obs_names_make_unique()
adata.X = adata.layers["raw"].copy()            # raw counts in .X


# ------------------------------------------------------------------------------
# PART C - SAM EMBEDDING ON THE SINGLE OBJECT
# ------------------------------------------------------------------------------

# C1. Without correction (uncorrected reference embedding)
sam_obj = sce.tl.sam(adata, inplace=True, max_iter=20, k=100)

# C2. With correction for condition and batch
#     -> used downstream for Leiden clustering and cell type annotation
sam_obj.run(batch_key=["Batch", "condition"])


# ------------------------------------------------------------------------------
# PART D - PSEUDOBULK (after Leiden clustering and annotation of the object)
# ------------------------------------------------------------------------------
pdata = dc.get_pseudobulk(
    adata,
    sample_col="id_cond",       # sample_id + condition
    groups_col="celltype_L2",   # cell type
    layer="raw",                # raw counts
    mode="sum",                 # sum counts across cells
    min_cells=5,                # keep sample x cell type groups with >= 5 cells
)
