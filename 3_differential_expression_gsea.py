#!/usr/bin/env python
"""
Differential expression and gene set enrichment (simplified overview)
Run once per cell type x condition (NS / IAV / COV). Paths omitted on purpose.

Tools: scanpy, PyDESeq2 (steps 1-3, Python); fgsea + msigdbr (step 4, R)
Input: pseudobulk object from Part D (sample x cell type, summed raw counts)
"""

import numpy as np, pandas as pd, scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


# ------------------------------------------------------------------------------
# 1. LOAD PSEUDOBULK AND SELECT ONE CELL TYPE x CONDITION
# ------------------------------------------------------------------------------
pdata = sc.read_h5ad("pseudobulk.h5ad")

sub = pdata[(pdata.obs.celltype_L2 == celltype)
            & (pdata.obs.condition == condition)
            & (pdata.obs.psbulk_n_cells > 4)].copy()      # >= 5 cells per pseudobulk sample


# ------------------------------------------------------------------------------
# 2. FILTER LOWLY EXPRESSED GENES (per cell type)
# ------------------------------------------------------------------------------
# "genes_to_drop" is a precomputed file listing, for each cell type, the genes
# with mean logCPM < 1 in that cell type. These genes are removed before testing.
genes_to_drop = pd.read_csv("genes_to_drop.csv")           # columns: celltype, gene
drop = genes_to_drop.loc[genes_to_drop.celltype == celltype, "gene"]
sub = sub[:, ~sub.var_names.isin(drop)].copy()


# ------------------------------------------------------------------------------
# 3. DIFFERENTIAL EXPRESSION (PyDESeq2)
# ------------------------------------------------------------------------------
# MAIN MODEL: within one cell type and one condition, test the effect of age,
# sex, CMV serostatus and condition-specific antibody titers, adjusting for
# batch and intronic read fraction.
design = {
    "NS":  "~ Batch + introns + SEX + AGE + CMV",
    "IAV": "~ Batch + introns + SEX + AGE + CMV + log_FLUA",
    "COV": "~ Batch + introns + SEX + AGE + CMV + log_NP + log_RBD_WUHAN",
}[condition]

dds = DeseqDataSet(adata=sub, design=design, refit_cooks=True)
dds.deseq2()

# One Wald test per covariate of interest (SEX, AGE, CMV, antibody titers)
results = {}
for covariate in ["SEX", "AGE", "CMV"]:                    # + titers where in the design
    stats = DeseqStats(dds, contrast=contrast_vector[covariate])
    stats.summary()
    results[covariate] = stats.results_df                  # log2FC, stat, pvalue, padj

# OTHER MODELS (same idea, different design / contrast):
#  - Per cell type across conditions: IAV vs NS, COV vs NS, IAV vs COV
#  - Additional environmental and clinical variables (see paper Methods)


# ------------------------------------------------------------------------------
# 4. GENE SET ENRICHMENT (fgsea, run in R on the DESeq2 output tables)
# ------------------------------------------------------------------------------
# For each contrast (condition effect, NP, spike/RBD, influenza titer, ...), take
# every tested gene in one cell type x condition, rank it by the DESeq2 Wald
# statistic ("stat": signed, positive = higher with the covariate) and run fgsea
# on three MSigDB collections: GO Biological Process, Hallmark and Reactome.
# fgsea returns NES, p-value and BH-adjusted p-value per pathway.
#
#   library(data.table); library(fgsea); library(msigdbr)
#
#   collections <- list(
#     GO_BP    = split(msigdbr("Homo sapiens", collection="C5", subcollection="GO:BP")$gene_symbol, ...gs_name),
#     Hallmark = split(msigdbr("Homo sapiens", collection="H")$gene_symbol, ...gs_name),
#     Reactome = split(msigdbr("Homo sapiens", collection="C2", subcollection="CP:REACTOME")$gene_symbol, ...gs_name)
#   )
#
#   for (each celltype x condition in the DESeq2 table) {
#     ranks <- setNames(sub$stat, sub$gene)               # ranked by Wald stat
#     for (each collection) {
#       fgsea(pathways = collection, stats = ranks,
#             minSize = 10, maxSize = 500, eps = 0)       # pathway size 10-500 genes
#     }
#   }
#   -> one table of NES / pval / padj per celltype x condition x collection
