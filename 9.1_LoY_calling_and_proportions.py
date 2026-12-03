#!/usr/bin/env python
"""
Loss of Y (LoY) in single cells: Y expression, quality control, LoY calling
and per-donor LoY proportions (simplified overview; paths omitted on purpose)

Tools: scanpy, pandas, numpy
Input: annotated single-cell object (raw counts + metadata), reference GTF,
       WGS-derived Y-chromosome coverage per donor

Summary of the workflow
-----------------------
1. DATA
   Annotated single-cell object with 1,539,515 cells (raw counts, sample, sex,
   age, run, batch, condition, cell type L1/L2/L3, QC metrics). WGS-derived
   chromosome Y coverage per donor (coverage on Y / coverage on autosomes) is
   mapped to cells through the WGS ID and used only to validate the calls.

2. Y EXPRESSION PER CELL
   Y genes = all genes annotated on chrY in the reference GTF (137 present in
   the object). For every cell, the raw counts of these genes are summed
   (y_total) and divided by the cell's total counts (y_total_ratio). Cells from
   women (no Y chromosome) are the noise reference for the calling.

3. QUALITY CONTROL 
   second round of quality control on the data to prevent low counts cells to be flagged as LoY (false positives).
   Low-quality cells are flagged on their number of genes and total counts,
   relative to cells of the same lineage in the same group of cells.

4. LoY CALLING
   Done in men only, on all cells, from y_total and y_total_ratio.

5. AGGREGATION
   LoY cells counted per donor and cell type, on men and cells passing new_QC.
"""

import numpy as np
import pandas as pd
import scanpy as sc


# ------------------------------------------------------------------------------
# STEPS 1-2. DATA AND Y EXPRESSION PER CELL
# ------------------------------------------------------------------------------
adata = sc.read_h5ad("annotated_single_cell_object.h5ad")
adata.X = adata.layers["raw"].copy()                      # raw counts

# Y genes from the reference annotation (gene names and gene IDs)
gtf = pd.read_csv("genes.gtf", sep="\t", comment="#",
                  names=["chromosome", "source", "feature", "start", "end",
                         "score", "strand", "frame", "attribute"])
chrY = gtf[(gtf.chromosome == "chrY") & (gtf.feature == "gene")]
all_Y = set(chrY.attribute.str.extract('gene_name "([^"]+)"')[0]) | \
        set(chrY.attribute.str.extract('gene_id "([^"]+)"')[0])

sc.pp.normalize_total(adata, target_sum=10000)            # library-size normalization
ad = adata[:, adata.var.index.isin(all_Y)].copy()         # keep the 137 Y genes

ad.obs["y_total"]          = np.ravel(ad.layers["raw"].sum(axis=1))   # raw Y counts per cell
ad.obs["y_total_ratio"]    = ad.obs["y_total"] / adata.obs["total_counts"]
ad.obs["y_sum_normalized"] = np.ravel(ad.X.sum(axis=1))              # normalized Y expression

# WGS Y coverage per donor
ad.obs["DNA_Ychr_coverage"] = ad.obs.wgs_ID.map(y_coverage_per_donor)




# ------------------------------------------------------------------------------
# STEP 3. QUALITY CONTROL
# ------------------------------------------------------------------------------
# A cell is low quality if its log1p(number of genes) OR its log1p(total counts)
# is below the 5th percentile of its group. Both sexes are included.
metrics = ["log1p_n_genes_by_counts", "log1p_total_counts"]



# ---  groups = lineage x sequencing run ---------------
#     Run-specific thresholds, because depth and quality vary between runs. per lineage since celltypes acorss lineages have different distributions of counts and genes.
thresholds = (ad.obs.groupby(["lineage", "run"])[metrics]
                    .quantile(q=0.05).reset_index())
thresholds.columns = ["lineage", "run", "thresh_genes", "thresh_counts"]

obs = ad.obs.reset_index().merge(thresholds, on=["lineage", "run"], how="left").set_index("index")
low_genes  = obs["log1p_n_genes_by_counts"] < obs["thresh_genes"]
low_counts = obs["log1p_total_counts"]      < obs["thresh_counts"]

ad.obs["new_QC"] = np.where(low_genes | low_counts, True, False)   # True = low quality
# 91,975 cells flagged. Against round 1: 69,974 failed both, 21,221 failed only
# round 1, 22,001 failed only round 2, 1,426,319 passed both.
# LoY is called on all cells; new_QC is applied afterwards, when cells are counted.


# ------------------------------------------------------------------------------
# STEP 4. LoY CALLING (men only)
# ------------------------------------------------------------------------------
male = ad.obs.sex == "male"

# 4a. Basic call: no Y count at all
ad.obs["loy_basic"] = np.where(~male, "female",
                      np.where(ad.obs.y_total == 0, "LoY", "non-LoY"))      # 15,096 LoY cells

# 4b. Stringent call: Y signal within the noise level of women
#     Thresholds = 99th percentile of Y signal in female cells
thresh_ratio = ad.obs.loc[~male, "y_total_ratio"].quantile(0.99)           # 0.0002
thresh_raw   = ad.obs.loc[~male, "y_total"].quantile(0.99)                 # 2 counts
stringent = male & (ad.obs.y_total_ratio <= thresh_ratio) & (ad.obs.y_total <= thresh_raw)
ad.obs["loy_stringent"] = np.where(~male, "female", np.where(stringent, "LoY", "non-LoY"))
# 4,404 male cells are LoY by 4b but not by 4a (trace Y counts, close to noise)

# 4c. Final call. Cells with trace Y counts (4b only) are called LoY only in
#     donors that clearly carry LoY: more than 3% of their male cells have zero
#     Y counts. In other donors this signal is more likely ambient noise.
true_loy_fraction = (ad.obs[male].groupby("sample_id")["loy_basic"]
                                 .apply(lambda x: (x == "LoY").mean()))
high_loy_donors = true_loy_fraction[true_loy_fraction > 0.03].index
# the final run used a fixed list of these donors (30 donors, kept in the notebook)

ad.obs["final_loy_call"] = "non-LoY"
ad.obs.loc[~male, "final_loy_call"] = "female"
ad.obs.loc[ad.obs.loy_basic == "LoY", "final_loy_call"] = "LoY"
ad.obs.loc[(ad.obs.loy_stringent == "LoY") & ad.obs.sample_id.isin(high_loy_donors),
           "final_loy_call"] = "LoY"
# female 857,750 | non-LoY 664,885 | LoY 16,880 (15,096 basic + 1,784 added in 4c)


# ------------------------------------------------------------------------------
# STEP 5. AGGREGATION: LoY CELLS PER DONOR AND CELL TYPE
# ------------------------------------------------------------------------------
# Only men and only cells that pass QC (new_QC == False)
ad_filtered = ad.obs[(ad.obs["new_QC"] == False) & (ad.obs.sex == "male")].copy()
ad_filtered.sample_id = ad_filtered.sample_id.astype(str)

# Cell counts per donor x cell type x LoY call
loy_counts = (ad_filtered.groupby(["sample_id", "celltype_L2", "final_loy_call"])
                         .size().reset_index(name="cell_count"))

# One row per donor x cell type, with LoY and non-LoY counts as columns
final_counts = loy_counts.pivot_table(
    index=["sample_id", "celltype_L2"],
    columns="final_loy_call",
    values="cell_count",
    fill_value=0,
).reset_index()

final_counts["total_cells"] = final_counts["LoY"] + final_counts["non-LoY"]

# LoY percentage = LoY cells / all male cells of that donor and cell type
final_counts["loy_percentage"] = (
    final_counts["LoY"] / (final_counts["LoY"] + final_counts["non-LoY"])
) * 100
final_counts["loy_percentage"] = final_counts["loy_percentage"].fillna(0)

# Donor metadata: age, sex, smoking, CMV serostatus, WGS Y coverage
ad.obs["CMV"] = 0
ad.obs.loc[ad.obs.sample_id.isin(
    cmv[cmv.new_final_cmv == "CONFIDENT_Positive"].sample_id.unique()), "CMV"] = 1
ad.obs["SMOKING"] = 0
ad.obs.loc[ad.obs.ACTIVE_SMOKER == "Yes", "SMOKING"] = 1

metadata_cols = ["AGE", "sex", "SMOKING", "CMV", "DNA_Ychr_coverage"]
sample_metadata = ad.obs.groupby("sample_id")[metadata_cols].first()
for col in metadata_cols:
    final_counts[col] = final_counts["sample_id"].map(sample_metadata[col])

# The same aggregation was repeated per donor x lineage (L1) and per donor
# (global LoY). For plots, donor x group values based on 2 cells or fewer are
# not shown.
