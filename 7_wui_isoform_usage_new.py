#!/usr/bin/env python
"""
Weighted UTR Index (WUI): one isoform-usage score per gene, per cell type and
condition (simplified overview; paths omitted on purpose)

Input : pseudobulk UTR-isoform counts (scUTRquant), samples x UTR isoforms,
        with each isoform annotated to its gene
Output: table of WUI per gene for every cell type x condition

WUI summarizes, in a single number between 0 and 1, which UTR isoforms of a
gene are used. Isoforms are ranked by length and get evenly spaced weights:
2 isoforms -> short = 0, long = 1; 3 isoforms -> 0, 0.5, 1; and so on.
Low WUI = usage concentrated on short UTR isoforms;
high WUI = usage concentrated on long UTR isoforms.
"""

import numpy as np
import pandas as pd


def compute_wui(counts, isoform_order_value):
    """
    counts              : samples x isoforms count matrix for ONE gene
    isoform_order_value : per-isoform length measure (wt_raw_all), used to rank isoforms
    """
    # 1. Total expression of the gene (all isoforms, all samples)
    total = counts.sum()
    if total < 1:
        return np.nan                                   # gene not expressed

    # 2. Usage ratio of each isoform = isoform counts / gene counts
    usage = counts.sum(axis=0) / total

    # 3. Keep isoforms that are actually used
    used = usage > 0
    usage, order_value = usage[used], isoform_order_value[used]

    # 4. Rank isoforms by length; evenly spaced weights from 0 (shortest) to 1 (longest)
    ranks = order_value.argsort().argsort()
    weights = np.linspace(0, 1, len(usage))[ranks]

    # 5. WUI = usage-weighted mean of the isoform weights
    return float(np.sum(weights * usage))


# ------------------------------------------------------------------------------
# Run for every cell type x condition and every gene with > 1 UTR isoform
# ------------------------------------------------------------------------------
results = []
for celltype_condition, subset in pseudobulk_by_celltype_condition:
    for gene, isoforms in subset.groupby_gene():
        if isoforms.n_isoforms > 1:                     # needs at least 2 isoforms
            results.append({
                "gene": gene,
                "celltype_condition": celltype_condition,
                "WUI": compute_wui(isoforms.counts, isoforms.wt_raw_all),
            })

wui = pd.DataFrame(results)     # WUI per gene x cell type x condition
# These WUI values are the "feature" matrices used for UTR-isoform usage QTL mapping.
