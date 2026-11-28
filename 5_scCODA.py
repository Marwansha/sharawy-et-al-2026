#!/usr/bin/env python
"""
Cell type compositional analysis with scCODA (simplified overview)
Paths omitted on purpose.

Tools: pertpy (scCODA implementation)
Input: cell counts per sample x cell type + donor metadata
"""

import pertpy as pt


# ------------------------------------------------------------------------------
# 1. READ COMPOSITIONAL DATA
# ------------------------------------------------------------------------------
# Table of cell counts: one row per sample, one column per cell type,
# with donor covariates (age, sex, CMV serostatus, smoking) stored alongside.
counts = load_composition_data("cell_counts_per_sample.h5ad")


# ------------------------------------------------------------------------------
# 2. MODEL WITH AGE x SEX INTERACTION
# ------------------------------------------------------------------------------
model_interaction = pt.tl.Sccoda()
data_interaction = model_interaction.prepare(
    counts,
    formula="age+sex+CMV+Smoke+age:sex",
    reference_cell_type="automatic",                    # reference chosen automatically
    automatic_reference_absence_threshold=0.001,        # among cell types present in nearly all samples
)
model_interaction.run_nuts(data_interaction, rng_key=10)


# ------------------------------------------------------------------------------
# 3. MODEL WITHOUT AGE x SEX INTERACTION (additive effects only)
# ------------------------------------------------------------------------------
model_additive = pt.tl.Sccoda()
data_additive = model_additive.prepare(
    counts,
    formula="age+sex+CMV+Smoke",
    reference_cell_type="automatic",
    automatic_reference_absence_threshold=0.001,
)
model_additive.run_nuts(data_additive, rng_key=10)

# These two models are the ones reported in the paper.
