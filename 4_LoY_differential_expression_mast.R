#!/usr/bin/env Rscript
################################################################################
# Differential expression between LoY and non-LoY cells (MAST)
# Single-cell level, one run per cell type, all conditions (NS + IAV + COV)
# pooled, with condition included in the model.
# (simplified overview: paths, parallelization and gene lists omitted)
#
# Software: MAST (zlm hurdle model, mixed effects), SingleCellExperiment
################################################################################

library(MAST); library(SingleCellExperiment); library(data.table)

# ------------------------------------------------------------------------------
# 1. LOAD DATA AND SELECT ONE CELL TYPE (celltype_L2)
# ------------------------------------------------------------------------------
# Single-cell object with a LoY call per cell (LoY / nonLoY), donor, run, condition
sca    <- readRDS("single_cell_object_with_LoY_calls.RDS")
sca_ct <- sca[, colData(sca)$celltype_L2 == celltype]


# ------------------------------------------------------------------------------
# 2. COVARIATE: CELLULAR DETECTION RATE (CDR)
# ------------------------------------------------------------------------------
# Fraction of genes detected per cell, scaled, computed within the cell type.
# Y-chromosome and pseudo-autosomal (PAR) genes are excluded from this
# calculation so the CDR is not driven by the loss of Y itself.
colData(sca_ct)$cngeneson <- scaled_cdr(sca_ct, exclude = c(Y_genes, PAR_genes))


# ------------------------------------------------------------------------------
# 3. FILTERS
# ------------------------------------------------------------------------------
# Genes: detected in at least 20% of the cells of that cell type
sca_ct <- sca_ct[freq(sca_ct) >= 0.20, ]

# Donors: keep donors with at least N LoY cells (cell-type specific because
# LoY cell numbers differ: 10 for NK.dim and MONO.CD14, 3 for MONO.CD16,
# 5 by default, 0 for Tregs), so each donor contributes both cell states.
sca_ct <- sca_ct[, donors_with_enough_LoY_cells(sca_ct, min_cells = N)]


# ------------------------------------------------------------------------------
# 4. MODEL (MAST hurdle model with random effects)
# ------------------------------------------------------------------------------
# Per gene, two components: (i) probability of detection (logistic) and
# (ii) expression level in detected cells (continuous), each with:
#   fixed effects : CDR, LoY status (the test), condition
#   random effects: donor and sequencing run
fit <- zlm(
    ~ cngeneson + final_loy_call + condition + (1 | sample_id) + (1 | run),
    sca    = sca_ct,
    method = "glmer",            # mixed-effects fit
    ebayes = FALSE
)

# Likelihood-ratio test of the LoY term on both components together (hurdle test)
res <- summary(fit, doLRT = "final_loy_call<non-reference level>")$datatable


# ------------------------------------------------------------------------------
# 5. RESULTS
# ------------------------------------------------------------------------------
# Per gene: hurdle p-value, BH-adjusted p-value, logFC and z (continuous
# component), SE, and gene type (X / Y / PAR / autosome).
# Genes are processed in parallel chunks (50 workers).
