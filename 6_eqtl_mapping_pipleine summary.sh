#!/bin/bash
################################################################################
# QTL mapping: from WGS genotypes + single-cell pseudobulk to credible sets
# (simplified overview: paths, SLURM settings and file bookkeeping omitted)
#
# Software: PCAForQTL, MatrixEQTL, SuSiE (susieR), R / data.table
#
# The same pipeline was run on different feature matrices (step 0b):
#   - lineage level (L1) and cell type level (L2)
#   - per condition (NS, IAV, COV)
#   - response QTLs: log2 fold change of IAV - NS and COV - NS
#   - UTR-isoform usage QTLs: UTR isoform usage index as the feature
# Only the feature matrix and its PCs change; steps 2 to 4 are identical.
################################################################################


################################################################################
# STEP 0 - INPUTS
################################################################################

# 0a. Genotypes (WGS): one predictor matrix per chromosome (donors x variants),
#     plus a variant annotation file (chr, position, ID)

# 0b. Features: one matrix per cell type x condition (donors x features)
#       expression : pseudobulk logCPM per gene
#       response   : log2FC of stimulated vs NS (IAV-NS, COV-NS), per donor
#       UTR QTL    : UTR isoform usage index per gene
#     + feature annotation (chr, start, end)


################################################################################
# STEP 1 - PRINCIPAL COMPONENTS AS COVARIATES (PCAForQTL)
# Computed separately for every feature matrix: per cell type, per cell type x
# condition, or on the log2FC matrix for response QTL mapping.
################################################################################
# For each feature matrix:
#   - reshape to donors x features, drop zero-variance features
#   - PCA on centered and scaled data (prcomp)
#   - number of informative PCs chosen with the elbow method (PCAForQTL::runElbow)
#   - first 15 PCs saved, with the elbow value, and merged back as covariates
Rscript PCs.R


################################################################################
# STEP 2 - cis-QTL MAPPING (MatrixEQTL)
# One run per cell type x condition x chromosome, repeated for the observed data
# (perm 0) and for up to 100 permutations (perm 1-100).
################################################################################
# Per run:
#   - keep donors present in genotypes, features and covariates
#   - rank-based inverse normal transformation of each feature across donors
#   - linear model: feature ~ genotype + covariates (PCs, ...)
#   - cis window: +/- 200 kb of the feature; all variant-feature tests kept
#     (p-value threshold = 1) and the best p-value per feature recorded
#   - permutations: donor labels shuffled (genotype vs phenotype) within the
#     cohort, giving the null distribution for step 4
Rscript MatrixEQTL_core.R \
    --feature_file   ${FEATURES} \
    --predictor_file ${GENOTYPES_CHR} \
    --covariate_file ${PCS} \
    --dist 200000 --pvalue 1 \
    --perm ${PERM}                  # 0 = observed, 1..100 = permutations
# Output: summary statistics (beta, t-stat, p-value, R2, SE, cis distance)
#         + best p-value per feature for every permutation


################################################################################
# STEP 3 - STATISTICAL FINE-MAPPING (SuSiE)
# Run on the summary statistics of each cell type x condition x chromosome,
# for the observed data and one permuted dataset.
################################################################################
# Per feature, in the 200 kb cis window:
#   - features with at least 50 variants in the window
#   - SuSiE on the MatrixEQTL summary statistics, using LD from the donors'
#     genotypes, up to 10 independent signals (components) per feature
#   - 95% coverage credible sets, with a purity filter (min |r| within the set)
#   - posterior inclusion probability (PIP) and log Bayes factor (lbf) per
#     variant and component
Rscript Susie_core.R \
    --summary_stats_file ${ASSOC} \
    --predictor_file ${GENOTYPES_CHR} \
    --cis_dist 200000 --min_nb_in_window 50 \
    --susie_coverage 0.95 --n_pred_max 10


################################################################################
# STEP 4 - FDR, CREDIBLE SETS AND INDEX VARIANTS
################################################################################
# FDR is computed per cell type x condition by comparing observed and permuted
# data: each signal (feature x SuSiE component) is ranked by its lbf (non-
# converged SuSiE runs set to lbf = 0), and
#     FDR(t) = [permuted signals above t / number of permutations] / observed signals above t
# (made monotonic). The effective number of tests per feature (Neff) is
# estimated from the permuted best p-values (beta distribution fit) and can be
# used to stratify the FDR.
Rscript computeFDR_core.R
# Output per cell type x condition:
#   - FDR per feature and signal
#   - credible sets (95%), kept for signals passing the FDR threshold
#   - index variant per signal (highest-lbf component, top PIP variant)
