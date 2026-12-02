#!/bin/bash
########################################################################
# QTL mapping from WGS genotypes and single-cell pseudobulk phenotypes
# (simplified overview: paths, SLURM settings and file bookkeeping omitted)
#
# Four R scripts run in this order: all in Raw scripts
#   1. PCs.R              -> principal components of each phenotype matrix
#   2. MatrixQTL_core.R  -> tests every variant near every feature (association)
#   3. Susie_core.R       -> fine-maps the associations (which variants, how many signals)
#   4. computeFDR_core.R  -> estimates FDR by comparing observed vs permuted data
#
# Software: PCAForQTL, MatrixEQTL, susieR (SuSiE), R / data.table
#
# THE SAME PIPELINE WAS APPLIED TO DIFFERENT PHENOTYPE MATRICES
# -----------------------------------------------------------------------------
#  Grouping of cells (one matrix, one QTL map each):
#     - cell type (L2) x condition (NS, IAV, COV)
#     - lineage (L1)   x condition (NS, IAV, COV)
#
#  Phenotype in the matrix (donors x features):
#     - gene expression (logCPM)                               -> eQTL
#     - log fold change of the response, IAV - NS or COV - NS  -> response eQTL
#     - weighted UTR index (WUI, from 0 to 1, see WUI script)  -> isoform-usage QTL
#
#  Only the input matrix (and the PCs computed from it) changes.
#  The four scripts are identical for every analysis.


# STEP 0 - INPUTS
################################################################################
# Genotypes (WGS)     : one variant x donor matrix per chromosome + variant positions
# Phenotype matrix    : donors x features (genes), one matrix per analysis above
# Feature annotation  : chromosome, start and end of each feature
# Covariates          : per donor, the PCs from step 1 and the sequencing batch


################################################################################
# STEP 1 - PCs.R : PRINCIPAL COMPONENTS OF THE PHENOTYPE MATRIX
################################################################################
# What the script does:
#   Expression is driven by many hidden factors (cell composition, technical
#   noise, ...). To remove them, the script summarizes each phenotype matrix by
#   its principal components, which are then used as covariates in the QTL model.
#   For each matrix it:
#     - arranges the data as donors x features and drops features with no variance
#     - runs a PCA on centered and scaled data (prcomp)
#     - picks the number of informative PCs with the elbow method (PCAForQTL)
#     - saves the first 15 PCs per donor, with the elbow value
# Run on every matrix: per cell type x condition, per lineage x condition, and
# on the log fold change matrices (IAV / NS, COV / NS).
Rscript PCs.R


################################################################################
# STEP 2 - MatrixEQTL_core.R : ASSOCIATION BETWEEN VARIANTS AND FEATURES
################################################################################
# What the script does:
#   For one matrix and one chromosome, it asks, for every feature, whether the
#   genotype of each nearby variant is associated with the feature across donors.
#     - keeps donors that have genotypes, phenotypes and covariates
#     - for each feature, within a celltype and condition, applies an inverse rank transformation across donors
#       (values are ranked and mapped onto a normal distribution)
#     - tests every variant within 200 kb of the feature with a linear model:
#           feature  ~  genotype  +  PCs  +  batch_number + age + sex + pct_intronic_read + pct_exonic reads 
#     - reports the effect size, test statistic and p-value of every variant-
#       feature pair, and the best p-value for each feature
#   It is run once on the real data (perm 0) and on up to 100 permutations
#   (perm 1-100). In a permutation the donor labels of the genotypes are
#   shuffled, which breaks any true genotype-phenotype link but keeps the LD
#   structure; these runs show what results look like when there is no real QTL.
Rscript MatrixQTL_core.R \
    --feature_file   ${PHENOTYPE_MATRIX} \
    --feature_annot  ${FEATURE_ANNOTATION} \
    --predictor_file ${GENOTYPES_CHR} \
    --covariate_file ${PCS_AND_BATCH} \
    --dist 200000 --pvalue 1 \
    --perm ${PERM}                 # 0 = observed, 1..100 = permutations
# Output: best p-value per feature for every permutation; full variant-by-
#         feature statistics for the real data (perm 0) and the first permutation


################################################################################
# STEP 3 - Susie_core.R : FINE-MAPPING OF THE ASSOCIATIONS
################################################################################
# What the script does:
#   Many neighbouring variants are correlated (LD), so a strong association is
#   shared by a whole region and does not tell which variant is causal. SuSiE
#   uses the association statistics and the LD between variants to estimate,
#   for each feature:
#     - how many independent signals exist (up to 10)
#     - for each signal, the probability that each variant is the causal one
#       (posterior inclusion probability, PIP)
#     - a 95% credible set: the smallest group of variants that contains the
#       causal variant with 95% probability
#     - a log Bayes factor (lbf) measuring how strong each signal is
#   Inputs are the z-scores from step 2 (z = sign(beta) * |qnorm(p / 2)|) and the
#   genotype correlation across donors. Only features with more than 50 variants
#   in the 200 kb window are analysed. Each variant is assigned to the signal
#   where its PIP is highest. Credible sets with low purity (minimum absolute
#   correlation within the set below 0.5) are dropped by SuSiE.
#   Run on the real data (perm 0) and on the first permutation (perm 1).
Rscript Susie_core.R \
    --summary_stats_file ${ASSOC} \
    --predictor_file ${GENOTYPES_CHR} \
    --cis_dist 200000 --min_nb_in_window 50 \
    --susie_coverage 0.95 --n_pred_max 10


################################################################################
# STEP 4 - computeFDR_core.R : FALSE DISCOVERY RATE, CREDIBLE SETS, INDEX VARIANTS
################################################################################
# What the script does:
#   Decides which signals are real. A signal is one SuSiE component of one
#   feature, represented by its top variant.
#     - signals from the real and the permuted data are pooled and ranked by lbf
#       (signals from fits that did not converge get lbf = 0)
#     - at each lbf threshold:
#           FDR = (permuted signals above it) / (real signals above it)
#       i.e. how many "discoveries" would also appear by chance
#     - the effective number of independent tests per feature (Neff) is estimated
#       from the best p-values of the 100 permutations; it can be used to
#       stratify the FDR, but this was not the default
#   Finally it writes, for every signal: its FDR, its 95% credible set with the
#   total probability of the set, and its index variant (top PIP variant).
#   Signals are then selected with an FDR threshold (5%).
Rscript computeFDR_core.R
