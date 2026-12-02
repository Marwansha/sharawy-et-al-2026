#!/bin/bash
################################################################################
# Enrichment of GWAS trait signal in immune cell states (scDRS)
# From GWAS summary statistics to disease scores on the pseudobulk object
# (simplified overview: paths, loops over files and cluster settings omitted)
#
# Software: MAGMA, scDRS, scanpy / AnnData
#
# Idea: each GWAS trait is converted into a gene-level score (MAGMA) and then a
# weighted gene set (top 1000 genes). scDRS tests whether these genes are
# expressed more highly than matched control genes in each pseudobulk
# observation (cell type x condition x donor), giving a disease score per
# trait that is summarized per cell type x condition.
# Run once per GWAS trait.
################################################################################


################################################################################
# STEP 0 - INPUTS
################################################################################
# GWAS summary statistics, one file per trait, reformatted to the columns
#   SNP, P (p-value), N (sample size)
# Reference genotype panel (PLINK format) for SNP positions and LD- 1000 Genomes EUR
# Gene coordinates (NCBI build 38)
# Pseudobulk object: samples x genes, normalized logCPM, with a column
#   "ct_cond" = cell type x condition


################################################################################
# STEP 1 - MAGMA: GWAS SNP p-values -> GENE-LEVEL ASSOCIATION
################################################################################
# 1a. Annotate SNPs to genes: a SNP is assigned to a gene if it lies within the
#     gene or within 10 kb upstream / downstream of it
magma \
    --annotate window=10,10 \
    --snp-loc ${REFERENCE_PANEL} \
    --gene-loc NCBI38.gene.loc \
    --out step1

# 1b. For each trait, combine the SNP p-values of each gene into a gene-level
#     p-value and z-score, accounting for LD between SNPs (from the reference panel)
magma \
    --bfile ${REFERENCE_PANEL} \
    --pval ${GWAS_TRAIT} use='SNP,P' ncol='N' \
    --gene-annot step1.genes.annot \
    --out ${TRAIT}


################################################################################
# STEP 2 - REFORMAT MAGMA OUTPUT FOR scDRS
################################################################################
# MAGMA gene results are converted to a table of gene and gene-level p-value,
# with gene identifiers matched to those of the pseudobulk object.


################################################################################
# STEP 3 - scDRS munge-gs: BUILD THE GENE SET OF EACH TRAIT
################################################################################
# Keep the 1000 genes most associated with the trait, each weighted by its
# MAGMA z-score (genes with stronger association count more in the score)
scdrs munge-gs \
    --out-file ${TRAIT}.gs \
    --pval-file ${TRAIT}.tsv \
    --weight zscore \
    --n-max 1000


################################################################################
# STEP 4 - scDRS compute-score: DISEASE SCORE PER OBSERVATION
################################################################################
# For every pseudobulk observation, the score is the weighted expression of the
# trait gene set. It is compared with 1000 control gene sets matched on mean
# expression and variance, giving a normalized score and a Monte Carlo p-value.
#   - input is normalized logCPM (not raw counts)
#   - genes and observations are filtered (flag_filter)
#   - normalized control scores are saved, as they are needed for step 5
python3.8 compute_score.py \
    --h5ad_file pseudo_bulk_ensembl.h5ad \
    --h5ad_species human \
    --gs_file ${TRAIT}.gs \
    --gs_species human \
    --flag_filter True \
    --flag_raw_count False \
    --n_ctrl 1000 \
    --flag_return_ctrl_raw_score False \
    --flag_return_ctrl_norm_score True


################################################################################
# STEP 5 - scDRS downstream analysis: RESULTS PER CELL TYPE x CONDITION
################################################################################
# Observations are grouped by cell type x condition (ct_cond). For each group,
# the observed disease scores are compared with the control scores to test
# whether the trait is enriched in that cell state. Gene-level correlation
# analysis is not run.
python3.8 compute_downstream.py \
    --h5ad_file pseudo_bulk_ensembl.h5ad \
    --score_file ${TRAIT} \
    --cell_type ct_cond \
    --flag_gene False \
    --flag_filter False \
    --flag_raw_count False
# Output per trait: association of the trait with each cell type x condition
