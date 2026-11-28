#!/bin/bash
################################################################################
# Alignment and genetic demultiplexing (simplified overview)
# Paths, SLURM settings and sample bookkeeping are omitted on purpose.
# Software: Cell Ranger 7.2.0, popscle (dsc-pileup, demuxlet, freemuxlet)
################################################################################


################################################################################
# STEP 1 - ALIGNMENT (per library)
# Reads aligned and counted against a combined reference:
# human + SARS-CoV-2 + influenza A virus (IAV)
################################################################################

# Standard 5' / 3' gene expression libraries
cellranger count \
    --id=${LIBRARY} \
    --fastqs=${FASTQ_DIR} \
    --sample=${LIBRARY} \
    --transcriptome=${HUMAN_SARS_IAV_REFERENCE} \
    --expect-cells=10000

# Libraries with CITE-seq (gene expression + antibody capture)
cellranger count \
    --id=${LIBRARY}_withProtein \
    --transcriptome=${HUMAN_SARS_IAV_REFERENCE} \
    --libraries=${LIBRARY_CSV} \
    --feature-ref=${FEATURE_REF_CSV} \
    --expect-cells=10000
# ${LIBRARY_CSV} lists two rows: "Gene Expression" and "Antibody Capture" FASTQs


################################################################################
# STEP 2 - GENETIC DEMULTIPLEXING (per library)
# Pooled donors are assigned to cells from their genotypes.
# Input genotypes: imputed donor VCF, filtered on imputation quality (R2 >= 0.3),
# MAF >= 0.05 and restricted to exonic variants, subset to donors in the pool.
################################################################################

# 2a. Count reads supporting each variant, per cell barcode
popscle dsc-pileup \
    --sam possorted_genome_bam.bam \
    --vcf ${POOL_DONOR_VCF} \
    --group-list barcodes.tsv \
    --out ${LIBRARY}_pileup

# 2b. Demuxlet: assign each barcode to a donor (singlet) or flag it as a
#     doublet, using known donor genotypes
popscle demuxlet \
    --plp ${LIBRARY}_pileup \
    --vcf ${POOL_DONOR_VCF} \
    --group-list barcodes.tsv \
    --field GT \
    --out ${LIBRARY}_demuxlet
# Output: ${LIBRARY}_demuxlet.best
#   -> SNG.BEST.GUESS (donor ID), DROPLET.TYPE (SNG/DBL), DIFF.LLK.SNG.DBL

# 2c. Freemuxlet: genotype-free demultiplexing (no reference VCF), used for
#     one library where donor genotypes were not used; assumes 16 donors
popscle freemuxlet \
    --plp ${LIBRARY}_pileup \
    --group-list barcodes.tsv \
    --nsample 16 \
    --out ${LIBRARY}_freemuxlet
