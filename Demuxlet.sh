#!/bin/bash
################################################################################
################################################################################
# File name: 03a__demuxlet.sh
# Author:M.S, M.R.
################################################################################
################################################################################
# Step: Per-library genotype-based barcode demultiplexing
# Effector script
################################################################################
################################################################################



################################################################################
# SLURM options
#SBATCH --job-name=03a_demuxlet_GF_NEW
#SBATCH --output=/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/logs/B2demxult_withpileup__%A_%a.log
#SBATCH --mem=200G
#SBATCH -c  12
#SBATCH --array=162,163,166,167

#SBATCH -p depgg,geh,gehbigmem,common
TASKDIR="/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV"
BAM="/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7"
VCF="/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/02_demultiplexing/per_lib_vcf"
module load graalvm R/3.6.2
module load popscle/0.1-beta
module load samtools/1.10
module load java/1.8.0
module load graalvm/ce-java8-20.0.0
module load picard-tools/2.23.3
module load samtools/1.16
#cd "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/02_demultiplexing/freemuxlet/"

ID=${SLURM_ARRAY_TASK_ID}

cd /pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/02_demultiplexing/pileups/

#gunzip -c ${BAM}/L${ID}_CR7/outs/filtered_feature_bc_matrix/barcodes.tsv.gz > ${BAM}/L${ID}_CR7/outs/filtered_feature_bc_matrix/barcodes_v1.tsv

popscle dsc-pileup --sam /pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L${ID}_CR7/outs/possorted_genome_bam.bam  --vcf ${VCF}/imputed_hg38_R2_0.3_MAF0.05_exons_sorted_${ID}.vcf --group-list /pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/02_aligned/02_NovaSeq_full/CR_V7/L${ID}_CR7/outs/filtered_feature_bc_matrix/barcodes_v1.tsv --out L${ID}_pileup


popscle demuxlet --plp L${ID}_pileup  --out "${TASKDIR}/results/02_demultiplexing/new/L${ID}/${ID}_pile"  --vcf ${VCF}/imputed_hg38_R2_0.3_MAF0.05_exons_sorted_${ID}.vcf --group-list "${BAM}/L${ID}_CR7/outs/filtered_feature_bc_matrix/barcodes_v1.tsv" --field GT
