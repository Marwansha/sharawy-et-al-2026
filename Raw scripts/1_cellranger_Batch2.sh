#!/bin/bash
################################################################################
################################################################################
# File name: 01d__cellRanger_align_allbatch.sh
# Author: M.R (adapted from scripts from M.ON & Y.A)
################################################################################
################################################################################
# Step: Per-library alignment of FASTQ reads, valid barcode detection
# Effector script
################################################################################
################################################################################

################################################################################
# SLURM options
#SBATCH --job-name=CellRanger7
#SBATCH --output=/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/logs/CRv7_final__%A_%a.log
#SBATCH --mem=75G
#SBATCH --ntasks=16
#SBATCH --array=89-192
#SBATCH -p geh
################################################################################

SAMPLE_NUM=${SLURM_ARRAY_TASK_ID}
PROJECT="scRNA_NS_IAV_COV"
LABEX_MI="/pasteur/helix/projects/LabExMI"
EIP="/pasteur/helix/projects/evo_immuno_pop"
PROJECT_DIR="${LABEX_MI}/singleCell/V3/${PROJECT}"
LOG_DIR="${PROJECT_DIR}/data/02_aligned/02_NovaSeq_full/STARsolo_CRv7_comparisons/logs"
FASTQ_DIR_FULL="${PROJECT_DIR}/data/01_raw/02_NovaSeq_full"
BAM_DIR_FULL="${PROJECT_DIR}/data/02_aligned/02_NovaSeq_full/CR_V7"
REFDIR="${LABEX_MI}/singleCell/V3/scRNA_NS_IAV_COV/data/references/human_sars_iav_2024"

# white list of barcodes provided by 10x
CBwhitelist="${EIP}/single_cell/resources/important_files/3M-february-2018.txt"
QC_DIR_FULL="${PROJECT_DIR}/results/01_aligned_QC/02_NovaSeq_full/"


################################################################################
# Setup

# load modules
module load bcl2fastq
module load cellranger/7.2.0

FASTQ_DIR=${FASTQ_DIR_FULL}
OUT_DIR=${BAM_DIR_FULL}
REFDIR_CR="${REFDIR}"

echo "input dir: ${FASTQ_DIR}"
echo "output dir: ${OUT_DIR}"



cd ${OUT_DIR}

LIB_COUNT=`wc -l ${OUT_DIR}/scrnaseq_sample_list_full_wide.txt | cut  -d ' ' -f 1`

# get lane and flowcell identifiers per sample (i.e., library)
SAMPLE_LINE=`awk -F"\t" -v LIB="L${SAMPLE_NUM}" '{if ($1 == LIB) print $0}' ${OUT_DIR}/scrnaseq_sample_list_full_wide.txt`


LIBID=`echo $SAMPLE_LINE | cut  -d ' ' -f1`
POOLID=`echo $SAMPLE_LINE | cut  -d ' ' -f2`
R1=`echo $SAMPLE_LINE | cut  -d ' ' -f5`
R2=`echo $SAMPLE_LINE | cut  -d ' ' -f6`
PROT=`echo $SAMPLE_LINE | cut  -d ' ' -f3`
FASTQ_PATH=`echo $SAMPLE_LINE | cut  -d ' ' -f7`
FASTQ_PROJ=`echo $SAMPLE_LINE | cut  -d ' ' -f8`

TMP_DIR=`mktemp -d`
chmod 770 -R $TMP_DIR



echo "Project: ${PROJECT}"
echo "Sample: ${LIBID}"

start=`date +%s`



  mkdir $OUT_DIR/${LIBID}_CR7
  cellranger count --id="${LIBID}_CR7" \
	           --project ${FASTQ_PROJ} \
                   --fastqs=${FASTQ_PATH}/ --sample=${LIBID} \
                   --transcriptome=${REFDIR_CR} \
                   --localcores=$SLURM_NTASKS --localmem=40 \
                   --expect-cells=10000 --output-dir $OUT_DIR/${LIBID}_CR7
  chmod -R 770 ${OUT_DIR}/${LIBID}_CR7




end=`date +%s`
runtime=$((end-start))
echo 'finished alignment'
echo $runtime
echo "Sample: ${LIBID}"

