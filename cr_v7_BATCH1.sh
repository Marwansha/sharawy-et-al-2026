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
#SBATCH --output=/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/logs/CRv7_finalB1__%A_%a.log
#SBATCH --mem=45G
#SBATCH --ntasks=18
#SBATCH --array=12-14
#SBATCH -p geh,depgg,gehbigmem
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

BASE_PATH="/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/01_raw/02_NovaSeq_full"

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

LIB_COUNT=`wc -l /pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/01_raw/02_NovaSeq_full/scrnaseq_sample_list_wideB1.txt | cut  -d ' ' -f 1`

# get lane and flowcell identifiers per sample (i.e., library)
SAMPLE_LINE=`awk -F"\t" -v LIB="L${SAMPLE_NUM}" '{if ($1 == LIB) print $0}' /pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/01_raw/02_NovaSeq_full/scrnaseq_sample_list_wideB1.txt`

LIBID=`echo $SAMPLE_LINE | cut -d ' ' -f1`
R1=`echo $SAMPLE_LINE | cut -d ' ' -f2`
R2=`echo $SAMPLE_LINE | cut -d ' ' -f3`
#LIB=$(echo $SAMPLE_LINE | awk '{print $1}')
#R1_FILES_RAW=$(echo $SAMPLE_LINE | awk '{print $2}')
#R2_FILES_RAW=$(echo $SAMPLE_LINE | awk '{print $3}')

FASTQ_DIRS=$(echo "$R1 $R2" | tr ' ' '\n' | tr ',' '\n' | xargs -I{} dirname ${BASE_PATH}/{} | sort -u | tr '\n' ',' | sed 's/,$//')

# Prepare sample names
SAMPLE_NAMES=$(echo $R1 | tr ',' '\n' | xargs -I{} basename {} | sed 's/_R1.fastq.gz//' | sort -u | tr '\n' ',' | sed 's/,$//')

# Example debug output
echo "FASTQ_DIRS: ${FASTQ_DIRS}"
echo "SAMPLE_NAMES: ${SAMPLE_NAMES}"
TMP_DIR=`mktemp -d`
chmod 770 -R $TMP_DIR



echo "Project: ${PROJECT}"
echo "Sample: ${LIBID}"
#for path in ${FASTQ_DIRS//,/ }; do
  #cd $path
  # Rename R1 files
  #for file in ${LIBID}_R1.fastq.gz; do
    #NEW_NAME=$(echo $file | sed 's/\(.*\)_R1\.fastq\.gz/\1_S1_L001_R1_001.fastq.gz/')
    #mv "$file" "$NEW_NAME"
  #done
  # Rename R2 files
  #for file in ${LIBID}_R2.fastq.gz; do
    #NEW_NAME=$(echo $file | sed 's/\(.*\)_R2\.fastq\.gz/\1_S1_L001_R2_001.fastq.gz/')
    #mv "$file" "$NEW_NAME"
  #done
#done
cd ${OUT_DIR}
start=`date +%s`



  mkdir $OUT_DIR/${LIBID}_CR7
  cellranger count --id="${LIBID}_CR7" \
                   --fastqs=${FASTQ_DIRS}/ --sample=${LIBID} \
                   --transcriptome=${REFDIR_CR} \
                   --localcores=$SLURM_NTASKS --localmem=45 \
                   --expect-cells=10000 --output-dir $OUT_DIR/${LIBID}_CR7  
  chmod -R 770 ${OUT_DIR}/${LIBID}_CR7


#fi
rm -r ${TMP_DIR}
# chmod -R 770 ${OUT_DIR}/${LIBID}.Aligned.sortedByCoord.out.bam

end=`date +%s`
runtime=$((end-start))
echo 'finished alignment'
echo $runtime
echo "Sample: ${LIBID}"

