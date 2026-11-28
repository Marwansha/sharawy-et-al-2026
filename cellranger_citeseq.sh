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
#SBATCH --job-name=01cs
#SBATCH --output=/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/logs/CITESEQ__%A_%a.log
#SBATCH --mem=60G
#SBATCH --ntasks=16
#SBATCH --array=154-168
#SBATCH -p geh
################################################################################



# LOG_DIR="${PROJECT_DIR}/logs"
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
REFDIR_CR="/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/data/references/human_sars_iav_2024/"

echo "input dir: ${FASTQ_DIR}"
echo "output dir: ${OUT_DIR}"
#mkdir -p -m 770 ${OUT_DIR}
txt="/pasteur/helix/projects/LabExMI//singleCell/V3/scRNA_NS_IAV_COV/data/01_raw/02_NovaSeq_full/" 

FILE="${txt}/scrnaseq_sample_list_full_wide.txt"
FASTQ_DIR="${txt}/B17009-2_Fc56_GEX/rawdata/R2-210624/"
declare -A PROT_DICT=(
    ["153"]="P1"
    ["154"]="P2"
    ["155"]="P3"
    ["156"]="P4"
    ["157"]="P5"
    ["158"]="P6"
    ["159"]="P7"
    ["160"]="P8"
    ["161"]="P9"
    ["162"]="P10"
    ["163"]="P11"
    ["164"]="P12"
    ["165"]="P13"
    ["166"]="P14"
    ["167"]="P15"
    ["168"]="P16"
)

LIB_COUNT=$(wc -l < ${FILE})

PROTEIN_LINE=$(grep -E "^${PROT_DICT[$SAMPLE_NUM]}" "$FILE")

LIBID=`echo $PROTEIN_LINE | cut  -d ' ' -f1`
POOLID=`echo $PROTEIN_LINE | cut  -d ' ' -f2`
R1=`echo $PROTEIN_LINE | cut  -d ' ' -f5`
R2=`echo $PROTEIN_LINE | cut  -d ' ' -f6`
PROT=`echo $PROTEIN_LINE | cut  -d ' ' -f3`



LIBRARY_LINE=$(grep -E "L${SAMPLE_NUM}" "$FILE" | grep -v "TRUE")

POOLID_RNA=`echo $LIBRARY_LINE | cut  -d ' ' -f2`
LIBID_RNA=`echo $LIBRARY_LINE | cut  -d ' ' -f1`
R1_RNA=`echo $LIBRARY_LINE | cut  -d ' ' -f5`
R2_RNA=`echo $LIBRARY_LINE | cut  -d ' ' -f6`

TMP_DIR=$(mktemp -d)
mkdir -p ${TMP_DIR}/PROT
mkdir -p ${TMP_DIR}/RNA

IFS=',' read -r -a R1_ARRAY <<< "$R1"
IFS=',' read -r -a R2_ARRAY <<< "$R2"

for r1_file in "${R1_ARRAY[@]}"; do
    cp "${FASTQ_DIR}/${r1_file}.fastq.gz" ${TMP_DIR}/PROT/
done

for r2_file in "${R2_ARRAY[@]}"; do
    cp "${FASTQ_DIR}/${r2_file}.fastq.gz" ${TMP_DIR}/PROT/
done

# Copy the RNA files
IFS=',' read -r -a R1_RNA_ARRAY <<< "$R1_RNA"
IFS=',' read -r -a R2_RNA_ARRAY <<< "$R2_RNA"

for r1_rna_file in "${R1_RNA_ARRAY[@]}"; do
    cp "${FASTQ_DIR}/${r1_rna_file}.fastq.gz" ${TMP_DIR}/RNA/
done

for r2_rna_file in "${R2_RNA_ARRAY[@]}"; do
    cp "${FASTQ_DIR}/${r2_rna_file}.fastq.gz" ${TMP_DIR}/RNA/
done




echo "Files copied to temporary directory: ${TMP_DIR}"
ls ${TMP_DIR}/PROT
ls ${TMP_DIR}/RNA


echo 'prepare CITE-seq files'
echo "fastqs,sample,library_type" > ${TMP_DIR}/library_${LIBID_RNA}.csv
echo "${TMP_DIR}/PROT,${LIBID},Antibody Capture" >> ${TMP_DIR}/library_${LIBID_RNA}.csv
echo "${TMP_DIR}/RNA,${LIBID_RNA},Gene Expression" >> ${TMP_DIR}/library_${LIBID_RNA}.csv


cp "${TMP_DIR}/library_${LIBID_RNA}.csv" "${txt}/library_${LIBID_RNA}.csv"

less ${TMP_DIR}/library_${LIBID_RNA}.csv 

chmod 770 -R $TMP_DIR



################################################################################
# Run cellranger: alignment

echo "Project: ${PROJECT}"
echo "Sample: ${LIBID}"

start=`date +%s`

cd ${OUT_DIR}
mkdir $OUT_DIR/${LIBID_RNA}_CR7_withP
  
  cellranger count --id="${LIBID_RNA}_CR7_withP" \
                   --transcriptome=${REFDIR_CR} \
                   --libraries=${TMP_DIR}/library_${LIBID_RNA}.csv \
                   --feature-ref=${FASTQ_DIR_FULL}/feature_ref.csv \
                   --localcores=$SLURM_NTASKS --localmem=40 \
                   --expect-cells=10000 --output-dir $OUT_DIR/${LIBID_RNA}_CR7_withP
  
chmod -R 770 ${OUT_DIR}/${LIBID_RNA}_CR7_withP



rm -r ${TMP_DIR}


end=`date +%s`
runtime=$((end-start))
echo 'finished alignment'
echo $runtime
