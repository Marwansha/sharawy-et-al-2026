#!/bin/bash
################################################################################
# X-chromosome inactivation (XCI) from single-cell RNA-seq: allele-specific
# expression on chrX in women, scLinaX, and downstream processing
# (simplified overview: paths, SLURM settings and logging omitted)
#
# Software: samtools, bcftools, cellsnp-lite 1.2.3, ANNOVAR, scLinaX (R), R / data.table
#
# Idea: in women, one X chromosome is inactivated in each cell. Reading the
# alleles of heterozygous SNPs in chrX transcripts tells, for each cell, which
# X is active (Xa) and how much RNA still comes from the inactive X (Xi).
# Pipeline: BAM (women, chrX) -> allele counts per cell (cellsnp-lite) ->
# annotation and SNP QC -> scLinaX (active X per cell) -> own processing of the
# raw scLinaX output to quantify escape from XCI and XCI skew.
################################################################################


################################################################################
# STEP 0 - INPUTS
################################################################################
# - Cell Ranger BAM per library, cell barcode metadata (donor, condition, sex,
#   cell type), barcode list
# - WGS genotypes of chrX, phased (Shapeit5), lifted over to hg38:
#     non-PAR variants (all donors), PAR1 and PAR2 variants (women only)
# - Correspondence between single-cell sample IDs and WGS IDs
# Steps 1 and 2 had already been run on a previous branch of the analysis
# (BRANCH_april_2025) and are listed here for completeness.


################################################################################
# STEP 1 - KEEP chrX READS OF WOMEN AND SPLIT BY DONOR x CONDITION
################################################################################
# 1a. Per library: keep only chrX-aligned reads from cells of female donors
#     (library 146 excluded because of poor quality)
python3 step1_filter_bam.py --metadata metadata.csv --bam_input ${LIBRARY}.bam \
    --bam_output ${LIBRARY}.chrX_female.bam --library ${LIBRARY_NB} \
    --chromosome X --column-filter sex=female

# 1b. Split each BAM by donor x condition (using cell barcodes), sort, and merge
#     the pieces of the same donor x condition coming from different libraries
python3 step2_split_from_metadata.py --metadata metadata.csv --bam_input ${BAM} \
    --cols_to_group sample_id condition --target_col barcode_unique
samtools sort ...
sh launch_merge_conditions.sh

# 1c. Keep donors that have WGS genotypes, index the BAMs, and write the list of
#     cell barcodes of each donor x condition


################################################################################
# STEP 2 - HETEROZYGOUS SNPs OF EACH DONOR
################################################################################
# Allele-specific expression can only be read at SNPs where the donor is
# heterozygous. For each donor:
#   - extract the donor from the non-PAR, PAR1 and PAR2 VCFs
#   - keep heterozygous genotypes only
#   - concatenate PAR1 + non-PAR + PAR2 into one chrX VCF
bcftools view -s ${WGS_ID} ${nonPAR_VCF} | bcftools view -i 'GT="het"' -Oz > het_nonPAR.bcf
bcftools view -s ${WGS_ID} ${PAR1_VCF}   | bcftools view -i 'GT="het"' -Oz > het_PAR1.bcf
bcftools view -s ${WGS_ID} ${PAR2_VCF}   | bcftools view -i 'GT="het"' -Oz > het_PAR2.bcf
bcftools concat het_PAR1.bcf het_nonPAR.bcf het_PAR2.bcf -o het_chrX.vcf


################################################################################
# STEP 3 - ALLELE COUNTS PER CELL (cellsnp-lite)- check sclinaX pipeline
################################################################################
# For every cell, count the reads (UMIs) carrying the reference and the
# alternative allele at each heterozygous SNP of that donor.
cellsnp-lite -s ${DONOR_CONDITION}.bam \
    -b ${DONOR_CONDITION}.barcodes.txt \
    -R het_chrX.vcf \
    --chrom=X --refseq genome.fa \
    --UMItag UB --minCOUNT 1 --minMAF 0.00001 --minMAPQ 20 \
    -O ${DONOR_CONDITION}.X.snp.call
# Output: reference (DP-AD), alternative (AD) and other (OTH) allele counts per
# cell x SNP. Chromosome names are then harmonized (chrX -> X).


################################################################################
# STEP 4 - SUMMARY TABLE OF ALLELE COUNTS- check sclinaX pipeline
################################################################################
# An R script provided by the scLinaX authors (RCODE_process_cellsnp.r) converts
# each cellsnp-lite output to a table: SNP, chromosome, position, REF, ALT, cell
# barcode, REF count, ALT count, OTHER count. The tables of all donor x condition
# samples are concatenated, with a Sample_ID column.
Rscript RCODE_process_cellsnp.r ${SAMPLES} ${AD} ${DP} ${OTH} ${BASE_VCF} ${SUMMARY}


################################################################################
# STEP 5 - SNP ANNOTATION (ANNOVAR, hg38)- check sclinaX pipeline
################################################################################
# Each SNP is annotated with its gene and region (refGene, ensGene), dbSNP ID
# (avsnp150), and allele frequencies in 1000 Genomes (EAS, SAS, EUR) and
# gnomAD v3.1.2.
table_annovar.pl ${SNP_LIST} humandb -buildver hg38 \
    -protocol refGene,ensGene,avsnp150,EAS.sites.2015_08,SAS.sites.2015_08,EUR.sites.2015_08,gnomad312_genome \
    -operation g,g,f,f,f,f,f -nastring NA


################################################################################
# STEP 6 - QC OF SNPs AND CELLS - check sclinaX pipeline
################################################################################
# Allele counts, SNP annotation, the list of all barcodes and the cell metadata
# are merged and filtered. Output: table of QC-passed SNP counts per cell
# (Ye_QC_passed_SNP_df.tsv.gz), the input of scLinaX.
Rscript merge_annotation_and_QC.r ${SUMMARY} ${ANNOVAR_OUTPUT} ${ALL_BARCODES} metadata.csv.gz


################################################################################
# STEP 7 - scLinaX (RUN_scLinaX.R)
################################################################################
# For each cell, scLinaX decides which of the two X alleles is expressed from
# the active X, using the allele counts at heterozygous SNPs in genes that are
# known to be inactivated (reference XCI status shipped with the package) and
# a PBMC reference (AIDA) for quality control. Output: active X call per cell
# and allele-specific counts per cell, SNP and gene.
#
#   scLinaX_run(ASE_df = ASE_table, XCI_ref = XCI_ref, QCREF = AIDA_QCREF,
#       Inactive_Gene_ratio_THR = 0.05, SNP_DETECTION_DP = 30,
#       SNP_DETECTION_MAF = 0.1, QC_total_allele_THR = 10,
#       HE_allele_cell_number_THR = 50, REMOVE_ESCAPE = TRUE,
#       PVAL_THR = 0.01, RHO_THR = 0.5)
#
# Three runs were made:
#   1. default filters (SNPs filtered on depth 30, MAF 0.1, total allele count 10)
#   2. no filtering on depth, MAF and allele count (all depths set to 0)
#   3. as 2, but with Sample_ID set to the donor so that the NS, IAV and COV
#      cells of one donor are analyzed together (same X called active across
#      conditions). Used for all downstream analyses.
# Results are summarized overall, per cell type (L2) and per cell type x condition.
Rscript RUN_scLinaX.R


################################################################################
# STEP 8 - PROCESSING OF THE RAW scLinaX OUTPUT (process_scLinaX_results.R)
################################################################################
# The raw scLinaX results are processed with our own code to count reads from
# the active (Xa) and inactive (Xi) X and to quantify XCI escape and skew.
#
# 8a. Clean the calls
#     - add WGS ID, genotypes, cell type and lineage (B, CD4, CD8, NK, myeloid,
#       progenitors) to each allele count
#     - remove cells with ambiguous active-X calls (both alleles called active)
#     - reassign the gene class of genes on PAR boundaries (XG, SPRY3)
#
# 8b. Phase every SNP from the data (not from WGS phasing, which did not work well
#     over long distances). For each donor x SNP, compare the REF and ALT counts
#     between cells whose active X is allele A or B; the allele that follows the
#     active X is called, with a binomial test (BH-adjusted) for confidence.
#
# 8c. Count Xa and Xi reads for each SNP in each cell, with the exception of XIST,
#     for which the allele with the most reads is forced onto the inactive X.
#
# 8d. Per cell: sum Xa and Xi reads over inactive genes, escape genes and PAR genes.
#     Leakage = Xi reads / all X reads. Cells with more Xi than Xa reads (leakage > 0.5)
#     are removed (inconsistent Xa call).
#
# 8e. Quantification
#     - escape per gene = Xi reads / (Xi + Xa reads), per gene x lineage x donor x
#       condition (genes with more than 30 informative reads); genes classified as
#       PAR, non-PAR escape or non-PAR inactive
#     - escape per lineage and donor, split by escape status, and its association
#       with age (linear model on rank-normalized values, BH-adjusted)
#     - XCI skew per donor x lineage = (fraction of cells with allele A active - 0.5)^2,
#       corrected for sampling variance p(1-p)/n; association with age (lineages
#       with more than 50 cells)
#     - stimulation effect on escape (NS vs IAV, NS vs COV): beta-binomial mixed model
#     - association of escape with ISG and inflammatory response scores (adjusted for age)
#     - SNPs with non-synonymous variants expressed from the active X in donors with
#       strongly skewed XCI (annotated with SNPnexus)
Rscript process_scLinaX_results.R
