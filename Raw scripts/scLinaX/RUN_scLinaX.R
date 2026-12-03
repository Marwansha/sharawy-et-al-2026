###### RUN scLinaX #########

.libPaths(c("/pasteur/helix/projects/IGSR/R_libraries/sclinaX", "/pasteur/helix/projects/evo_immuno_pop/single_cell/resources/R_libs/4.4.0/"))

# R_install_packages --libs = /pasteur/helix/projects/evo_immuno_pop/single_cell/ressources/R_libs

library(scLinaX)
library(dplyr)
library(vroom)
library(data.table)
LabExMI_ASE_df <- vroom("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/64_QC/Ye_QC_passed_SNP_df.tsv.gz")
LabExMI_ASE_df_apr2025 <- vroom("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_april_2025/64_QC/Ye_QC_passed_SNP_df.tsv.gz")

###### generate annotation data
# LabExMI_metadata <- vroom("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/00_metadata/metadata_2.csv")
# LabExMI_celltype <- LabExMI_metadata %>%
#   select(cell_barcode, celltype_L2) %>%
#   rename(Annotation = celltype_L2)
LabExMI_celltype <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/00_metadata/metadata_2.csv")[, .(cell_barcode, Annotation = celltype_L2)]
LabExMI_celltype_cond <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/00_metadata/metadata_2.csv")[, .(cell_barcode, Annotation = paste(celltype_L2, condition, sep = "_"))]

lineage_annotation <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/30_sclinaX/lin_annot_clean.csv")

#### run ScLinaX with default Filters
scLinaX_res <- scLinaX_run(
  ASE_df = LabExMI_ASE_df, XCI_ref = XCI_ref, QCREF = AIDA_QCREF,
  Inactive_Gene_ratio_THR = 0.05, SNP_DETECTION_DP = 30, SNP_DETECTION_MAF = 0.1, QC_total_allele_THR = 10,
  HE_allele_cell_number_THR = 50, REMOVE_ESCAPE = TRUE, PVAL_THR = 0.01, RHO_THR = 0.5
)

PBMC_summary <- summarize_scLinaX(scLinaX_res, QC_total_allele_THR = 10, Annotation = NULL)
PBMC_summary_celltype <- summarize_scLinaX(scLinaX_res, QC_total_allele_THR = 10, Annotation = LabExMI_celltype)

# scLinaX_res_alt1<-run_scLinaX(ASE_df=LabExMI_ASE_df,XCI_ref=XCI_ref,QCREF=AIDA_QCREF,
#     Inactive_Gene_ratio_THR=0.05,SNP_DETECTION_DP=20,SNP_DETECTION_MAF=0.1,QC_total_allele_THR=10,
#     HE_allele_cell_number_THR=50,REMOVE_ESCAPE=TRUE,PVAL_THR=0.01,RHO_THR=0.5)
# scLinaX_res_alt2<-run_scLinaX(ASE_df=LabExMI_ASE_df,XCI_ref=XCI_ref,QCREF=AIDA_QCREF,
#     Inactive_Gene_ratio_THR=0.05,SNP_DETECTION_DP=30,SNP_DETECTION_MAF=0.1,QC_total_allele_THR=5,
#     HE_allele_cell_number_THR=50,REMOVE_ESCAPE=TRUE,PVAL_THR=0.01,RHO_THR=0.5)
# scLinaX_res_alt3<-run_scLinaX(ASE_df=LabExMI_ASE_df,XCI_ref=XCI_ref,QCREF=AIDA_QCREF,
#     Inactive_Gene_ratio_THR=0.05,SNP_DETECTION_DP=20,SNP_DETECTION_MAF=0.1,QC_total_allele_THR=5,
#     HE_allele_cell_number_THR=50,REMOVE_ESCAPE=TRUE,PVAL_THR=0.01,RHO_THR=0.5)

# PBMC_summary_alt1<-summarize_scLinaX(scLinaX_res_alt1,QC_total_allele_THR=10,Annotation=NULL)
# PBMC_summary_alt2<-summarize_scLinaX(scLinaX_res_alt2,QC_total_allele_THR=5,Annotation=NULL)
# PBMC_summary_alt3<-summarize_scLinaX(scLinaX_res_alt3,QC_total_allele_THR=5,Annotation=NULL)

#### run ScLinaX without Filtering SNPs based on allele count and SNP MAF
scLinaX_res_noFilter <- run_scLinaX(
  ASE_df = LabExMI_ASE_df, XCI_ref = XCI_ref, QCREF = AIDA_QCREF,
  Inactive_Gene_ratio_THR = 0.05, SNP_DETECTION_DP = 0, SNP_DETECTION_MAF = 0, QC_total_allele_THR = 0,
  HE_allele_cell_number_THR = 50, REMOVE_ESCAPE = TRUE, PVAL_THR = 0.01, RHO_THR = 0.5
)

PBMC_summary_noFilter <- summarize_scLinaX(scLinaX_res_noFilter, QC_total_allele_THR = 10, Annotation = NULL)

PBMC_summary_noFilter_celltype <- summarize_scLinaX(scLinaX_res_noFilter, QC_total_allele_THR = 10, Annotation = LabExMI_celltype)

dir.create("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/", recursive = TRUE)
save(LabExMI_ASE_df, scLinaX_res, PBMC_summary, PBMC_summary_celltype, scLinaX_res_noFilter, PBMC_summary_noFilter, PBMC_summary_noFilter_celltype, file = "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/scLinaX_results.RData")


#### run ScLinaX without Filtering SNPs based on allele count and SNP MAF, using IID as Sample_ID
LabExMI_ASE_df <- LabExMI_ASE_df %>% mutate(Sample_ID = gsub("(.*)__.*", "\\1", Sample_ID))
scLinaX_res_noFilter <- run_scLinaX(
  ASE_df = LabExMI_ASE_df, XCI_ref = XCI_ref, QCREF = AIDA_QCREF,
  Inactive_Gene_ratio_THR = 0.05, SNP_DETECTION_DP = 0, SNP_DETECTION_MAF = 0, QC_total_allele_THR = 0,
  HE_allele_cell_number_THR = 50, REMOVE_ESCAPE = TRUE, PVAL_THR = 0.01, RHO_THR = 0.5
)

PBMC_summary_noFilter <- summarize_scLinaX(scLinaX_res_noFilter, QC_total_allele_THR = 10, Annotation = NULL)

PBMC_summary_noFilter_celltype <- summarize_scLinaX(scLinaX_res_noFilter, QC_total_allele_THR = 10, Annotation = LabExMI_celltype)
PBMC_summary_noFilter_celltype_cond <- summarize_scLinaX(scLinaX_res_noFilter, QC_total_allele_THR = 10, Annotation = LabExMI_celltype_cond)

save(LabExMI_ASE_df, scLinaX_res_noFilter, PBMC_summary_noFilter, PBMC_summary_noFilter_celltype, PBMC_summary_noFilter_celltype_cond, file = "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/scLinaX_results__joint_across_conditions.RData")



# reload results with SNPs selected based on presence in WGS.
# x <- load('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_april_2025/70_sclinax/2025_04_12/environnement.RData')
# load("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/scLinaX_results.RData")
load("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/scLinaX_results__joint_across_conditions.RData")
raw_exp_result <- as.data.table(scLinaX_res_noFilter$raw_exp_result)

# define list of informative SNPs sed by ScLinaX & write
X_chr_SNPs_long <- raw_exp_result[, .(ID = unique(SNP_ID))][, data.table(var = c("chr", "pos", "ref", "alt"), value = unlist(strsplit(ID, ":"))), by = ID]
X_chr_SNPs <- dcast(X_chr_SNPs_long, ID ~ var)
X_chr_SNPs[, ID := paste0("chr", ID)]
X_chr_SNPs[, chr := paste0("chr", chr)]

scLina_X_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/30_sclinaX"
data_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08"
scLina_X_output_DIR <- sprintf("%s/scLinaX", data_DIR)
dir.create(scLina_X_output_DIR, recursive = TRUE, showWarnings = FALSE)
fwrite(X_chr_SNPs, file = sprintf("%s/scLinaX_informative_SNP_list_noFilter.tsv", scLina_X_output_DIR))

# obtain correspondance between WGS ID and scLinaX
sc_meta <- fread(sprintf("%s/results/11_final_object_annotated/sc_object/sc_metadata2.csv", LabexMI_DIR))
sample_corresp <- unique(sc_meta[, .(Sample_ID = paste(sample_id, condition, sep = "__"), wgs_ID, condition)])
fwrite(sample_corresp, file = sprintf("%s/results/ZZ_data_export_2026_06_08/scLinaX/sample_corresp.tsv", LabexMI_DIR), sep = "\t", quote = F, row.names = F)
