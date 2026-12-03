
#####################################################################################################################
#####################################################################################################################
################ 						PROCESS scLinaX outputs. 																					 ######################
#####################################################################################################################
#####################################################################################################################

library(data.table)
library(ggplot2)
library(ComplexHeatmap)
library(dplyr)
library(janitor)
library(RColorBrewer)
library(circlize) # for colorRamp2
library(ggrepel)
library(ggrastr)

LabexMI_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/"
source("/pasteur/helix/projects/evo_immuno_pop/users/mrotival/Misc/scRNA_IAV_COV_MIV3/marwan_colors.R")
source("/pasteur/helix/projects/evo_immuno_pop/users/mrotival/Misc/scRNA_IAV_COV_MIV3/deming.r")

############### load genotypes at informative SNPs (from extract_chrX.py) ###############
# chrX_gt=fread(sprintf('%s/results/ZZ_data_export_2026_06_08/scLinaX/scLinaX_SNPs__genotypes.tsv.gz', LabexMI_DIR))
chrX_gt_noFilter <- fread(sprintf("%s/results/ZZ_data_export_2026_06_08/scLinaX/scLinaX_SNPs_noFilter__genotypes.tsv.gz", LabexMI_DIR))

############### load lastest scLinaX results 	###########################################
##### TODO, rerun grouping all conditions for scLinaX
# x <- load('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_april_2025/70_sclinax/2025_04_12/environnement.RData')
# x <- load("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/scLinaX_results.RData")
load("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/hubproj_19594/data/BRANCH_june_2026/70_sclinax/scLinaX_results__joint_across_conditions.RData")

# store for checks
Phasing_info <- as.data.table(scLinaX_res_noFilter$phasing_result)
raw_exp_result_inital <- as.data.table(scLinaX_res_noFilter$raw_exp_result)


############### process raw data and add relevant infos #################################
raw_exp_result <- as.data.table(scLinaX_res_noFilter$raw_exp_result)
# add GWS IDs and IIDs
sc_meta <- fread(sprintf("%s/results/11_final_object_annotated/sc_object/sc_metadata2.csv", LabexMI_DIR))

sample_corresp <- fread(sprintf("%s/results/ZZ_data_export_2026_06_08/scLinaX/sample_corresp.tsv", LabexMI_DIR))
# raw_exp_result <- merge(raw_exp_result, sample_corresp, by = "Sample_ID")
# raw_exp_result[, IID := gsub("(.*)__.*", "\\1", Sample_ID)]
raw_exp_result <- merge(raw_exp_result, unique(sample_corresp[, .(Sample_ID = gsub("(.*)__.*", "\\1", Sample_ID), wgs_ID)]), by = "Sample_ID")
raw_exp_result[, IID := Sample_ID]
# add GWS genotypes
raw_exp_result <- merge(raw_exp_result, unique(chrX_gt_noFilter)[, .(wgs_ID = IID, SNP_ID = gsub("chr", "", gsub("_", ":", variant_ID)), phased_GT = GT)], by = c("wgs_ID", "SNP_ID"), all.x = T)

##### check cases whith muliple Xa calls for the same barcode.
# raw_exp_result_inital[cell_barcode=='AAAGTGATCATTTGCT-1',][1:3]
# raw_exp_result_inital[cell_barcode=='AAAGTGATCATTTGCT-1',][8+1:3]
##### remove cases whith muliple Xa calls for the same barcode.
scLinaX_calls <- raw_exp_result[, .(scLinaX_inactive = paste(unique(sort(ifelse(Xa == "Allele_A", "B", "A"))), collapse = "/")), by = .(cell_barcode, Sample_ID)]
cells_with_ambiguous_activeX <- scLinaX_calls[scLinaX_inactive == "A/B", cell_barcode]
raw_exp_result <- raw_exp_result[!cell_barcode %chin% cells_with_ambiguous_activeX, ]
raw_exp_result[, scLinaX_inactive := ifelse(Xa == "Allele_A", "B", "A")]
#### reassign Fene_class for genes on PAR boundaries
raw_exp_result[Gene == "XG", Gene_class := "nonPAR_escape"]
raw_exp_result[Gene == "SPRY3", Gene_class := "nonPAR_inactive"]


# count reads associated to each phased hap^lotype (not used as this does seem to work so well at long range phasing)
# raw_exp_result[, Hap_1_count := case_when(
#   phased_GT == "0|1" | phased_GT == "0|0" ~ REFcount,
#   phased_GT == "1|0" | phased_GT == "1|1" ~ ALTcount,
#   TRUE ~ NA
# )]
# raw_exp_result[, Hap_2_count := case_when(
#   phased_GT == "0|1" | phased_GT == "1|1" ~ ALTcount,
#   phased_GT == "1|0" | phased_GT == "0|0" ~ REFcount,
#   TRUE ~ NA
# )]
# raw_exp_result
# raw_exp_result[phased_GT=='0|1' | phased_GT=='1|0',]

##### Phase SNPs manually based on Xa calls from scLinaX
Phasing_manual <- raw_exp_result[, .(
  total_REFcount_A = sum(REFcount[Xa == "Allele_A"]),
  total_REFcount_B = sum(REFcount[Xa == "Allele_B"]),
  total_ALTcount_A = sum(ALTcount[Xa == "Allele_A"]),
  total_ALTcount_B = sum(ALTcount[Xa == "Allele_B"])
),
by = .(IID, SNP_ID, Gene)
]
Phasing_manual[, total_Count := (total_REFcount_A + total_REFcount_B + total_ALTcount_A + total_ALTcount_B)]
Phasing_manual[, REF_is_A_supporting := (total_REFcount_A + total_ALTcount_B)]
Phasing_manual[, DiffScore_REFisA := ((REF_is_A_supporting) - (total_Count - REF_is_A_supporting)) / total_Count]
Phasing_manual[, REF_is_A := DiffScore_REFisA > 0]
Phasing_manual[total_Count > 0, Phasing_Pvalue := binom.test(REF_is_A_supporting, total_Count)$p.value, by = .(IID, SNP_ID)]
Phasing_manual[, Phasing_FDR := p.adjust(Phasing_Pvalue, "BH")]
Phasing_manual[, REF_allele := case_when(
  Phasing_FDR < 0.05 & REF_is_A ~ "A*",
  Phasing_FDR < 0.05 & !REF_is_A ~ "B*",
  Phasing_Pvalue < 0.05 & REF_is_A ~ "A",
  Phasing_Pvalue < 0.05 & !REF_is_A ~ "B",
  REF_is_A ~ "a",
  !REF_is_A ~ "b"
)]

# use manual phasing to count reads from inative and active X
raw_exp_result <- merge(raw_exp_result, Phasing_manual[, .(SNP_ID, IID, REF_allele)], by = c("SNP_ID", "IID"))
raw_exp_result[!grepl("XIST", Gene), Xa_count := case_when(
  grepl("A|a", REF_allele) & Xa == "Allele_A" ~ REFcount,
  grepl("B|b", REF_allele) & Xa == "Allele_B" ~ REFcount,
  grepl("A|a", REF_allele) & Xa == "Allele_B" ~ ALTcount,
  grepl("B|b", REF_allele) & Xa == "Allele_A" ~ ALTcount
)]
raw_exp_result[!grepl("XIST", Gene), Xi_count := case_when(
  grepl("A|a", REF_allele) & Xa == "Allele_A" ~ ALTcount,
  grepl("B|b", REF_allele) & Xa == "Allele_B" ~ ALTcount,
  grepl("A|a", REF_allele) & Xa == "Allele_B" ~ REFcount,
  grepl("B|b", REF_allele) & Xa == "Allele_A" ~ REFcount
)]
# for Xist, we do the opposite: we force the allele with the most Read to be on the inactive chromosome
raw_exp_result[grepl("XIST", Gene), Xi_count := case_when(
  grepl("A|a", REF_allele) & Xa == "Allele_A" ~ REFcount,
  grepl("B|b", REF_allele) & Xa == "Allele_B" ~ REFcount,
  grepl("A|a", REF_allele) & Xa == "Allele_B" ~ ALTcount,
  grepl("B|b", REF_allele) & Xa == "Allele_A" ~ ALTcount
)]
raw_exp_result[grepl("XIST", Gene), Xa_count := case_when(
  grepl("A|a", REF_allele) & Xa == "Allele_A" ~ ALTcount,
  grepl("B|b", REF_allele) & Xa == "Allele_B" ~ ALTcount,
  grepl("A|a", REF_allele) & Xa == "Allele_B" ~ REFcount,
  grepl("B|b", REF_allele) & Xa == "Allele_A" ~ REFcount
)]

#### add celltype and lineage informations

# define lineage/celltype correspondance
SC_METADATA_file <- sprintf("%s/results//11_final_object_annotated/sc_object/sc_metadata2.csv", LabexMI_DIR)
SC_METADATA <- fread(SC_METADATA_file)
lineage_annot <- unique(SC_METADATA[, .(celltype = celltype_L2, lineage = celltype_L1)])
lineage_annot[, lineage_V2 := case_when(
  lineage == "B cells" ~ "B cells",
  lineage == "CD4 cells" ~ "CD4 cells",
  lineage == "CD8 cells" ~ "CD8 cells",
  lineage == "NK cells" ~ "NK cells",
  lineage == "Myeloid cells" ~ "Myeloid cells",
  lineage == "ILC" ~ "NK cells",
  lineage == "T.gd" ~ "CD8 cells",
  lineage == "Progenitors" ~ "Progenitor cells",
  TRUE ~ "other"
)]
# load celltype annaotation
LabExMI_celltype <- fread(sprintf("%s/hubproj_19594/data/00_metadata/metadata_2.csv", LabexMI_DIR))[, .(cell_barcode, condition, celltype = celltype_L2)]
LabExMI_celltype <- merge(LabExMI_celltype, lineage_annot[, .(celltype, lineage = lineage_V2)], by = "celltype")
# add lineage/celltype to raw_results
raw_exp_result <- merge(raw_exp_result, LabExMI_celltype, by = "cell_barcode")

#### check Xa_ratio by Gene_class depending on Phasing confidence
raw_exp_result[!is.na(REF_allele), .(Xa = sum(Xa_count, na.rm = T), Xi = sum(Xi_count, na.rm = T)), keyby = .(Gene_class, REF_allele)][, Xa_ratio := Xi / (Xa + Xi)][1:.N]
raw_exp_result[grepl("*", REF_allele, fixed = TRUE), .(Xa = sum(Xa_count, na.rm = T), Xi = sum(Xi_count, na.rm = T)), keyby = .(Gene_class)][, Xa_ratio := Xi / (Xa + Xi)][1:.N]
raw_exp_result[grepl("A|B", REF_allele), .(Xa = sum(Xa_count, na.rm = T), Xi = sum(Xi_count, na.rm = T)), keyby = .(Gene_class)][, Xa_ratio := Xi / (Xa + Xi)][1:.N]
raw_exp_result[!is.na(REF_allele), .(Xa = sum(Xa_count, na.rm = T), Xi = sum(Xi_count, na.rm = T)), keyby = .(Gene_class)][, Xa_ratio := Xi / (Xa + Xi)][1:.N]


############### counts Xi and Xa by cell and gene class #################################

# compute non PAR haplotype counts (nonEsc + & ESC)
haplotype_count_per_cell_nonEsc_nonPAR <- raw_exp_result[(phased_GT == "0|1" | phased_GT == "1|0") & CHR == "nonPAR" & XCI_status == "inactive", .(Xa_count = sum(Xa_count), Xi_count = sum(Xi_count)), keyby = .(cell_barcode, Xa, Sample_ID, IID, condition, celltype, lineage)]
haplotype_count_per_cell_Esc_nonPAR <- raw_exp_result[(phased_GT == "0|1" | phased_GT == "1|0") & CHR == "nonPAR" & XCI_status != "inactive", .(Xa_count = sum(Xa_count), Xi_count = sum(Xi_count)), keyby = .(cell_barcode, Xa, Sample_ID, IID, condition, celltype, lineage)]
haplotype_count_per_cell_nonPAR <- merge(haplotype_count_per_cell_nonEsc_nonPAR, haplotype_count_per_cell_Esc_nonPAR, suffix = c("_nonEsc", "_Esc"), by = c("cell_barcode", "Xa", "Sample_ID", "IID", "condition", "lineage", "celltype"), all = T)

# add PAR haplotype counts
haplotype_count_per_cell_PAR <- raw_exp_result[(phased_GT == "0|1" | phased_GT == "1|0") & CHR != "nonPAR", .(Xa_count_PAR = sum(Xa_count), Xi_count_PAR = sum(Xi_count)), keyby = .(cell_barcode, Xa, Sample_ID, IID, condition, celltype, lineage)]
haplotype_count_per_cell <- merge(haplotype_count_per_cell_nonPAR, haplotype_count_per_cell_PAR, by = c("cell_barcode", "Xa", "Sample_ID", "IID", "condition", "lineage", "celltype"), all = T)

# compute total haplotype counts (PAR + nonPAR)
haplotype_count_per_cell_all <- raw_exp_result[(phased_GT == "0|1" | phased_GT == "1|0"), .(Xa_count_all = sum(Xa_count), Xi_count_all = sum(Xi_count)), keyby = .(cell_barcode, Xa, Sample_ID, IID, condition, celltype, lineage)]
haplotype_count_per_cell <- merge(haplotype_count_per_cell, haplotype_count_per_cell_all, by = c("cell_barcode", "Xa", "Sample_ID", "IID", "condition", "lineage", "celltype"), all = T)
rm(haplotype_count_per_cell_nonEsc_nonPAR, haplotype_count_per_cell_Esc_nonPAR, haplotype_count_per_cell_PAR, haplotype_count_per_cell_all)

# fill in missing values (=0)
haplotype_count_per_cell[is.na(Xi_count_all), Xi_count_all := 0]
haplotype_count_per_cell[is.na(Xa_count_all), Xa_count_all := 0]
haplotype_count_per_cell[is.na(Xi_count_PAR), Xi_count_PAR := 0]
haplotype_count_per_cell[is.na(Xa_count_PAR), Xa_count_PAR := 0]
haplotype_count_per_cell[is.na(Xi_count_Esc), Xi_count_Esc := 0]
haplotype_count_per_cell[is.na(Xa_count_Esc), Xa_count_Esc := 0]
haplotype_count_per_cell[is.na(Xi_count_nonEsc), Xi_count_nonEsc := 0]
haplotype_count_per_cell[is.na(Xa_count_nonEsc), Xa_count_nonEsc := 0]

# add total counts
haplotype_count_per_cell[, total_nonEsc := Xa_count_nonEsc + Xi_count_nonEsc]
haplotype_count_per_cell[, total_Esc := Xa_count_Esc + Xi_count_Esc]
haplotype_count_per_cell[, total_PAR := Xa_count_PAR + Xi_count_PAR]
haplotype_count_per_cell[, total_X := total_nonEsc + total_Esc + total_PAR]

# compute leakage per cell
haplotype_count_per_cell[, Pct_leakage_inactiveX_all := Xi_count_all / total_X]
haplotype_count_per_cell[, Pct_leakage_inactiveX_Esc := Xi_count_Esc / total_Esc]
haplotype_count_per_cell[, Pct_leakage_inactiveX_nonEsc := Xi_count_nonEsc / total_nonEsc]

### check cells with inconsistencies between Xi count and Xa calls.
cells_with_Xi_more_expressed_than_Xa <- haplotype_count_per_cell[Pct_leakage_inactiveX_all > .5, cell_barcode]
# haplotype_count_per_cell[,.(.N,mean(Pct_leakage_inactiveX_all>.5,na.rm=T)),by=.(IID,condition,Xa)][order(V2),]
# haplotype_count_per_cell[,.(.N,mean(Pct_leakage_inactiveX_all>.5,na.rm=T)),by=.(IID,condition,Xa)][order(V2),][IID=='LabExMI-814',]
# haplotype_count_per_cell[,.(.N,mean(Pct_leakage_inactiveX_all>.5,na.rm=T)),by=.(IID,condition,Xa)][order(V2),][IID=='LabExMI-428',]
# most issues seem to result from joint phasing between conditions while Xa/Xb calls are made separately
# after phasing jointly, most issues seem to appear for low read cells

haplotype_count_per_cell <- haplotype_count_per_cell[Pct_leakage_inactiveX_all < .5, ]
raw_exp_result <- merge(raw_exp_result, haplotype_count_per_cell[, .(cell_barcode, total_X, Xi_count_all, Pct_leakage_inactiveX_all, total_nonEsc, Xi_count_nonEsc, Pct_leakage_inactiveX_nonEsc)], by = "cell_barcode")
fwrite(haplotype_count_per_cell, file = sprintf("%s/Xi_and_Xa_count_per_cell.tsv.gz", FIGURE_DIR), sep = "\t")

########## @# annotate ground_truth inactive X based on XIST
### (not used because here we phase based on XIST expression and force XIST to be expressed from inactive)
# XIST_expressed_detail=raw_exp_result[Gene=='XIST' & (Xi_count>0 | Xa_count>0),]
# XIST_expressed=XIST_expressed_detail[,.(Xi_XIST=sum(Xi_count),Xa_XIST=sum(Xa_count)),by=.(cell_barcode,Sample_ID,Xa)]
# haplotype_count_per_cell=merge(haplotype_count_per_cell,XIST_expressed,by=c('cell_barcode','Sample_ID'),all=T)
# haplotype_count_per_cell[total_X>30 & XIST_count>=2,mean(inactive_X_XIST==inactive_X_nonEsc,na.rm=T)]
# haplotype_count_per_cell[total_X>30 & XIST_count==1,mean(inactive_X_XIST==inactive_X_nonEsc,na.rm=T)]

# total_count_X=fread('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/scripts/15_for_figures/allfemale_cells_meta_info_summedx.csv')
# total_count_X=merge(haplotype_count_per_cell,total_count_X[,.(cell_barcode=V1,library,total_X_all=total_counts_subset,total_counts)],by='cell_barcode')
# total_count_X[,.(.N_cell_per_lineage_and_sample=.N,rho=cor(total_X_all,total_X,method='s')),by=.(IID,condition,lineage)][.N_cell_per_lineage_and_sample>100,median(rho,na.rm=T)]

source("/pasteur/helix/projects/evo_immuno_pop/users/mrotival/Misc/scRNA_IAV_COV_MIV3/marwan_colors.R")
LabexMI_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/"
FIGURE_DIR <- sprintf("%s/results/ZZ_data_export_2026_06_08/scLinaX/plots", LabexMI_DIR)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(sprintf("%s/Figure3_panels", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)
dir.create(sprintf("%s/FigureS14_panels", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)
dir.create(sprintf("%s/Tables", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)
# haplotype_count_per_cell_long <- melt(haplotype_count_per_cell, id.vars = c("cell_barcode", "IID", "condition"), measure.vars = c("total_X", "total_Esc", "total_PAR", "total_nonEsc"))

# p <- ggplot(haplotype_count_per_cell_long, aes(x = variable, y = log10(1 + value), fill = factor(condition, names(cond_color))))
# p <- p + geom_boxplot(notch = T) + scale_fill_manual(values = cond_color)
# p <- p + ylab("number of reads per cell log10(1+reads)")
# p <- p + theme_plot() + xlab("chrX region")
# pdf(sprintf("%s/01a_count_reads_Xchr.pdf", FIGURE_DIR), width = 3, height = 4)
# print(p)
# dev.off()

# haplotype_count_per_cell_long <- melt(haplotype_count_per_cell, id.vars = c("cell_barcode", "IID", "condition", "total_X"), measure.vars = c("total_Esc", "total_PAR", "total_nonEsc"))
# p <- ggplot(haplotype_count_per_cell_long, aes(x = variable, y = value / total_X, fill = factor(condition, names(cond_color))))
# p <- p + geom_boxplot(notch = T) + scale_fill_manual(values = cond_color)
# p <- p + ylab("Percentage reads per cell")
# p <- p + theme_plot() + xlab("chrX region")
# pdf(sprintf("%s/01b_Pct_reads_Xchr.pdf", FIGURE_DIR), width = 3, height = 4)
# print(p)
# dev.off()

# haplotype_count_per_cell_long <- melt(haplotype_count_per_cell, id.vars = c("cell_barcode", "IID", "condition", "total_X"), measure.vars = c("total_Esc", "total_PAR", "total_nonEsc"))
# p <- ggplot(haplotype_count_per_cell_long, aes(x = variable, y = value / total_X, fill = factor(condition, names(cond_color))))
# p <- p + geom_boxplot(notch = T) + scale_fill_manual(values = cond_color) + facet_grid(row = vars(cut(total_X, c(0, 10, 30, Inf))))
# p <- p + ylab("Percentage reads per cell")
# p <- p + theme_plot() + xlab("chrX region")
# pdf(sprintf("%s/01c_Pct_reads_Xchr_byTotalCount.pdf", FIGURE_DIR), width = 3, height = 4)
# print(p)
# dev.off()















# #####################################################################################################################
# #####################################################################################################################
# ################ 						quantify XCI escape per cell     														    	 ######################
# #####################################################################################################################
# #####################################################################################################################


# dir.create(sprintf("%s/02_XCI_escape_per_cell", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)

# # haplotype_count_per_cell <- merge(haplotype_count_per_cell, LabExMI_celltype, by = "cell_barcode")
# # haplotype_count_per_cell[, .(.N, XCI_skew = pmin(mean(scLinaX_inactive == "A"), mean(scLinaX_inactive == "B"))), keyby = .(Sample_ID, celltype)][, .(mean(XCI_skew), mean(N)), by = celltype]
# # haplotype_count_per_cell[, .(.N, XCI_skew = pmin(mean(scLinaX_inactive == "A"), mean(scLinaX_inactive == "B")), XCI_dev2 = (mean(scLinaX_inactive == "A") - 0.5)^2 / .N), keyby = .(Sample_ID, Annotation)]

# per_celltype_estimates <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, Xi_count_all = sum(Xi_count_all), total_X = sum(total_X)), keyby = .(celltype, condition)]
# per_celltype_estimates[, Pct_leakage := Xi_count_all / total_X]
# per_celltype_estimates[, lo := binom.test(Xi_count_all, total_X)$conf.int[1], by = .(celltype, condition)]
# per_celltype_estimates[, hi := binom.test(Xi_count_all, total_X)$conf.int[2], by = .(celltype, condition)]
# per_celltype_estimates[, N_mean := mean(N), by = celltype]


# plotted_celltype <- per_celltype_estimates[N_mean > 20, unique(celltype)]
# RG_Pct <- per_celltype_estimates[N_mean > 20, c(0, max(hi))]
# p <- ggplot()
# # p_betas <- p_betas + geom_hline(aes(yintercept=0),col='lightgrey',linetype=2 )
# # p_betas <- p_betas + geom_pointrange(data=d_betas,aes(x=factor(celltype,celltype_order),y=beta, ymin=beta_low, ymax=beta_high,color=factor(state,names(color_conditions))),position=position_dodge(width=.5),size=.5,fatten =.5)
# # p_betas <- p_betas + scale_color_manual("Condition",values=color_conditions) #c("#66a61e","#7570b3"))
# data_boxes <- data.table(xmin = 1:length(plotted_celltype) - 0.5, xmax = 1:length(plotted_celltype) + 0.5, ymin = (-1 + RG_Pct[1]) * 100, ymax = (1 + RG_Pct[2]) * 100, celltype = names(cell_color)[names(cell_color) %in% plotted_celltype])
# p <- p + geom_rect(data = data_boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = celltype), col = NA, alpha = .2)
# p <- p + geom_pointrange(data = per_celltype_estimates[N_mean > 20, ], position = position_dodge(width = .5), size = .5, aes(x = factor(celltype, names(cell_color)), y = Pct_leakage * 100, ymin = lo * 100, ymax = hi * 100, col = factor(condition, names(cond_color))))
# p <- p + scale_fill_manual("celltype", values = cell_color) + coord_cartesian(xlim = c(1, length(plotted_celltype)), ylim = RG_Pct * 100)
# p <- p + theme_plot(rotate.x = 90) + ylab("Pct transcripts expressed from Xi") + scale_color_manual(values = cond_color) + guides(fill = "none")
# pdf(sprintf("%s/02_XCI_escape_per_cell/02a_Pct_leakage_inactiveX_per_celltype_v2.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()

# per_lineage_estimates <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, Xi_count_all = sum(Xi_count_all), total_X = sum(total_X)), keyby = .(lineage, condition)]
# per_lineage_estimates[, Pct_leakage := Xi_count_all / total_X]
# per_lineage_estimates[, lo := binom.test(Xi_count_all, total_X)$conf.int[1], by = .(lineage, condition)]
# per_lineage_estimates[, hi := binom.test(Xi_count_all, total_X)$conf.int[2], by = .(lineage, condition)]
# per_lineage_estimates[, N_mean := mean(N), by = lineage]


# plotted_lineage <- per_lineage_estimates[N_mean > 20, unique(lineage)]
# RG_Pct <- per_lineage_estimates[N_mean > 20, c(0, max(hi))]
# p <- ggplot()
# # p_betas <- p_betas + geom_hline(aes(yintercept=0),col='lightgrey',linetype=2 )
# # p_betas <- p_betas + geom_pointrange(data=d_betas,aes(x=factor(celltype,celltype_order),y=beta, ymin=beta_low, ymax=beta_high,color=factor(state,names(color_conditions))),position=position_dodge(width=.5),size=.5,fatten =.5)
# # p_betas <- p_betas + scale_color_manual("Condition",values=color_conditions) #c("#66a61e","#7570b3"))
# data_boxes <- data.table(xmin = 1:length(plotted_lineage) - 0.5, xmax = 1:length(plotted_lineage) + 0.5, ymin = (-1 + RG_Pct[1]) * 100, ymax = (1 + RG_Pct[2]) * 100, lineage = names(lineage_color)[names(lineage_color) %in% plotted_lineage])
# p <- p + geom_rect(data = data_boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = lineage), col = NA, alpha = .2)
# p <- p + geom_pointrange(data = per_lineage_estimates[N_mean > 20, ], position = position_dodge(width = .9), size = .01, aes(x = factor(lineage, names(lineage_color)), y = Pct_leakage * 100, ymin = lo * 100, ymax = hi * 100, col = factor(condition, names(cond_color))))
# p <- p + scale_fill_manual("lineage", values = lineage_color) + coord_cartesian(xlim = c(1, length(plotted_lineage)), ylim = RG_Pct * 100)
# p <- p + theme_plot(rotate.x = 90) + ylab("Pct transcripts expressed from Xi") + scale_color_manual(values = cond_color) + guides(fill = "none")
# pdf(sprintf("%s/02_XCI_escape_per_cell/02b_Pct_leakage_inactiveX_per_lineage_v2.pdf", FIGURE_DIR), width = 3, height = 3)
# print(p)
# dev.off()

# # p <- ggplot(per_celltype_estimates, aes(x = factor(Annotation, names(cell_color)), y = Pct_leakage * 100, ymin = lo * 100, ymax = hi * 100, col = condition, fill = celltype)) +
# #   geom_pointrange(position = position_dodge(width = .5), size = .5)
# # p <- p + theme_plot(rotate.x = 90) + ylab("Pct transcripts expressed from Xi") + scale_color_manual(values = cond_color) + scale_fill_manual(values = cell_color)
# # pdf(sprintf("%s/ZZ_Pct_leakage_inactiveX_percelltype.pdf", FIGURE_DIR), width = 6, height = 6)
# # print(p)
# # dev.off()













#####################################################################################################################
#####################################################################################################################
################ 			quantify XCI escape per sample , based on median of XCI escape at expressed genes  ############
#####################################################################################################################
#####################################################################################################################


######################### quantify gene XCI ########################################
quantify_escape <- function(DT) {
  bn.res <- try(DT[, unlist(binom.test(Xi_count_gene, total_gene, p = total_Xi_inactive / total_X_inactive)[c("estimate", "conf.int")])])
  if (any(grepl("rror", class(bn.res)))) {
    data.table(var = c("escape_Pct", "escape_lo", "escape_high"), value = rep(-999, 3))
  } else {
    data.table(var = c("escape_Pct", "escape_lo", "escape_high"), value = bn.res)
  }
  # escape_per_celltype[Gene=='ABCB7' & celltype=='ASDC' & condition=='IAV',.(Xi_count_gene,total_gene,total_Xi_inactive,total_X_inactive)]
  # escape_per_celltype[Gene=='ABCB7' & celltype=='ASDC' & condition=='IAV',quantify_escape(.SD)]
}

######################### test if gene escapes XCI ########################################
test_escape <- function(DT) {
  # H0:  the gene is inactivated (inactivated X is not expressed more than the mean of inactive regions)
  # H1: the gene escapes XCI at least partially/
  bn.res <- try(DT[, unlist(binom.test(Xi_count_gene, total_gene, p = total_Xi_inactive / total_X_inactive, alt = "greater")[c("p.value")])])
  if (any(grepl("rror", class(bn.res)))) {
    -999
  } else {
    bn.res
  }
}
### test function
# escape_per_celltype[Gene=='SPRY3' & celltype=='T.CD4.N' & condition=='IAV',.(Xi_count_gene,total_gene,total_Xi_inactive,total_X_inactive)]
# escape_per_celltype[Gene=='SPRY3' & celltype=='T.CD4.N' & condition=='IAV',test_escape(.SD)]

######################### test if gene has balanced expression from both X #################################

test_inactivation <- function(DT) {
  # H0: the gene is expressed similarly from both chromosomes
  # H1: the gene is (at least partially) inactivated
  bn.res <- try(DT[, unlist(binom.test(Xi_count_gene, total_gene, p = 0.5, alt = "less")["p.value"])])
  if (any(grepl("rror", class(bn.res)))) {
    -999
  } else {
    bn.res
  }
  ### test function
  # escape_per_celltype[Gene=='SPRY3' & celltype=='T.CD4.N' & condition=='IAV',test_inactivation(.SD)]
}


# escape_per_lineage_IID_cond <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, lineage, condition, IID)]
# escape_per_lineage_IID_cond <- escape_per_lineage_IID_cond[total_gene>30,.(N_gene=.N,escape_gene_ratio=mean((Xi_count_gene/total_gene)[Gene_class=='nonPAR_escape']),all_gene_ratio=mean(Xi_count_gene/total_gene)),by=.(lineage,condition,IID)]
# escape_per_lineage_IID_cond <- merge(escape_per_lineage_IID_cond, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
# # escape_per_lineage_IID_cond[lineage!='other',cor.test(all_gene_ratio,AGE,use='p',method='s')$p.value,keyby=.(lineage,condition)]
# # escape_per_lineage_IID_cond[lineage!='other',cor.test(escape_gene_ratio,AGE,use='p',method='s')$p.value,keyby=.(lineage,condition)]

# p <- ggplot(escape_per_lineage_IID_cond[ N_gene>=5 & lineage!='other' & lineage != 'Progenitor cells'], aes(x = AGE, y = all_gene_ratio, col = factor(lineage, names(lineage_color)))) +
#   geom_point(size=.3) +
#   scale_color_manual(values = lineage_color) +
#   theme_plot() +
#   geom_smooth(method = "lm", col = "black",linewidth=.5) + xlim(c(25,85)) +
#   ylab("median percentage of reads from Xi (across genes)") +
#   facet_grid(factor(condition, names(cond_color)) ~ factor(lineage, names(lineage_color)))

# dir.create(sprintf("%s/07_XCI_escape_per_ind_geneLevel",FIGURE_DIR))
# pdf(sprintf("%s/07_XCI_escape_per_ind_geneLevel/07a_XCI_escape_per_lineage_vs_AGE.pdf", FIGURE_DIR), width = 3, height = 3)
# print(p)
# dev.off()


escape_per_IID_cond <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, condition, IID)]
escape_per_IID_cond <- escape_per_IID_cond[total_gene > 30, ]
escape_per_IID_cond[, Ratio := Xi_count_gene / total_gene]
escape_per_IID_cond <- merge(escape_per_IID_cond, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")

fwrite(escape_per_IID_cond, file = sprintf("%s/escape_per_IID_cond.tsv.gz", FIGURE_DIR), sep = "\t")

escape_per_lineage_IID_cond <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, lineage, condition, IID)]
escape_per_lineage_IID_cond <- escape_per_lineage_IID_cond[total_gene > 30, ]
escape_per_lineage_IID_cond[, Ratio := Xi_count_gene / total_gene]
escape_per_lineage_IID_cond <- merge(escape_per_lineage_IID_cond, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
escape_per_lineage_IID_cond[,Nind:=length(unique(IID)),by=.(Gene,lineage,condition)]
escape_per_lineage_IID_cond[,Nind_allCOND:=min(Nind),by=.(Gene,lineage)]


escape_per_lineage_IID_cond[,total_X_inactive:=sum(total_gene),by=.(IID,lineage,condition)]
escape_per_lineage_IID_cond[,total_Xi_inactive:=sum(Xi_count_gene),by=.(IID,lineage,condition)]

fwrite(escape_per_lineage_IID_cond, file = sprintf("%s/escape_per_lineage_IID_cond.tsv.gz", FIGURE_DIR), sep = "\t")


escape_per_lineage_IID <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, lineage, IID)]
escape_per_lineage_IID <- escape_per_lineage_IID[total_gene > 30, ]
escape_per_lineage_IID[, Ratio := Xi_count_gene / total_gene]
escape_per_lineage_IID <- merge(escape_per_lineage_IID, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")

fwrite(escape_per_lineage_IID, file = sprintf("%s/escape_per_lineage_IID.tsv.gz", FIGURE_DIR), sep = "\t")

escape_per_Gene_cond <- escape_per_IID_cond[, .(Nind = .N, Ratio = mean(Ratio), total_gene = mean(total_gene)), by = .(Gene, Gene_class, condition)]
fwrite(escape_per_Gene_cond, file = sprintf("%s/escape_per_Gene_cond.tsv.gz", FIGURE_DIR), sep = "\t")

escape_per_Gene_lineage_cond <- escape_per_lineage_IID_cond[, .(Nind = .N, Ratio = mean(Ratio), total_gene = mean(total_gene)), by = .(Gene, Gene_class, condition, lineage)]
fwrite(escape_per_Gene_lineage_cond, file = sprintf("%s/escape_per_Gene_lineage_cond.tsv.gz", FIGURE_DIR), sep = "\t")

DEseq_res <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/age_sex_response_interaction_pivot_df_deseq2_results.csv")
DEseq_res[!is.na(log2FoldChange_NS_sex), fisher.test(table(DE_sex_NS=(abs(log2FoldChange_NS_sex)>.3 & padj_NS_sex<.05),Xchr_gene | Ychr_gene))]
sex_linked_DE <- DEseq_res[, .(gene, celltype,Xchr_gene, Ychr_gene, 
                              sex_linked= Xchr_gene | Ychr_gene, 
                              DE_sex_NS=(abs(log2FoldChange_NS_sex)>.2 & padj_NS_sex<.05),
                              DE_sex_IAV=(abs(log2FoldChange_IAV_sex)>.2 & padj_IAV_sex<.05),
                              DE_sex_COV=(abs(log2FoldChange_COV_sex)>.2 & padj_COV_sex<.05))
                              ]
#sex_linked_DE[,.(Ngene=.N,sum(DE_sex_NS|DE_sex_IAV|DE_sex_COV,na.rm=T)),by=sex_linked]

sex_linked_DE[,table(DE_sex_NS|DE_sex_IAV|DE_sex_COV,sex_linked)]
countDE_bySexChr <- sex_linked_DE[,.(is_DE=any(DE_sex_NS|DE_sex_IAV|DE_sex_COV,na.rm=T)),by=.(gene,sex_linked)]
countDE_bySexChr[,table(is_DE,sex_linked)]
#        sex_linked
# is_DE   FALSE TRUE
#   FALSE  7329  207
#   TRUE   4670  214
countDE_bySexChr[,fisher.test(table(is_DE,sex_linked))]
  #      sex_linked
  #        FALSE   TRUE
  # FALSE 277724   8434
sex_linked_DE[,fisher.test(table(DE_sex_NS|DE_sex_IAV|DE_sex_COV,sex_linked))[c('estimate','conf.int','p.value')]] #estimate
#    estimate conf.int p.value
#       <num>    <num>   <num>
# 1: 4.690181 4.425588       0
# 2: 4.690181 4.969353       0

count_DE_by_gene <- sex_linked_DE[,.(count_celltype_DE=sum(DE_sex_NS|DE_sex_IAV|DE_sex_COV,na.rm=T)),by=.(gene,chromosome=case_when(Xchr_gene~'X',Ychr_gene~'Y',TRUE~'Auto-\nsomes'))]
count_DE_by_gene[,.N,keyby=.(chromosome,count_celltype_DE)]
fwrite(count_DE_by_gene,file=sprintf("%s/Figure3_panels/3A_DEseq_vs_Xchr_sourcedata.tsv", FIGURE_DIR),sep='\t')

	pdf(sprintf("%s/Figure3A_panels/3A_DEseq_vs_Xchr.pdf", FIGURE_DIR), width = 1.5, height = 1.4)
  p <- ggplot(count_DE_by_gene[,.N,keyby=.(chromosome,count_celltype_DE)][order(-count_celltype_DE),],aes(x=chromosome,y=N,fill=count_celltype_DE)) + geom_bar(position='fill',stat='identity') 
  p <- p + scale_fill_viridis_c(option = "magma",name='Number of celltypes\nwith DE',direction=-1) + theme_plot(lpos = "right") + theme(panel.border = element_blank())
  p <- p + ylab('Percentage of genes')
  p <- p + xlab('') #+ labs(fill='Number of celltypes\nwhere gene is sex-DE')
  p <- p + guides(fill = guide_colorbar(barwidth = .3, barheight = 2))
  print(p)
  dev.off()


### boxplot of escape per Gene Class and condition
FigData <- escape_per_Gene_cond[!grepl("XIST", Gene), .(total_gene = mean(total_gene), escape_Pct = median(Ratio)), by = .(Gene, Gene_class, condition, Nind)]
FigData[, mean_informative_XchrRead_gene := mean(total_gene), by = .(Gene, Gene_class)]
FigData[, mean_Nind := mean(Nind), by = .(Gene, Gene_class)]

fwrite(FigData,file=sprintf("%s/Figure3_panels/3B_Pct_Escape_by_class_NS_sourcedata.tsv", FIGURE_DIR),sep='\t')

p <- ggplot()
p <- p + geom_boxplot(data = FigData[mean_informative_XchrRead_gene > 30 & mean_Nind > 3 & condition == "NS", ], aes(x = factor(Xchr_mapping[Gene_class], Xchr_mapping), y = 100 * escape_Pct, fill = Xchr_mapping[Gene_class]), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = Xchr_colors)
p <- p + xlab("") + ylim(c(0, 50)) #+ guides(fill='none')
p <- p + ylab("Percentage of RNA\ntranscribed from Xi\n(per gene)")

pdf(sprintf("%s/Figure3_panels/3B_Pct_Escape_by_class_NS.pdf", FIGURE_DIR), width = 1.5, height = 2)
print(p)
dev.off()

p <- ggplot()
p <- p + geom_boxplot(data = FigData[mean_informative_XchrRead_gene > 30 & mean_Nind > 3 & condition != "NS", ], aes(x = factor(Xchr_mapping[Gene_class], Xchr_mapping), y = 100 * escape_Pct, fill = Xchr_mapping[Gene_class]), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = Xchr_colors)
p <- p + xlab("") + facet_grid(cols = vars(condition))
p <- p + ylab("Fraction of RNA\ntranscribed from Xi\n (per gene)")

pdf(sprintf("%s/FigureS14_panels/S14A_Pct_Escape_by_class_STIM.pdf", FIGURE_DIR), width = 2, height = 2)
print(p)
dev.off()


fwrite(FigData,file=sprintf("%s/FigureS14_panels/S14A_Pct_Escape_by_class_STIM_sourcedata.tsv", FIGURE_DIR),sep='\t')

DE_seqX <- DEseq_res[Xchr_gene == TRUE, ][, .(
  log2FoldChange_NS_sex = median(log2FoldChange_NS_sex, na.rm = T),
  log2FoldChange_IAV_sex = median(log2FoldChange_IAV_sex, na.rm = T),
  log2FoldChange_COV_sex = median(log2FoldChange_COV_sex, na.rm = T)
),
by = gene
]
DE_seqX <- melt(DE_seqX, id.vars = "gene")

DE_seqX[, condition := gsub("log2FoldChange_(NS|COV|IAV)_sex", "\\1", variable)]

FigData <- escape_per_Gene_cond[!grepl("XIST", Gene), .(total_gene = mean(total_gene), escape_Pct = median(Ratio)), by = .(Gene, Gene_class, condition, Nind)]
FigData[, mean_informative_XchrRead_gene := mean(total_gene), by = .(Gene, Gene_class)]
FigData[, mean_Nind := mean(Nind), by = .(Gene, Gene_class)]
FigData <- merge(FigData, DE_seqX, by.x = c("Gene", "condition"), by.y = c("gene", "condition"))


p <- ggplot()
p <- p + geom_hline(yintercept = 0, col = "lightgrey", linetype = 2)
p <- p + geom_point(data = FigData[mean_informative_XchrRead_gene > 30 & mean_Nind > 3 & condition == "NS", ], aes(x = 100 * escape_Pct, y = -value, fill = Xchr_mapping[Gene_class]), size = 1, color = "white", stroke = .01, shape = 21)
p <- p + theme_plot(lpos = "right") + scale_fill_manual(values = Xchr_colors)
p <- p + ylab("Mean LogFC (Females/Males)") + facet_grid(cols = vars(condition))
p <- p + xlab("Percentage of RNA\ntranscribed from Xi\n (per gene)")

pdf(sprintf("%s/Figure3_panels/3C_Pct_Escape_vs_DEsex__by_class_NS.pdf", FIGURE_DIR), width = 3, height = 2)
print(p)
dev.off()
fwrite(FigData,file=sprintf("%s/Figure3_panels/3C_Pct_Escape_vs_DEsex__by_class_NS_sourcedata.tsv", FIGURE_DIR),sep='\t')




################
################ repeat adding labels
# Ensure labels aren't cut off if they are near the edge
# p <- p + coord_cartesian(clip = "off") + theme(plot.margin = margin(20, 40, 20, 20)) # Add extra space on right for labels
pdf(sprintf("%s/Figure3_panels/3B_Pct_Escape_vs_DEsex__by_class_NS_withNames.pdf", FIGURE_DIR), width = 3, height = 2)
# (e.g., outliers or specific samples)
points_to_label <- FigData[mean_informative_XchrRead_gene > 30 & mean_Nind > 3 & condition == "NS" & escape_Pct > .3 & Gene_class == "nonPAR_escape", ]
points_to_label <- points_to_label[order(points_to_label$value, decreasing = FALSE), ]
# 3. Create an annotation data frame
# We manually define where the text should sit (x_label, y_label)
# and where the arrow should point (x, y)
label_df <- data.frame(
  x       = points_to_label$escape_Pct * 100, # Arrow ends at data point X
  y       = -points_to_label$value, # Arrow ends at data point Y
  x_label = rep(50, nrow(points_to_label)), # Text X position (Fixed for alignment)
  y_label = seq(.97, .2, l = nrow(points_to_label)), # Text Y position (Staggered to avoid overlap)
  label   = points_to_label$Gene
)

# Highlight the specific points (optional, makes them stand out)
p <- p + geom_point(data = points_to_label, aes(x = escape_Pct * 100, y = -value), color = "darkgrey", size = 2, shape = 21, fill = NA, stroke = 0.02)

# Draw the arrows (from label TO point)
p <- p + geom_segment(
  data = label_df,
  aes(x = x_label, y = y_label, xend = x, yend = y),
  # arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
  color = "lightgrey", linewidth = 0.05, size = 1
)

# Place the text labels
p <- p + geom_text(
  data = label_df,
  aes(x = x_label, y = y_label, label = label),
  hjust = 0, # Right-align text (pushes text to the left of the coord)
  vjust = 0.5, # Center vertically)
  size = 1.5
) + xlim(c(0, 60))
print(p)
dev.off()




# DEseq_res=fread('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/age_sex_response_interaction_pivot_df_deseq2_results.csv')
DEseq_res[, length(unique(gene)), keyby = Xchr_gene]
DEseq_res[(padj_COV_resp < .05 & log2FoldChange_COV_resp > .5) | (padj_IAV_resp < .05 & log2FoldChange_IAV_resp > .5), length(unique(gene)), keyby = .(Xchr_gene, gene %in% escape_genes)]
DEseq_res[(padj_COV_resp < .05 & log2FoldChange_COV_resp > .5) | (padj_IAV_resp < .05 & log2FoldChange_IAV_resp > .5) & Xchr_gene == TRUE & gene %in% escape_genes_any, length(unique(gene))]


p <- ggplot()
p <- p + geom_hline(yintercept = 0, col = "lightgrey", linetype = "dashed")
p <- p + geom_point(data = FigData[mean_informative_XchrRead_gene > 30 & mean_Nind > 3 & condition != "NS", ], aes(x = 100 * escape_Pct, y = -value, fill = Xchr_mapping[Gene_class]), size = 1, color = "white", stroke = .01, shape = 21)
p <- p + theme_plot(lpos = "right") + scale_fill_manual(values = Xchr_colors)
p <- p + ylab("Mean LogFC (Females/Males)") + facet_grid(cols = vars(condition))
p <- p + xlab("Percentage of RNA\ntranscribed from Xi\n (per gene)")

pdf(sprintf("%s/FigureS14_panels/S14B_Pct_Escape_vs_DEsex__by_class_STIM.pdf", FIGURE_DIR), width = 4, height = 2)
print(p)
dev.off()
fwrite(FigData, file = sprintf("%s/FigureS14_panels/S14B_Pct_Escape_vs_DEsex__by_class_sourcedata.txt", FIGURE_DIR), sep = "\t")



### boxplot of escape per lineage (split by escape status)

Table_S16 <- escape_per_Gene_lineage_cond[!grepl("XIST", Gene) & !grepl("Progenitor|other", lineage), .(total_gene = mean(total_gene), escape_Pct = median(Ratio)), by = .(Gene, Gene_class, condition, lineage, Nind)]
Table_S16[, mean_informative_XchrRead_gene := mean(total_gene), by = .(Gene, Gene_class)]
Table_S16[, mean_Nind := mean(Nind), by = .(Gene, Gene_class)]
Table_S16 <- Table_S16[mean_informative_XchrRead_gene > 30 & mean_Nind > 3, ]
Table_S16[, mean_escape_gene := mean(escape_Pct), by = .(Gene, Gene_class)]
Table_S16[, escape_status := case_when(
  Gene_class %in% c("PAR1") ~ "PAR",
  mean_escape_gene > .1 ~ "escape",
  TRUE ~ "non-escape"
)]
Table_S16 <- Table_S16[order(Gene, lineage, condition)]
fwrite(Table_S16, file = sprintf("%s/Tables/Table_S16__escape_per_lineage.tsv", FIGURE_DIR), sep = "\t")
  Table_S16 <- fread(sprintf("%s/Tables/Table_S16__escape_per_lineage.tsv", FIGURE_DIR))

ymax <- 0.05
FigData <- escape_per_Gene_lineage_cond[!grepl("XIST", Gene) & !grepl("Progenitor|other", lineage), .(total_gene = mean(total_gene), escape_Pct = median(Ratio)), by = .(Gene, Gene_class, condition, lineage, Nind)]
FigData[, mean_informative_XchrRead_gene := mean(total_gene), by = .(Gene, Gene_class)]
FigData[, mean_Nind := mean(Nind), by = .(Gene, Gene_class)]
FigData[, mean_escape_gene := mean(escape_Pct), by = .(Gene, Gene_class)]
FigData[, escape_status := case_when(
  Gene_class %in% c("PAR1") ~ "PAR",
  mean_escape_gene > .1 ~ "escape",
  TRUE ~ "non-escape"
)]
fwrite(FigData, file = sprintf("%s/Figure3_panels/3D_Pct_Escape__by_lineage_NS_boxplot_sourcedata.tsv", FIGURE_DIR), sep = "\t")

# pdf(sprintf("%s/Figure3_panels/3D_Pct_Escape__by_lineage_NS_boxplot.pdf", FIGURE_DIR), width = 2.8, height = 2.2)
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# p <- p + geom_boxplot(data = Table_S16[escape_status!='PAR'], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.colour = "lightgrey", outlier.size = .5)
# p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# # p <- p + facet_wrap(~ifelse(grepl('nonPAR_escape',Gene_class),'escape','non-escape'), scales='free')
# p <- p + facet_wrap(~ ifelse(mean_escape_gene > .1, "escape", "non-escape"), scales = "free")
# p <- p + ylab("Percentage of RNA \ntranscribed from Xi\n (per gene)") #+ coord_cartesian(ylim=c(0,ymax))
# print(p)
# dev.off()

### boxplot of escape per lineage (split by escape status)
# Fig_data <- escape_per_Gene_cond[ Nind>=3 & Gene_class=='nonPAR_inactive' & condition=='NS', ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]

	p <- ggplot() #	+ facet_grid(col=vars(lineage))
	lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
	p <- p + geom_boxplot(data = Table_S16, aes(x = factor(lineage, lineage_order), y = escape_Pct*100, fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.colour = "lightgrey", outlier.size = .5, linewidth=.25)
	p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = lineage_color)
	p <- p + xlab("lineage") #+ guides(fill='none')
	# p <- p + facet_wrap(~ifelse(grepl('nonPAR_escape',Gene_class),'escape','non-escape'), scales='free')
	p <- p + facet_wrap(~ factor(escape_status, c("PAR", "escape", "non-escape"))) # , scales='free')
	p <- p + ylab("Percentage of RNA\n  transcribed from Xi\n (per gene)") #+ coord_cartesian(ylim=c(0,ymax))
	pdf(sprintf("%s/Figure3_panels/3D_Pct_Escape__by_lineage_NS_boxplot_withPAR.pdf", FIGURE_DIR), width = 3, height = 2.2)
	print(p)
	dev.off()
	p <- p + scale_y_continuous(transform='sqrt',breaks=c(0,0.01,0.04,0.1,0.2,0.3,0.4,0.5)*100) #+ coord_cartesian(ylim=c(0,ymax))
	pdf(sprintf("%s/Figure3_panels/3D_Pct_Escape__by_lineage_NS_boxplot_withPAR_sqrt_scale.pdf", FIGURE_DIR), width = 3, height = 2.2)
	print(p)
	dev.off()

# Table_S16[condition=='NS',pnorm(abs(summary(lmer(escape_Pct~I(lineage=='Myeloid cells')+(1|Gene)))$coef[2,3]),lower=F)]
# Table_S16[condition=='NS' & escape_status=='escape',pnorm(abs(summary(lmer(escape_Pct~I(lineage=='Myeloid cells')+(1|Gene)))$coef[2,3]),lower=F)]
# Table_S16[condition=='NS' & escape_status=='non-escape',pnorm(abs(summary(lmer(escape_Pct~I(lineage=='Myeloid cells')+(1|Gene)))$coef[2,3]),lower=F)]

sapply(lineage_order[1:5],function(myLINEAGE){Table_S16[condition == "NS" & escape_status == "escape", summary(lmer(rank(escape_Pct) ~ I(lineage %in% myLINEAGE) + (1 | Gene)))$coef[2, 3]]})
#     B cells      NK cells Myeloid cells     CD4 cells     CD8 cells 
#  0.05118778    0.47258538   -3.15271420    1.00532070    1.55587240 
sapply(lineage_order[1:5],function(myLINEAGE){Table_S16[condition == "NS" & escape_status == "escape", pnorm(abs(summary(lmer(rank(escape_Pct) ~ I(lineage %in% myLINEAGE) + (1 | Gene)))$coef[2, 3]), lower = F)]})
#  B cells      NK cells Myeloid cells     CD4 cells     CD8 cells 
#  0.4795879449  0.3182545077  0.0008088005	  0.1573712242  0.0598692183 

sapply(lineage_order[1:5],function(myLINEAGE){Table_S16[condition == "NS" & escape_status == "non-escape", summary(lmer(rank(escape_Pct) ~ I(lineage %in% myLINEAGE) + (1 | Gene)))$coef[2, 3]]})
#   B cells      NK cells Myeloid cells     CD4 cells     CD8 cells 
# 0.2951655    -3.8410392     2.4046183     1.1342804    -1.6065200 
sapply(lineage_order[1:5],function(myLINEAGE){Table_S16[condition == "NS" & escape_status == "non-escape", pnorm(abs(summary(lmer(rank(escape_Pct) ~ I(lineage %in% myLINEAGE) + (1 | Gene)))$coef[2, 3]), lower = F)]})
#       B cells      NK cells Myeloid cells     CD4 cells     CD8 cells 
#  3.839337e-01  6.125728e-05  8.094682e-03  1.283385e-01  5.407985e-02 
sapply(lineage_order[1:5],function(myLINEAGE){Table_S16[condition == "NS" & escape_status == "PAR", summary(lmer(rank(escape_Pct) ~ I(lineage %in% myLINEAGE) + (1 | Gene)))$coef[2, 3]]})
  #     B cells      NK cells Myeloid cells     CD4 cells     CD8 cells 
  #  -0.9014094    -0.9526146     1.0289941    -0.5995517     1.0126263 
sapply(lineage_order[1:5],function(myLINEAGE){Table_S16[condition == "NS" & escape_status == "PAR", pnorm(abs(summary(lmer(rank(escape_Pct) ~ I(lineage %in% myLINEAGE) + (1 | Gene)))$coef[2, 3]), lower = F)]})
    #   B cells      NK cells Myeloid cells     CD4 cells     CD8 cells 
    # 0.1836853     0.1703927     0.1517412     0.2744025     0.1556194 


# ### boxplot of escape per lineage/celltype and condition
# ymax=.5
# Fig_data <- escape_per_lineage[Gene_class=='nonPAR_escape' & condition=='NS', ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none",rotate.x=90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# #p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") + coord_cartesian(ylim=c(0,ymax))
# pdf(sprintf("%s/Figure3_panels/06d2_Pct_Escape__known_escape_Genes__by_lineage_NS_boxplot.pdf", FIGURE_DIR), width =  1.8, height = 2.5)
# print(p)
# dev.off()


#####################################################################################################################
#####################################################################################################################
################ 						link XCI escape per sample with Age  														    	 ##################
#####################################################################################################################
#####################################################################################################################


# #test_per_gene=escape_per_lineage_IID[lineage!='other' & lineage!='Progenitor cells ',.(nObs=.N, betaAge=as.numeric(try(summary(lm(Ratio~AGE))$coeff['AGE',1])), P=as.numeric(try(summary(lm(Ratio~AGE))$coeff['AGE',4]))),keyby=.(lineage,Gene)]
# test_per_gene <- test_per_gene[nObs>30 & !is.na(P),][order(P)]
# test_per_gene[,FDR:=p.adjust(P,'BH')]

# test_per_gene=escape_per_lineage_IID[lineage!='other' & lineage!='Progenitor cells',.(nObs=.N, meanRatio=mean(Ratio), betaAge=as.numeric(try(summary(lm(Ratio~AGE))$coeff['AGE',1])), P=as.numeric(try(summary(lm(Ratio~AGE))$coeff['AGE',4]))),keyby=.(lineage,Gene, Gene_class)]
# test_per_gene <- test_per_gene[nObs>50 & meanRatio>.05 & grepl('nonPAR', Gene_class) & !is.na(P),][order(P)]
# test_per_gene[,FDR:=p.adjust(P,'BH')]


# p <- ggplot(escape_per_lineage_IID[!grepl('XIST',Gene) & lineage!='other' & lineage!='Progenitor cells',.(Ratio=mean(Ratio)),by=.(lineage,Gene_class,AGE)],aes(x=AGE,y=Ratio,group=Gene_class,col=Xchr_mapping[Gene_class]))
# p <- p + geom_line(alpha=.5) + facet_grid(cols=vars(lineage))
# p <- p + theme_plot(lpos='top')
# p <- p + scale_color_manual(values = Xchr_colors)
# p <- p + geom_smooth(method = "lm") + xlim(c(25,85))
# pdf(sprintf("%s/07_XCI_escape_per_ind_geneLevel/07b_XCI_escape_per_class_vs_AGE.pdf", FIGURE_DIR), width = 4, height = 3)
# print(p)
# dev.off()





# FigData=escape_per_lineage_IID[!grepl('XIST',Gene) & lineage!='other' & lineage!='Progenitor cells',]
# FigData[,meanRatio:=mean(Ratio),by=Gene]
# FigData[,Gene_class:=case_when(Gene_class%in%c('PAR1','PAR2')~'PAR1',
#  																	meanRatio>.1~'non-PAR Escape',
#  																	TRUE~'non-PAR Inactive')]
# FigData=FigData[,.(Ratio=mean(Ratio)),by=.(lineage,Gene_class,AGE)]

# p <- ggplot(FigData,aes(x=AGE,y=Ratio,col=Gene_class))
# p <- p + geom_line(alpha=.5) + facet_grid(cols=vars(lineage))
# p <- p + theme_plot(lpos='top')
# p <- p + scale_color_manual(values = Xchr_colors)
# p <- p + geom_smooth(method = "lm") + xlim(c(25,85))
# pdf(sprintf("%s/07_XCI_escape_per_ind_geneLevel/07b_XCI_escape_per_class_vs_AGE_v2.pdf", FIGURE_DIR), width = 4, height = 3)
# print(p)
# dev.off()
# FigData[,.(P=summary(lm(Ratio~AGE))$coeff[2,4]),keyby=.(lineage,Gene_class)][,FDR:=p.adjust(P,'BH')][1:.N,]


Escape_per_IND <- escape_per_lineage_IID[!grepl("XIST", Gene) & lineage != "other" & lineage != "Progenitor cells", ]
Escape_per_IND[, meanRatio := mean(Ratio), by = Gene]
Escape_per_IND[, escape_status := case_when(
  Gene_class %in% c("PAR1", "PAR2") ~ "PAR",
  meanRatio > .1 ~ "escape",
  TRUE ~ "non-escape"
)]
Escape_per_IND <- Escape_per_IND[, .(Ratio = mean(Ratio)), by = .(lineage, escape_status, IID, AGE)]
fwrite(Escape_per_IND, file = sprintf("%s/EscapeRatio_aggregated_per_IND_lineage.tsv", FIGURE_DIR), sep = "\t")

inrt <- function(x) {
  qnorm(rank(x) / (1 + length(x)), mean(x, na.rm = T), sd(x, na.rm = T))
}
Escape_per_IND[, .(P = summary(lm(Ratio ~ AGE))$coeff[2, 4]), keyby = .(lineage, escape_status)][, FDR := p.adjust(P, "BH"),by=escape_status][1:.N, ]
#           lineage escape_status          P       FDR
#            <char>        <char>      <num>     <num>
#  1:       B cells           PAR 0.45029685 0.7021442
#  2:       B cells        escape 0.72450640 0.8237324
#  3:       B cells    non-escape 0.83963926 0.8396393
#  4:     CD4 cells           PAR 0.09399008 0.4699504
#  5:     CD4 cells        escape 0.73020508 0.8237324
#  6:     CD4 cells    non-escape 0.15169260 0.5390013
#  7:     CD8 cells           PAR 0.58977975 0.7021442
#  8:     CD8 cells        escape 0.82373243 0.8237324
#  9:     CD8 cells    non-escape 0.32340080 0.5390013
# 10: Myeloid cells           PAR 0.54584848 0.7021442
# 11: Myeloid cells        escape 0.03387048 0.1693524
# 12: Myeloid cells    non-escape 0.24210112 0.5390013
# 13:      NK cells           PAR 0.70214420 0.7021442
# 14:      NK cells        escape 0.33170875 0.8237324
# 15:      NK cells    non-escape 0.79857986 0.8396393
Escape_per_IND[, inrt_Ratio := inrt(Ratio), keyby = .(lineage, escape_status)]
Escape_per_IND[, .(P = summary(lm(inrt_Ratio ~ AGE))$coeff[2, 4]), keyby = .(lineage, escape_status)][, FDR := p.adjust(P, "BH"),by=escape_status][1:.N, ]
#           lineage escape_status          P       FDR
#            <char>        <char>      <num>     <num>
#  1:       B cells           PAR 0.41561812 0.7227069
#  2:       B cells        escape 0.82933270 0.8722226
#  3:       B cells    non-escape 0.63275925 0.6327593
#  4:     CD4 cells           PAR 0.06976150 0.3488075
#  5:     CD4 cells        escape 0.82663921 0.8722226
#  6:     CD4 cells    non-escape 0.12832178 0.3208044
#  7:     CD8 cells           PAR 0.57816550 0.7227069
#  8:     CD8 cells        escape 0.87222257 0.8722226
#  9:     CD8 cells    non-escape 0.38525217 0.6327593
# 10: Myeloid cells           PAR 0.51201912 0.7227069
# 11: Myeloid cells        escape 0.02478429 0.1239215
# 12: Myeloid cells    non-escape 0.08910590 0.3208044
# 13:      NK cells           PAR 0.75877815 0.7587782
# 14:      NK cells        escape 0.35744226 0.8722226
# 15:      NK cells    non-escape 0.63214755 0.6327593


# p <- ggplot(FigData,aes(x=AGE,y=Ratio,col=Gene_class))
# p <- p + geom_line(alpha=.5) + facet_grid(cols=vars(lineage))
# p <- p + theme_plot(lpos='top')
# p <- p + scale_color_manual(values = Xchr_colors)
# p <- p + geom_smooth(method = "lm") + xlim(c(25,85))
# pdf(sprintf("%s/07_XCI_escape_per_ind_geneLevel/07b_XCI_escape_per_class_vs_AGE_v3.pdf", FIGURE_DIR), width = 4, height = 3)
# print(p)
# dev.off()

Xchr_colors_3levels=setNames(Xchr_colors[c('PAR1','non-PAR Escape','non-PAR Inactive')],c('PAR','escape','non-escape'))
##### Fig 3E
FigData <- Escape_per_IND[, .(Ratio = mean(Ratio), inrt_Ratio = mean(inrt_Ratio)), by = .(lineage, escape_status, AGE)]
p <- ggplot(FigData, aes(x = AGE, y = 100*inrt_Ratio, col = escape_status))
p <- p + geom_line(alpha = .5) + facet_grid(cols = vars(factor(lineage,lineage_order)))
p <- p + theme_plot(lpos = "top")
p <- p + scale_color_manual(values = Xchr_colors_3levels)
p <- p + geom_smooth(method = "lm") + xlim(c(25, 85))
p <- p + ylab("Mean percentage of RNA\n  transcribed from Xi\n (across genes)")
pdf(sprintf("%s/Figure3_panels/3E_XCI_escape_per_class_vs_AGE_v5.pdf", FIGURE_DIR), width = 3, height = 2.5)
print(p)
dev.off()

p <- p + scale_y_continuous(trans='sqrt',breaks=c(0,0.01,0.04,0.1,0.2,0.3,0.4,0.5)*100)
pdf(sprintf("%s/Figure3_panels/3E_XCI_escape_per_class_vs_AGE_v5_sqrt_scale.pdf", FIGURE_DIR), width = 3, height = 2.5)
print(p)
dev.off()
fwrite(Escape_per_IND, file = sprintf("%s/EscapeRatio_aggregated_per_IND_lineage.tsv", FIGURE_DIR), sep = "\t")
fwrite(FigData, file = sprintf("%s/Figure3_panels/3E_XCI_escape_per_class_vs_AGE_sourcedata.tsv", FIGURE_DIR), sep = "\t")
# FigData <- fread(sprintf("%s/Figure3_panels/3E_XCI_escape_per_class_vs_AGE_sourcedata.tsv", FIGURE_DIR), sep = "\t")

# FigData=escape_per_lineage_IID[!grepl('XIST',Gene) & lineage!='other' & lineage!='Progenitor cells',]
# FigData[,meanRatio:=mean(Ratio),by=Gene]
# FigData[,Gene_class:=case_when(Gene_class%in%c('PAR1','PAR2')~'PAR1',
#  																	meanRatio>.02~'non-PAR Escape',
#  																	TRUE~'non-PAR Inactive')]
# FigData=FigData[,.(Ratio=mean(Ratio)),by=.(lineage,Gene_class,AGE)]

# p <- ggplot(FigData,aes(x=AGE,y=Ratio,col=Gene_class))
# p <- p + geom_line(alpha=.5) + facet_grid(cols=vars(lineage))
# p <- p + theme_plot(lpos='top')
# p <- p + scale_color_manual(values = Xchr_colors)
# p <- p + geom_smooth(method = "lm") + xlim(c(25,85))
# pdf(sprintf("%s/07_XCI_escape_per_ind_geneLevel/07b_XCI_escape_per_class_vs_AGE_v4.pdf", FIGURE_DIR), width = 4, height = 3)
# print(p)
# dev.off()
# FigData[,.(P=summary(lm(Ratio~AGE))$coeff[2,4]),keyby=.(lineage,Gene_class)][,FDR:=p.adjust(P,'BH')][1:.N,]


Escape_per_IND_cond <- escape_per_lineage_IID_cond[!grepl("XIST", Gene) & lineage != "other" & lineage != "Progenitor cells", ]
Escape_per_IND_cond[, meanRatio := mean(Ratio), by = Gene]
Escape_per_IND_cond[, escape_status := case_when(
  Gene_class %in% c("PAR1", "PAR2") ~ "PAR",
  meanRatio > .1 ~ "escape",
  TRUE ~ "non-escape"
)]
Escape_per_IND_cond <- Escape_per_IND_cond[, .(Ratio = mean(Ratio)), by = .(lineage, condition, escape_status, IID, AGE)]
Escape_per_IND_cond[, inrt_Ratio := inrt(Ratio), keyby = .(lineage, condition, escape_status)]
Escape_per_IND_cond[, .(P = summary(lm(inrt_Ratio ~ AGE))$coeff[2, 4]), keyby = .(lineage, condition, escape_status)][, FDR := p.adjust(P, "BH"), by = escape_status][1:.N, ]


FigData <- Escape_per_IND_cond[, .(Ratio = mean(Ratio)), by = .(lineage, condition, escape_status, AGE)]
##### Fig  Supp (not used)
p <- ggplot(FigData, aes(x = AGE, y = Ratio, col = escape_status))
p <- p + geom_line(alpha = .5) + facet_grid(condition ~ lineage)
p <- p + theme_plot(lpos = "top")
p <- p + scale_color_manual(values = Xchr_colors_3levels)
p <- p + geom_smooth(method = "lm") + xlim(c(25, 85))
pdf(sprintf("%s/FigureS14_panels/S14x_XCI_escape_per_class_vs_AGE__withCondition.pdf", FIGURE_DIR), width = 4, height = 3)
print(p)
dev.off()
fwrite(FigData, file = sprintf("%s/FigureS14_panels/S14x_XCI_escape_per_class_vs_AGE__withCondition_sourcedata.tsv", FIGURE_DIR), sep = "\t")

fwrite(Escape_per_IND_cond, file = sprintf("%s/EscapeRatio_aggregated_per_IND_lineage_cond.tsv", FIGURE_DIR), sep = "\t")

#####################################################################################################################
#####################################################################################################################
################ 						quantify XCIskew per sample  															 					#####################
#####################################################################################################################
#####################################################################################################################

dir.create(sprintf("%s/04_XCI_SKEW_per_ind", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)

# XCI_skew_perIID <- haplotype_count_per_cell[, .(.N, p_i = mean(Xa == "Allele_A"), XCI_skew = (mean(Xa == "Allele_A") - .5)^2), keyby = .(IID = Sample_ID)]
# XCI_skew_perIID[, sampling_variance := p_i * (1 - p_i) / N]
# XCI_skew_perIID <- merge(XCI_skew_perIID, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
# XCI_skew_perIID[, corrected_XCIskew := XCI_skew - sampling_variance]
# XCI_skew_perIID[, summary(lm(XCI_skew ~ sampling_variance + AGE))]
# XCI_skew_perIID[, summary(lm(corrected_XCIskew ~ AGE))]

# XCI_skew_perSample <- haplotype_count_per_cell[, .(.N, p_i = mean(Xa == "Allele_A"), XCI_skew = (mean(Xa == "Allele_A") - .5)^2), keyby = .(IID = Sample_ID, condition)]
# XCI_skew_perSample[, sampling_variance := p_i * (1 - p_i) / N]
# XCI_skew_perSample <- merge(XCI_skew_perSample, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")

# XCI_skew_perSample[condition == "NS", summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff["AGE",4]] # 0.0824037
# XCI_skew_perSample[condition == "IAV", summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff["AGE",4]] # 0.07343083
# XCI_skew_perSample[condition == "COV", summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff["AGE",4]] # 0.1052671

# XCI_skew_perSample[, summary(lm(XCI_skew ~ sampling_variance + AGE + condition))]
# # Coefficients:
# #                     Estimate Std. Error t value Pr(>|t|)
# # (Intercept)        3.936e-02  8.421e-03   4.674 3.71e-06 ***
# # sampling_variance -4.813e+01  5.935e+00  -8.108 3.29e-15 ***
# # AGE                3.954e-04  1.329e-04   2.974  0.00306 **
# # conditionIAV       1.498e-03  4.316e-03   0.347  0.72872
# # conditionNS        2.130e-03  4.315e-03   0.494  0.62185

# # per lineage
# XCI_skew_perSample_x_lineage <- haplotype_count_per_cell[, .(.N, p_i = mean(Xa == "Allele_A"), XCI_skew = (mean(Xa == "Allele_A") - .5)^2), keyby = .(IID = Sample_ID, lineage, condition)]
# XCI_skew_perSample_x_lineage[, sampling_variance := p_i * (1 - p_i) / N]
# XCI_skew_perSample_x_lineage <- merge(XCI_skew_perSample_x_lineage, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
# XCI_skew_perSample_x_lineage[, corrected_XCIskew := XCI_skew - sampling_variance]
# XCI_skew_perSample_x_lineage[, Nobs := .N, by = .(lineage, condition)]
# XCI_skew_perSample_x_lineage[, summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff[3, 4], by = .(condition, lineage)]
# #XCI_skew_perSample_x_lineage[Nobs > 50, .(Beta_age = summary(lm(XCI_skew ~ AGE + sampling_variance))$coeff[2, 1], P = summary(lm(XCI_skew ~ AGE + sampling_variance))$coeff[2, 4]), by = .(condition, lineage)]
# Tabsle_SX <- XCI_skew_perSample_x_lineage[Nobs > 50 & lineage!='other', .(Beta_age = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 1], P = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 4]), by = .(condition, lineage)]
# Tabsle_SX[,FDR:=p.adjust(P,'BH')]
# #res <- XCI_skew_perSample_x_lineage[, .(Beta_age = summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff[3, 1], P = summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff[3, 4]), by = .(condition, lineage)]
# Tabsle_SX

# per lineage, no condition
XCI_skew_perIID_x_lineage <- haplotype_count_per_cell[, .(Ncell=.N, p_i = mean(Xa == "Allele_A"), XCI_skew = (mean(Xa == "Allele_A") - .5)^2), keyby = .(IID = Sample_ID, lineage)]
XCI_skew_perIID_x_lineage[, sampling_variance := p_i * (1 - p_i) / Ncell]
XCI_skew_perIID_x_lineage <- merge(XCI_skew_perIID_x_lineage, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
XCI_skew_perIID_x_lineage[, corrected_XCIskew := XCI_skew - sampling_variance]
XCI_skew_perIID_x_lineage[, Nobs := .N, by = .(lineage)]
XCI_skew_perIID_x_lineage[, summary(lm(XCI_skew ~ sampling_variance + AGE))$coeff[3, 4], by = .(lineage)]
# XCI_skew_perIID_x_lineage[N > 100 & Nobs > 50, .(Beta_age = summary(lm(XCI_skew ~ AGE + sampling_variance))$coeff[2, 1], P = summary(lm(XCI_skew ~ AGE + sampling_variance))$coeff[2, 4]), by = .(lineage)]
Table_part1 <- XCI_skew_perIID_x_lineage[Ncell> 50 & Nobs > 50, .(Beta_age = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 1], P = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 4]), by = .(lineage)][, FDR := p.adjust(P, "BH")][1:.N]
Table_part1
# XCI_skew_perIID_x_lineage[Nobs > 50, .(Beta_age = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 1], P = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 4]), by = .(lineage)]

#          lineage     Beta_age           P        FDR
#           <char>        <num>       <num>      <num>
# 1:       B cells 0.0006434446 0.034478088 0.05746348
# 2:     CD4 cells 0.0001661057 0.465946363 0.46594636
# 3:     CD8 cells 0.0003385411 0.166119805 0.20764976
# 4: Myeloid cells 0.0009556178 0.014983449 0.03745862
# 5:      NK cells 0.0011956202 0.002209192 0.01104596



# # per celltype
# XCI_skew_perSample_x_celltype <- haplotype_count_per_cell[, .(.N, p_i = mean(Xa == "Allele_A"), XCI_skew = (mean(Xa == "Allele_A") - .5)^2), keyby = .(IID = Sample_ID, celltype, condition)]
# XCI_skew_perSample_x_celltype[, sampling_variance := p_i * (1 - p_i) / N]
# XCI_skew_perSample_x_celltype <- merge(XCI_skew_perSample_x_celltype, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
# XCI_skew_perSample_x_celltype[, Nobs := .N, by = .(celltype, condition)]
# XCI_skew_perSample_x_celltype[, corrected_XCIskew := XCI_skew - sampling_variance]
# #XCI_skew_perSample_x_celltype[Nobs > 50, .(Beta_age = summary(lm(XCI_skew ~ AGE + sampling_variance))$coeff[2, 1], P = summary(lm(XCI_skew ~ AGE + sampling_variance))$coeff[2, 4]), by = .(condition, celltype)]
# XCI_skew_perSample_x_celltype[Nobs > 50, .(Beta_age = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 1], P = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 4]), by = .(condition, celltype)]

# per celltype, no condition
XCI_skew_perIID_x_celltype <- haplotype_count_per_cell[, .(Ncell=.N, p_i = mean(Xa == "Allele_A"), XCI_skew = (mean(Xa == "Allele_A") - .5)^2), keyby = .(IID = Sample_ID, celltype)]
XCI_skew_perIID_x_celltype[, sampling_variance := p_i * (1 - p_i) / Ncell]
XCI_skew_perIID_x_celltype <- merge(XCI_skew_perIID_x_celltype, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
XCI_skew_perIID_x_celltype[Ncell > 10, Nobs10 := .N, by = .(celltype)]
XCI_skew_perIID_x_celltype[, Nobs := .N, by = .(celltype)]
XCI_skew_perIID_x_celltype[, corrected_XCIskew := XCI_skew - sampling_variance]
# XCI_skew_perIID_x_celltype[Nobs>50,.(Beta_age = summary(lm(XCI_skew~AGE+sampling_variance))$coeff[2,1], P = summary(lm(XCI_skew~AGE+sampling_variance))$coeff[2,4]),by=.(celltype)]
Table_part2 <- XCI_skew_perIID_x_celltype[Nobs > 50, .(Beta_age = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 1], P = summary(lm(corrected_XCIskew ~ AGE))$coeff[2, 4]), by = .(celltype)][order(Beta_age)]
Table_part2[, FDR := p.adjust(P, "BH")]
Table_part2 
#                  celltype      Beta_age          P
#                    <char>         <num>      <num>
#  1:             T.CD4.CTL -1.248648e-03 0.11657934
#  2:                 B.CD5 -1.231558e-03 0.21204148
#  3:             NK.M.LIKE -4.726181e-04 0.64587639
#  4:   T.Activated_MIR155+ -3.822820e-04 0.71032449
#  5:     B.Atypical_memory -2.957104e-04 0.67109817
#  6:                   cDC -1.517317e-04 0.84318811
#  7:            T.CD4.TH22 -1.105268e-04 0.78525946
#  8:     B.Switched_memory -8.875508e-05 0.78898408
#  9:           T.Reg.KLRB1 -4.272077e-05 0.95154363
# 10:              T.CD8.CM -1.708562e-05 0.96370400
# 11:               T.Reg.N -4.283144e-06 0.99095104
# 12: B.non_Switched_memory  1.110236e-06 0.99730466
# 13:                NK.brt  5.534958e-05 0.91750772
# 14:               T.CD4.N  6.014290e-05 0.80287734
# 15:                  T.DN  8.767301e-05 0.93950451
# 16:             T.CD4.Tfh  1.723077e-04 0.48129077
# 17:             T.CD4.TH2  2.180343e-04 0.42593523
# 18:            T.CD4.TH17  2.187367e-04 0.49776204
# 19:          T.CD4.TH1_17  3.059164e-04 0.22728504
# 20:         T.CD8.CM.CCR4  3.512461e-04 0.31555675
# 21:           Progenitors  3.907767e-04 0.63424680
# 22:                T.gd.E  4.103519e-04 0.49115636
# 23:                  ILC2  4.621136e-04 0.67399969
# 24:             T.CD8.NKT  5.425813e-04 0.55006099
# 25:              T.CD8.EM  5.429302e-04 0.08367914
# 26:               T.CD8.N  5.500658e-04 0.07147262
# 27:          T.Reg.Memory  5.601432e-04 0.18244796
# 28:             MONO.CD16  7.727872e-04 0.11541129
# 29:               B.Naive  9.183019e-04 0.01897194
# 30:                   pDC  9.183694e-04 0.29609916
# 31:             MONO.CD14  9.321487e-04 0.01623494
# 32:            T.CD8.EMRA  9.581421e-04 0.04596288
# 33:                  MAIT  9.786600e-04 0.03089309
# 34:                  ILC1  1.091156e-03 0.42624975
# 35:                NK.dim  1.110593e-03 0.00324855
# 36:                T.gd.N  1.319491e-03 0.18099963
# 37:          Plasma_cells  1.782008e-03 0.10195576
# 38:               T.CD8AA  1.870415e-03 0.06873990
#                  celltype      Beta_age          P
setnames(Table_part1,'lineage','celltype')
fwrite(rbind(Table_part1,Table_part2),file=sprintf("%s/Tables/TableSX_XCIskewCorrected_per_lineage_and_celltype_vs_AGE_over50cells.txt", FIGURE_DIR),sep='\t')

pdf(sprintf("%s/Figure3_panels/3F_XCIskewCorrected_per_lineage_vs_AGE_over50cells.pdf", FIGURE_DIR), width = 3, height = 2)
ggplot(XCI_skew_perIID_x_lineage[Ncell > 50, ], aes(x = AGE, y = corrected_XCIskew, col = factor(lineage, lineage_order))) +
  scale_color_manual(values = lineage_color) +
  geom_point(size = .3) +
  theme_plot(lpos = "none") +
  xlim(c(25, 85)) +
  geom_smooth(method = "lm", col = "black", linewidth = 0.5) +
  ylab("XCI skew \n(deviation from balanced XCI)") +
	facet_grid(~factor(lineage, lineage_order))
dev.off()
fwrite(XCI_skew_perIID_x_lineage,sprintf("%s/Figure3_panels/3F_XCIskewCorrected_per_lineage_vs_AGE_over50cells_sourcedata.tsv", FIGURE_DIR),sep='\t')
XCI_skew_perIID_x_lineage <- fread(sprintf("%s/Figure3_panels/3F_XCIskewCorrected_per_lineage_vs_AGE_over50cells_sourcedata.tsv", FIGURE_DIR), sep = "\t")
# pdf(sprintf("%s/04_XCI_SKEW_per_ind/04b_XCIskew_corrected_per_lineage_vs_AGE_over10cells.pdf", FIGURE_DIR), width = 4, height = 4)
# ggplot(XCI_skew_perIID_x_lineage[N >= 10 & lin, ], aes(x = AGE, y = corrected_XCIskew, col = lineage)) +
#   geom_point() +
#   scale_color_manual(values = lineage_color) +
#   theme_plot() +
#   geom_smooth(method = "lm", col = "black") +
#   ylab("XCI skew (squared deviation from balanced XCI, corrected for Ncells))") +
#   facet_grid(~lineage)
# dev.off()

# pdf(sprintf("%s/FigureS14_panels/04b_XCIskew_per_lineage_vs_AGE_over100cells.pdf", FIGURE_DIR), width = 3, height = 2)
# ggplot(XCI_skew_perIID_x_lineage[N > 100, ], aes(x = AGE, y = pmin(p_i, 1 - p_i), col = lineage)) +
#   scale_color_manual(values = lineage_color) +
#   geom_point(size=.3) +
#   theme_plot(lpos = "none") + xlim(c(25, 85)) +
#   geom_smooth(method = "lm", col = "black", linewidth=0.5) +
#   ylab("Frequency of XCI\n of least inactivated haplotype") +
#   facet_grid(~lineage)
# dev.off()


pdf(sprintf("%s/FigureS14_panels/S14C_XCIskew_corrected_per_celltype_vs_AGE.pdf", FIGURE_DIR), width = 3, height = 4)
plotted_celltype <- names(cell_color)[names(cell_color) %in% XCI_skew_perIID_x_celltype[Ncell > 10 & Nobs10 > 50, celltype]]
ggplot(XCI_skew_perIID_x_celltype[Ncell > 10 & Nobs10 > 50, ], aes(x = AGE, y = corrected_XCIskew, col = celltype)) +
  geom_point(size = .3) +
  scale_color_manual(values = cell_color) +
  theme_plot(lpos = "none") +
  xlim(c(25, 85)) +
  geom_smooth(method = "lm", col = "black", linewidth = 0.5) +
  ylab("XCI skew (deviation from balanced XCI)") +
  facet_wrap(~ factor(celltype_mapping[celltype], celltype_mapping[plotted_celltype]), ncol = 4)
dev.off()
fwrite(XCI_skew_perIID_x_celltype,sprintf("%s/FigureS14_panels/S14C_XCIskew_corrected_per_celltype_vs_AGE_sourcedata.tsv", FIGURE_DIR),sep='\t')


# pdf(sprintf("%s/04_XCI_SKEW_per_ind/04d_XCIskew_per_celltype_vs_AGE.pdf", FIGURE_DIR), width = 3, height = 4)
# plotted_celltype <- names(cell_color)[names(cell_color)%in%XCI_skew_perIID_x_celltype[N > 10 & Nobs10 > 50, celltype]]
# ggplot(XCI_skew_perIID_x_celltype[N > 10 & Nobs10 > 50, ], aes(x = AGE, y = pmin(p_i, 1 - p_i), col = celltype)) +
#   geom_point(size = .3) +
#   scale_color_manual(values = cell_color) +
#   theme_plot(lpos = "none") + xlim(c(25, 85)) +
#   geom_smooth(method = "lm", col = "black", linewidth=0.5) +
#   ylab("Frequency of XCI\n of least inactivated haplotype") +
#   facet_wrap(~factor(celltype_mapping[celltype],celltype_mapping[plotted_celltype]),ncol=4)
# dev.off()


# pdf(sprintf("%s/04_XCI_SKEW_per_ind/04e_XCIskew_per_IID_vs_AGE.pdf", FIGURE_DIR), width = 2, height = 2)
# ggplot(XCI_skew_perIID[N > 100, ], aes(x = AGE, y = corrected_XCIskew)) +
#  geom_point(size = .3) +
#  theme_plot(lpos = "none") + xlim(c(25, 85)) +
#  geom_smooth(method = "lm", col = "black", linewidth=0.5) +
#   ylab("XCI skew\n(squared deviation from balanced XCI,\ncorrected for Ncells)")
# dev.off()

# pdf(sprintf("%s/04_XCI_SKEW_per_ind/04f_XCIskew_per_IID_vs_AGE.pdf", FIGURE_DIR), width = 2, height = 2)
# ggplot(XCI_skew_perIID[N > 300, ], aes(x = AGE, y = pmin(p_i, 1 - p_i))) +
#  geom_point(size = .3) +
#  theme_plot(lpos = "none") + xlim(c(25, 85)) +
#  geom_smooth(method = "lm", col = "black", linewidth=0.5) +
#   ylab("Frequency of XCI\n of least inactivated haplotype")
# dev.off()
# XCI_skew_perSample_x_celltype[Nobs>50,.(Beta_age = summary(lm(corrected_XCIskew~AGE))$coeff[2,1], P = summary(lm(corrected_XCIskew~AGE))$coeff[2,4]),by=.(condition,celltype)][condition=='COV',][order(Beta_age)]
######

XCI_skew_perIID[XCI_skew > .2, IID]
# Key: <IID>
#            IID     N       p_i  XCI_skew sampling_variance   AGE GENDER corrected_XCIskew
#         <char> <int>     <num>     <num>             <num> <int> <char>             <num>
# 1: LabExMI-610   850 0.9811765 0.2315308      2.172848e-05    60 female         0.2315091
# 2: LabExMI-899  1743 0.9541021 0.2062087      2.512407e-05    72 female         0.2061836


high_Skew_IID <- XCI_skew_perIID_x_lineage[(p_i > .95 | p_i < .05) & Ncell > 50, ]
merge(raw_exp_result, high_Skew_IID, by = c("IID", "lineage"))
ALT_active_SNPs_highXCIskew <- unique(merge(raw_exp_result, high_Skew_IID, by = c("IID", "lineage"))[Xa_count > 0 & ALTcount == Xa_count & Region == "exonic" & OKG_EUR > .05, .(SNP_ID, Gene, IID)])

# REVEL_score <- list()
# REVEL_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/plots/segments"
# for (file in dir(REVEL_DIR)) {
#   REVEL_score[[file]] <- fread(sprintf("%s/%s", REVEL_DIR, file))
# }
# REVEL_score <- rbindlist(REVEL_score)
# REVEL_score[, SNP_ID := paste(chr, grch38_pos, ref, alt, sep = ":")]
# # reannotate as deleterious and update numbers in the paper

non_escape_genes=Table_S16[escape_status=='non-escape',Gene]
# filter out escape genes fisrt 
# merge(ALT_active_SNPs_highXCIskew,REVEL_score,by='SNP_ID')[Gene %in% non_escape_genes][,.N,by=IID]

# /Volumes/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/plots/segments

#ALT_active_SNPs_highXCIskew_all <- unique(merge(raw_exp_result, high_Skew_IID, by = c("IID", "lineage"))[Xa_count > 0 & ALTcount == Xa_count, .(SNP_ID, Gene, IID)])
ALT_active_SNPs_highXCIskew_all <- unique(merge(raw_exp_result, high_Skew_IID, by = c("IID", "lineage"))[Xa_count > 0 & ALTcount == Xa_count, .(SNP_ID, Gene, IID, REF_allele=toupper(substr(REF_allele,1,1)),Xa)])
write(apply(ALT_active_SNPs_highXCIskew_all[Gene%in%non_escape_genes,str_split(unique(SNP_ID),':',simplify=T)],1,function(x){sprintf('chromosome\t%s\t%s\t%s\t%s',x[1],x[2],x[3],x[4])}),file='/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/SNP_nexus_input.txt')

Ens_pred=fread('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/SNP_nexus_output/chrX-tsv/a056d1a1be38_ensembl.tsv')
Table_S17_expressed_Nsyn=merge(ALT_active_SNPs_highXCIskew_all,unique(Ens_pred[Consequence=='non-syn',.(SNP_ID=gsub('chr','',gsub('/',':',ID)), Gene)]),by='SNP_ID',suffix=c('','.SNPnexus'))
fwrite(Table_S17_expressed_Nsyn,file=sprintf('%s/Tables/Table_S17_expressed_Nsyn.tsv',FIGURE_DIR),sep='\t')
Table_S17_expressed_Nsyn[Gene %in% non_escape_genes,][,.N,by=IID]
#            IID     N
#         <char> <int>
# 1: LabExMI-808     4
# 2: LabExMI-695     1
# 3: LabExMI-499     1
# 4: LabExMI-284     2
# 5: LabExMI-623     1
# 6: LabExMI-673     3
# 7: LabExMI-885     4
# 8: LabExMI-899     2
# 9: LabExMI-299     1

# NC_pred=fread('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/SNP_nexus_output/chrX-tsv/a056d1a1be38_noncoding_prediction.tsv')
# NC_pred[,ReMM_num:=as.numeric(gsub('(.*) \\((.*)\\)','\\1',ReMM))]
# NC_pred[,ReMM_class:=gsub('(.*) \\((.*)\\)','\\2',ReMM)]
# NC_pred[,CADD_num:=as.numeric(gsub('(.*) \\((.*)\\)','\\1',CADD))]
# NC_pred[,CADD_class:=gsub('(.*) \\((.*)\\)','\\2',CADD)]
# NC_pred[,SNP_ID:=gsub('chr(.*)/(.*)','\\1:\\2',ID)]

# Table_S17_expressed_NC=merge(ALT_active_SNPs_highXCIskew_all[Gene %in% non_escape_genes,],NC_pred[,.(SNP_ID,ReMM_num,ReMM_class,CADD_num,CADD_class)],by='SNP_ID')
merge(XCI_skew_perIID_x_lineage[IID%in%Table_S17_expressed_Nsyn$IID,],Table_S17_expressed_Nsyn,by='IID')
expressed_allele <- merge(XCI_skew_perIID_x_lineage[IID%in%Table_S17_expressed_Nsyn$IID,],Table_S17_expressed_Nsyn,by='IID',allow.cartesian=TRUE)[(REF_allele=='B' & p_i>.5 )| (REF_allele=='A' & p_i<.5)]
expressed_allele[,Percentage_ALT_allele_expressing_cells:=ifelse(REF_allele=='B',100*p_i,100*(1-p_i))]
FigData <- expressed_allele[SNP_ID=='X:123900661:A:C' & !grepl('Progenitor',lineage) & IID!="LabExMI-623",]

pdf(sprintf("%s/Figure3_panels/3G_XCIskew_non_synonymous_XIAP.pdf", FIGURE_DIR), width = 2.8, height = 2.3)
p <- ggplot(FigData,aes(x=paste0(IID,'\n(Age=',AGE,')'),y=100-Percentage_ALT_allele_expressing_cells,fill=factor(lineage,lineage_order)))
p <- p+ geom_hline(yintercept=50,linetype='dashed',col='grey')
p <- p + geom_bar(position='dodge',stat='identity') +scale_fill_manual(values=lineage_color)+ylab('Percentage of cells\nexpressing the REF allele')
p <- p + xlab('Individual (and lineage)')+theme_plot(rotate.x=90,lpos='right') 
print(p)
dev.off()
fwrite(FigData,file=sprintf('%s/Figure3_panels/3G_XCIskew_non_synonymous_XIAP_sourcedata.tsv',FIGURE_DIR),sep='\t')
FigData <- fread(sprintf('%s/Figure3_panels/3G_XCIskew_non_synonymous_XIAP_sourcedata.tsv',FIGURE_DIR),sep='\t')
# Coding_pred=fread('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/SNP_nexus_output/nonsyn_prediction_9fc084ab15b1.tsv')
# Coding_pred[,CADD_num:=as.numeric(gsub('(.*) \\((.*)\\)','\\1',CADD))]
# Coding_pred[,CADD_class:=gsub('(.*) \\((.*)\\)','\\2',CADD)]
# Coding_pred[,SIFT_num:=as.numeric(gsub('(.*) \\((.*)\\)','\\1',SIFT))]
# Coding_pred[,SIFT_class:=gsub('(.*) \\((.*)\\)','\\2',SIFT)]
# Coding_pred[,PolyPhen2_num:=as.numeric(gsub('(.*) \\((.*)\\)','\\1',PolyPhen2))]
# Coding_pred[,PolyPhen2_class:=gsub('(.*) \\((.*)\\)','\\2',PolyPhen2)]
# Coding_pred[,REVEL_num:=as.numeric(gsub('(.*) \\((.*)\\)','\\1',REVEL))]
# Coding_pred[,REVEL_class:=gsub('(.*) \\((.*)\\)','\\2',REVEL)]

# CLIN_VAR=fread('/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/ZZ_data_export_2026_06_08/scLinaX/SNP_nexus_output/clinvar_9fc084ab15b1.tsv')



dir.create(sprintf("%s/03_XCI_escape_per_ind", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)

# haplotype_count_perSample <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, leakage_nonEsc = mean(Pct_leakage_inactiveX_nonEsc), leakage_Esc = mean(Pct_leakage_inactiveX_Esc), leakage_all = mean(Pct_leakage_inactiveX_all)), by = .(IID, condition)]
# haplotype_count_perSample <- merge(haplotype_count_perSample, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")

# haplotype_count_perSample_wide <- dcast(haplotype_count_perSample, IID + AGE + GENDER~ factor(condition, names(cond_color)), value.var = c("N", "leakage_nonEsc", "leakage_Esc", "leakage_all"))

# haplotype_count_perSample_wide[N_NS > 10 & N_COV > 10, cor(leakage_nonEsc_NS, leakage_nonEsc_COV, use = "p")]
# haplotype_count_perSample_wide[N_NS > 10 & N_IAV > 10, cor(leakage_nonEsc_NS, leakage_nonEsc_IAV, use = "p")]

# haplotype_count_perSample_wide[N_NS > 10 & N_COV > 10, cor(leakage_Esc_NS, leakage_Esc_COV, use = "p")]
# haplotype_count_perSample_wide[N_NS > 10 & N_IAV > 10, cor(leakage_Esc_NS, leakage_Esc_IAV, use = "p")]

# haplotype_count_perSample_wide[N_NS > 10 & N_COV > 10, cor(leakage_all_NS, leakage_all_COV, use = "p")]
# haplotype_count_perSample_wide[N_NS > 10 & N_IAV > 10, cor(leakage_all_NS, leakage_all_IAV, use = "p")]

# haplotype_count_perSample_wide[N_NS > 10, cor(leakage_nonEsc_NS, leakage_Esc_NS, use = "p")] # 0.2875543 (Pct leakage weakly correlated between escape and non escape)
# haplotype_count_perSample_wide[N_IAV > 10, cor(leakage_nonEsc_IAV, leakage_Esc_IAV, use = "p")] # 0.3948235 (Pct leakage weakly correlated between escape and non escape)
# haplotype_count_perSample_wide[N_COV > 10, cor(leakage_nonEsc_COV, leakage_Esc_COV, use = "p")] # 0.08014468 (Pct leakage weakly correlated between escape and non escape)


# # no significant link between AGE and leakage per sample
# haplotype_count_perSample_wide[N_NS > 10, cor.test(leakage_all_NS, AGE, use = "p")]
# haplotype_count_perSample_wide[N_IAV > 10, cor.test(leakage_all_IAV, AGE, use = "p")]
# haplotype_count_perSample_wide[N_COV > 10, cor.test(leakage_all_COV, AGE, use = "p")]

# # check per lineage:
# haplotype_count_perSample_lineage <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, leakage_nonEsc = mean(Pct_leakage_inactiveX_nonEsc), leakage_Esc = mean(Pct_leakage_inactiveX_Esc), leakage_all = mean(Pct_leakage_inactiveX_all)), by = .(IID, lineage, condition)]
# haplotype_count_perSample_lineage <- merge(haplotype_count_perSample_lineage, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
# haplotype_count_perSample_lineage[, .(.N, cor = cor(leakage_all, AGE, use = "p", method = "s"), P = as.numeric(try(cor.test(leakage_all, AGE, use = "p", method = "s")$p.value))), keyby = .(lineage, condition)][N >= 20, ]
# #              lineage condition     N          cor          P
# #               <char>    <char> <int>        <num>      <num>
# #  1:          B cells       COV    70 -0.045941906 0.70568609
# #  2:          B cells       IAV    62 -0.013505855 0.91702199
# #  3:          B cells        NS    78  0.031131782 0.78671796
# #  4:        CD4 cells       COV    54  0.079021172 0.57004401
# #  5:        CD4 cells       IAV    54 -0.007591221 0.95655328
# #  6:        CD4 cells        NS    56  0.067911212 0.61896793
# #  7:        CD8 cells       COV    47  0.001446886 0.99229875
# #  8:        CD8 cells       IAV    43 -0.126633954 0.41840568
# #  9:        CD8 cells        NS    48 -0.009725358 0.94769258
# # 10:    Myeloid cells       COV   151  0.075005889 0.36002425
# # 11:    Myeloid cells       IAV   149  0.046731892 0.57143411
# # 12:    Myeloid cells        NS   156 -0.006119465 0.93956382
# # 13:         NK cells       COV    32  0.403121080 0.02215405
# # 14:         NK cells       IAV    32  0.096208623 0.60041564
# # 15:         NK cells        NS    23  0.141054406 0.52089214
# # 16: Progenitor cells       COV    24 -0.078363112 0.71588355
# # 17: Progenitor cells       IAV    39  0.068469569 0.67875176
# # 18: Progenitor cells        NS    28 -0.266941829 0.16969253

# # check per celltype:
# haplotype_count_perSample_celltype <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, leakage_nonEsc = mean(Pct_leakage_inactiveX_nonEsc), leakage_Esc = mean(Pct_leakage_inactiveX_Esc), leakage_all = mean(Pct_leakage_inactiveX_all)), by = .(IID, condition, celltype)]
# haplotype_count_perSample_celltype <- merge(haplotype_count_perSample_celltype, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")
# haplotype_count_perSample_celltype[, nInd_with_over_3cells:=sum(N>3),by=celltype]
# haplotype_count_perSample_celltype[, nInd_with_over_10cells:=sum(N>10),by=celltype]
# haplotype_count_perSample_celltype[, .(.N, cor = cor(leakage_all, AGE, use = "p", method = "s"), P = as.numeric(try(cor.test(leakage_all, AGE, use = "p", method = "s")$p.value))), keyby = .(celltype, condition)][N >= 10, ][order(P)[1:10]]
# #                  celltype condition     N        cor          P
# #                    <char>    <char> <int>      <num>      <num>
# #  1:                NK.brt       IAV    23  0.3990103 0.05928544
# #  2:               T.CD4.N       IAV    36 -0.3039753 0.07148163
# #  3:                NK.brt       COV    25  0.3526692 0.08378660
# #  4:              T.CD8.EM       IAV    25 -0.3504721 0.08586771
# #  5:               B.Naive       COV    21  0.3709740 0.09780092
# #  6: B.non_Switched_memory       COV    45 -0.2399184 0.11241872
# #  7:          T.CD4.TH1_17       COV    28 -0.2846968 0.14200245
# #  8:               T.CD8.N        NS    35 -0.2398879 0.16513126
# #  9:           Progenitors        NS    28 -0.2669418 0.16969253
# # 10:             MONO.CD14       COV   148  0.1088258 0.18796876

# haplotype_count_perSample_wide[N_NS > 10, cor.test(leakage_nonEsc_NS, AGE, use = "p")]
# haplotype_count_perSample_wide[N_IAV > 10, cor.test(leakage_nonEsc_IAV, AGE, use = "p")]
# haplotype_count_perSample_wide[N_COV > 10, cor.test(leakage_nonEsc_COV, AGE, use = "p")]

# haplotype_count_perSample_wide[N_NS > 10, cor.test(leakage_Esc_NS, AGE, use = "p")]
# haplotype_count_perSample_wide[N_IAV > 10, cor.test(leakage_Esc_IAV, AGE, use = "p")]
# haplotype_count_perSample_wide[N_COV > 10, cor.test(leakage_Esc_COV, AGE, use = "p")]

# N is the number of cells with >30 X
# pdf(sprintf("%s/03_XCI_escape_per_ind/03a_XCI_escape_per_lineage_vs_AGE.pdf", FIGURE_DIR), width = 4, height = 4)
# ggplot(haplotype_count_perSample_lineage[N > 10, ], aes(x = AGE, y = leakage_all, col = factor(lineage, names(lineage_color)))) +
#   geom_point() +
#   scale_color_manual(values = lineage_color) +
#   theme_plot() +
#   geom_smooth(method = "lm", col = "black") +
#   ylab("percentage of reads from Xi") +
#   facet_grid(factor(condition, names(cond_color)) ~ factor(lineage, names(lineage_color)))
# dev.off()

# pdf(sprintf("%s/03_XCI_escape_per_ind/03b_XCI_escape_per_celltype_vs_AGE_3_cellmin.pdf", FIGURE_DIR), width = 4, height = 4)
# ggplot(haplotype_count_perSample_celltype[N > 3 & nInd_with_over_3cells > 20], aes(x = AGE, y = leakage_all, col = celltype)) +
#   geom_point(size = .3) +
#   scale_color_manual(values = cell_color) +
#   theme_plot(lpos = "none") +
#   geom_smooth(method = "lm", col = "black", stroke = .7) +
#   ylab("percentage of reads from Xi") +
#   facet_wrap(~celltype)
# dev.off()

# pdf(sprintf("%s/03_XCI_escape_per_ind/03c_boxplot_XCI_escape_per_lineage_condition.pdf", FIGURE_DIR), width = 3, height = 2.4)
# ggplot(haplotype_count_perSample_lineage[N > 10, ], aes(x = factor(condition, names(cond_color)), y = leakage_all, fill = factor(condition, names(cond_color)))) +
#   geom_boxplot(notch = TRUE) +
#   scale_fill_manual(values = cond_color) +
#   theme_plot(lpos = "none", rotate.x = 90) +
#   ylab("Percentage of reads from Xi (mean per ind)") +
#   facet_grid(cols = vars(factor(lineage, names(lineage_color))))
# dev.off()

# # pdf(sprintf("%s/03_XCI_escape_per_ind/03c_XCI_escape_per_celltype_vs_AGE_10_cellmin.pdf", FIGURE_DIR), width = 4, height = 4)
# # # ggplot(haplotype_count_perSample_celltype[N>10 & Nobs10>50,],aes(x=AGE,y=corrected_XCIskew,col=celltype))+geom_point(size=.3)+scale_color_manual(values=cell_color)+theme_plot(lpos='none')+geom_smooth(method='lm',col='black',stroke=.7)+ylab('XCI skew (squared deviation from balanced XCI, corrected for Ncells))')+facet_wrap(~celltype)
# # ggplot(haplotype_count_perSample_celltype[N>10 & nInd_with_over_10cells>20], aes(x = AGE, y = leakage_all, col = celltype)) +
# #   geom_point(size = .3) +
# #   scale_color_manual(values = cell_color) +
# #   theme_plot(lpos = "none") +
# #   geom_smooth(method = "lm", col = "black", stroke = .7) +
# #   ylab("percentage of reads from Xi") +
# #   facet_wrap(~celltype)
# # dev.off()

# pdf(sprintf("%s/03_XCI_escape_per_ind/03d_XCI_escape_per_IID_vs_AGE.pdf", FIGURE_DIR), width = 4, height = 4)
# ggplot(haplotype_count_perSample[N > 10, ], aes(x = AGE, y = leakage_all, col = factor(condition, names(cond_color)))) +
#   geom_point() +
#   theme_plot() +
#   scale_color_manual(values = cond_color) +
#   geom_smooth(method = "lm") +
#   ylab("percentage of reads from Xi")
# dev.off()


# p <- ggplot(haplotype_count_perSample, aes(x = factor(condition, names(cond_color)), y = leakage_all, fill = factor(condition, names(cond_color))))
# p <- p + geom_boxplot(notch = TRUE) + scale_fill_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90, lpos = "none") + xlab("condition") + ylab("Average percentage of XCI leakage (all genes)")
# pdf(sprintf("%s/03_XCI_escape_per_ind/03e_boxplot_Xleakage_all_per_Ind_condition.pdf", FIGURE_DIR), width = 1.5, height = 3)
# print(p)
# dev.off()
# haplotype_count_perSample[N > 10, wilcox.test(leakage_all[condition == "COV"], leakage_all[condition == "NS"])$p.value] # 0.1022932
# haplotype_count_perSample[N > 10, wilcox.test(leakage_all[condition == "IAV"], leakage_all[condition == "NS"])$p.value] # 0.09569467
# ## no diff in upaired test

# p <- ggplot(haplotype_count_perSample, aes(x = leakage_nonEsc, y = leakage_Esc, col = condition))
# p <- p + geom_abline(slope = 1, yintercept = 0, type = 2) + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + geom_smooth(method = "lm") + ylab("Pct leakage from inactiveX (scLinaX Calls -  known escape)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") + xlim(c(0, 1)) + ylim(c(0, 1))
# pdf(sprintf("%s/03_XCI_escape_per_ind/03f_Xleakage_per_Ind_escape_vs_nonescape.pdf", FIGURE_DIR), width = 6, height = 3.5)
# print(p)
# dev.off()


# perCond_leakage <- melt(haplotype_count_perSample_wide, id.vars = c("IID", "leakage_all_NS"), measure.vars = c("leakage_all_IAV", "leakage_all_COV"))
# perCond_leakage[, condition := gsub("leakage_all_", "", variable)]
# p <- ggplot(perCond_leakage, aes(x = leakage_all_NS, y = value, col = condition)) +
#   geom_abline(intercept = 0, slope = 1, linetype = 2)
# p <- p + rasterize(geom_point(alpha = 0.5, size = 0.5), dpi = 400) + scale_color_manual(values = cond_color[-1]) + facet_grid(col = vars(factor(condition, names(cond_color)[-1])))
# p <- p + geom_smooth(method = deming, linewidth = .5) + xlab("Pct leakage from inactiveX (NS)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + ylab("Pct leakage from inactiveX\n(stimulated)") + xlim(c(0, .5)) + ylim(c(0, .5))

# pdf(sprintf("%s/03_XCI_escape_per_ind/03g_Xleakage_per_Ind_NS_vs_STIM.pdf", FIGURE_DIR), width = 2.6, height = 2)
# print(p)
# dev.off()

# perCond_leakage[, .(median_delta = median(value - leakage_all_NS, na.rm = T), P_wilcox = wilcox.test(value - leakage_all_NS)$p.value), by = condition]
# #    condition mediant_delta     P_wilcox
# #       <char>         <num>        <num>
# # 1:       IAV  -0.013269759 9.930091e-05
# # 2:       COV  -0.007199486 9.323588e-03

# p <- ggplot(haplotype_count_perSample_wide, aes(x = leakage_all_IAV, y = leakage_all_COV)) +
#   geom_abline(yintercept = 0, slope = 1, type = 2)
# p <- p + rasterize(geom_point(alpha = 0.5, size = 0.5), dpi = 400)
# p <- p + geom_smooth(method = deming, linewidth = .5) + xlab("Pct leakage from inactiveX (IAV)")
# p <- p + theme_plot() + ylab("Pct leakage from inactiveX (COV)") + xlim(c(0, .5)) + ylim(c(0, .5))
# pdf(sprintf("%s/03_XCI_escape_per_ind/03h_Xleakage_per_Ind_IAV_vs_COV.pdf", FIGURE_DIR), width = 2, height = 2)
# print(p)
# dev.off()





##########################################################
######################## per gene Escape     #############
##########################################################



######################### test if inactivation variaes with condition #######################################

test_diff_inactivation_COV <- function(DT, pseudo_count = 0) {
  # H0: the gene inactivation status is similar between NS and COV
  # H1: the gene inactivation status differs between NS and COV
  Fis.res <- try(DT[, unlist(fisher.test(matrix(c(total_gene_NS - Xi_count_gene_NS + pseudo_count, Xi_count_gene_NS + pseudo_count, total_gene_COV - Xi_count_gene_COV + pseudo_count, Xi_count_gene_COV + pseudo_count), 2))[c("estimate", "p.value", "conf.int")])])
  if (any(grepl("rror", class(Fis.res)))) {
    data.table(var = c("OR_COV", "p_COV", "ORlo_COV", "ORhi_COV"), value = rep(-999, 4))
  } else {
    data.table(var = c("OR_COV", "p_COV", "ORlo_COV", "ORhi_COV"), value = Fis.res)
  }
  ### test function
  # escape_per_celltype[Gene=='SPRY3' & celltype=='T.CD4.N',test_diff_inactivation_COV(.SD)]
}

test_diff_inactivation_IAV <- function(DT, pseudo_count = 0) {
  # H0: the gene inactivation status is similar between NS and IAV
  # H1: the gene nactivation status differs between NS and IAV
  Fis.res <- try(DT[, unlist(fisher.test(matrix(c(total_gene_NS - Xi_count_gene_NS + pseudo_count, Xi_count_gene_NS + pseudo_count, total_gene_IAV - Xi_count_gene_IAV + pseudo_count, Xi_count_gene_IAV + pseudo_count), 2))[c("estimate", "p.value", "conf.int")])])
  if (any(grepl("rror", class(Fis.res)))) {
    data.table(var = c("OR_IAV", "p_IAV", "ORlo_IAV", "ORhi_IAV"), value = rep(-999, 4))
  } else {
    data.table(var = c("OR_IAV", "p_IAV", "ORlo_IAV", "ORhi_IAV"), value = Fis.res)
  }
  ### test function
  # escape_per_celltype[Gene=='SPRY3' & celltype=='T.CD4.N',test_diff_inactivation_IAV(.SD)]
}

# run from escape_per_lineage_IID_cond

test_diff_inactivation_STIM_beta_binomial <- function(df) {
	DT <- df[1:.N]
  DT[, Xa_count_gene := total_gene - Xi_count_gene]
  DT[, obs := factor(1:.N)]
  # H0: the gene inactivation status is similar between NS and COV
  # H1: the gene inactivation status differs between NS and COV
  library(lme4)
  model <- glmer(
    cbind(Xi_count_gene, Xa_count_gene) ~ I(condition != "NS") + (1 | IID) + (1 | obs),
    family = binomial,
    data = DT
  )
  summary(model)$coeff[2, 4]
}

# df <- data.table(
#   IID    = rep(c("S1", "S2", "S3", "S4"), each = 2),
#   condition = rep(c("NS", "STIM"), times = 4),
#   Xi        = c(10, 150,  8, 110,  9, 130,  7, 105), # Inactive counts
#   Xa        = c(900, 850, 920, 890, 910, 870, 930, 895),  # Active counts
#   obs=1:8
# )
# df[,Ratio:=Xi/(Xi+Xa)]



DT <- escape_per_lineage_IID_cond[Gene == "XIAP" & lineage=='CD4 cells', ]
P_bb_COV <- escape_per_lineage_IID_cond[Nind_allCOND>3,.(P_bb_COV=as.numeric(try(test_diff_inactivation_STIM_beta_binomial(.SD[condition!='IAV',])))),by=.(Gene,lineage)]
P_bb_IAV <- escape_per_lineage_IID_cond[Nind_allCOND>3,.(P_bb_IAV=as.numeric(try(test_diff_inactivation_STIM_beta_binomial(.SD[condition!='COV',])))),by=.(Gene,lineage)]
P_bb_IAV[,FDR_IAV:=p.adjust(P_bb_IAV,'BH')]
P_bb_COV[,FDR_COV:=p.adjust(P_bb_COV,'BH')]

###########################################################################################
###########################################################################################
################### APPLICATION 1: per celltype estimates of XCI escape ###################
###########################################################################################
###########################################################################################

# escape_per_celltype <- raw_exp_result[!cell_barcode %chin% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, celltype = celltype, condition)]
# escape_per_celltype[, total_X_inactive := sum(total_gene[Gene_class == "nonPAR_inactive"], na.rm = T), by = .(celltype, condition)]
# escape_per_celltype[, total_Xi_inactive := sum(Xi_count_gene[Gene_class == "nonPAR_inactive"], na.rm = T), by = .(celltype, condition)]

# is_escape_celltype <- escape_per_celltype[total_gene > 0, quantify_escape(.SD), by = .(Gene, celltype, condition)]
# is_escape_celltype[value == -999, value := NA]
# is_escape_celltype <- dcast(is_escape_celltype, Gene + celltype + condition ~ var)
# escape_per_celltype <- merge(escape_per_celltype, is_escape_celltype, by = c("Gene", "celltype", "condition"))

# escape_per_celltype[, p_escape := test_escape(.SD), by = .(Gene, celltype, condition)]
# escape_per_celltype[p_escape == -999, p_escape := NA]
# escape_per_celltype[, FDR_escape := p.adjust(p_escape, "BH")]

# escape_per_celltype[, p_inactive := test_inactivation(.SD), by = .(Gene, celltype, condition)]
# escape_per_celltype[p_inactive == -999, p_inactive := NA]
# escape_per_celltype[, FDR_inactive := p.adjust(p_inactive, "BH")]

# escape_per_celltype_wide <- dcast(escape_per_celltype, Gene + celltype ~ condition, value.var = c("Xi_count_gene", "total_gene"), fill = 0)

# does_COV_modify_escape_celltype <- escape_per_celltype_wide[, test_diff_inactivation_COV(.SD), by = .(Gene, celltype)]
# does_COV_modify_escape_celltype[value == -999, value := NA]
# does_COV_modify_escape_celltype <- dcast(does_COV_modify_escape_celltype, Gene + celltype ~ var)
# does_COV_modify_escape_celltype[, FDR_diff_COV := p.adjust(p_COV, "BH")]
# does_COV_modify_escape_celltype[,condition:='COV']

# does_IAV_modify_escape_celltype <- escape_per_celltype_wide[, test_diff_inactivation_IAV(.SD), by = .(Gene, celltype)]
# does_IAV_modify_escape_celltype[value == -999, value := NA]
# does_IAV_modify_escape_celltype <- dcast(does_IAV_modify_escape_celltype, Gene + celltype ~ var)
# does_IAV_modify_escape_celltype[, FDR_diff_IAV := p.adjust(p_IAV, "BH")]
# does_IAV_modify_escape_celltype[,condition:='IAV']

# colnames(does_IAV_modify_escape_celltype) <- gsub("_IAV", "", colnames(does_IAV_modify_escape_celltype))
# colnames(does_COV_modify_escape_celltype) <- gsub("_COV", "", colnames(does_COV_modify_escape_celltype))

# escape_per_celltype_NS <- escape_per_celltype[condition == "NS", -"condition"]
# w <- which(!colnames(escape_per_celltype_NS) %in% c("Gene", "Gene_class", "celltype"))
# colnames(escape_per_celltype_NS)[w] <- paste0(colnames(escape_per_celltype_NS)[w], "_NS")
# escape_per_celltype_NS <- merge(escape_per_celltype_NS, escape_per_celltype[condition != "NS", .(Gene, celltype, condition, total_gene_STIM = total_gene, escape_Pct_STIM = escape_Pct)], by = c("Gene", "celltype"))

# does_STIM_modify_escape_celltype <- rbind(does_IAV_modify_escape_celltype, does_COV_modify_escape_celltype)
# does_STIM_modify_escape_celltype <- merge(escape_per_celltype_NS, does_STIM_modify_escape_celltype, by = c("Gene", "celltype","condition"))


# # a=0.05
# # escape_per_celltype[total_gene>10,.(pi1_escape=1-mean(p_escape>a)/(1-a),pi1_inactive=1-mean(p_inactive>a)/(1-a)),.(by=Gene_class)]
# escape_per_celltype[total_gene > 10, .(Pct_escape = mean(FDR_escape < 0.05), Pct_inactivated = mean(FDR_inactive < .05)), by = Gene_class]
# # does_IAV_modify_escape_celltype[p_IAV<0.05,.(.N,median(OR_IAV)),keyby=celltype]
# escape_COV <- escape_per_celltype[total_gene > 30 & FDR_escape < 0.05 & condition != "NS", paste(Gene, celltype)]
# escape_IAV <- escape_per_celltype[total_gene > 30 & FDR_escape < 0.05 & condition != "NS", paste(Gene, celltype)]
# escape_NS_sugg <- escape_per_celltype[p_escape < 0.05 & condition == "NS", paste(Gene, celltype)]

# escape_COV_specific <- setdiff(escape_COV, escape_NS_sugg)
# escape_IAV_specific <- setdiff(escape_IAV, escape_NS_sugg)
# does_COV_modify_escape_celltype[paste(Gene, celltype) %in% escape_COV_specific & p_COV < .05, ]
# does_IAV_modify_escape_celltype[paste(Gene, celltype) %in% escape_IAV_specific & p_IAV < .05, ]

# escape_COV_enhanced <- does_COV_modify_escape_celltype[paste(Gene, celltype) %in% escape_COV & FDR_diff_COV < 0.05, paste(Gene, celltype)]
# escape_IAV_enhanced <- does_IAV_modify_escape_celltype[paste(Gene, celltype) %in% escape_IAV & FDR_diff_IAV < 0.05, paste(Gene, celltype)]

# # escape_per_celltype[Gene=='DDX3X' & celltype=='MONO.CD14']
# escape_per_celltype[paste(Gene, celltype) %in% escape_COV_enhanced, ]

# dir.create(sprintf('%s/05_per_celltype_gene_escape/',FIGURE_DIR))
# ###########################################################################################
# ###########################################################################################
# ####  APPLICATION 1: per lineage x cond x gene average of XCI escape  #####################
# ###########################################################################################
# ###########################################################################################

#######################################################################################################################################
################# averaging Ratios estimates per IID and using linear mixed model to test for condition effects ########################
#######################################################################################################################################

# avg_escape_per_lineage_cond <- escape_per_lineage_IID_cond[,.(Nind=.N,Ratio=mean(Ratio),
# 																			Pct_escape=1-mean(p_escape>.05)/.95,
# 																			Pct_inactive=1-mean(p_inactive>.05)/.95),by=.(Gene,lineage,condition)]
avg_escape_per_lineage_cond <- dcast(Table_S16, Gene + lineage + escape_status ~ factor(condition,names(cond_color)), value.var = c("Nind","total_gene", "escape_Pct"), fill = 0)
avg_escape_per_lineage_cond[Nind_NS>=3 & Nind_COV>=3 & Nind_IAV>=3,]
avg_escape_per_lineage_cond[Nind_NS>=3 & Nind_COV>=3 & Nind_IAV>=3,cor(escape_Pct_NS,escape_Pct_IAV,method='s')]
# [1] 0.9515765
avg_escape_per_lineage_cond[Nind_NS>=3 & Nind_COV>=3 & Nind_IAV>=3,cor(escape_Pct_NS,escape_Pct_COV,method='s')]
# [1] 0.9427617

avg_escape_per_lineage_cond=merge(avg_escape_per_lineage_cond,P_bb_COV,by=c('Gene','lineage'),all.x=TRUE)
avg_escape_per_lineage_cond=merge(avg_escape_per_lineage_cond,P_bb_IAV,by=c('Gene','lineage'),all.x=TRUE)
Table_S18=avg_escape_per_lineage_cond
fwrite(Table_S18,file=sprintf('%s/Tables/Table_S18_avg_escape_per_lineage_cond.tsv', FIGURE_DIR),sep='\t')

Table_S18[FDR_COV<.05| FDR_IAV<.05,]
# #        Gene       lineage escape_status Nind_NS Nind_COV Nind_IAV escape_Pct_NS escape_Pct_COV escape_Pct_IAV     P_bb_COV      FDR_COV     P_bb_IAV      FDR_IAV
# #      <char>        <char>        <char>   <int>    <int>    <int>         <num>          <num>          <num>        <num>        <num>        <num>        <num>
# #  1:  CSF2RA Myeloid cells           PAR     176      160      143   0.371214718    0.384629636    0.400382166 2.316000e-01 7.320451e-01 5.593714e-04 1.100097e-02
# #  2:     JPX Myeloid cells        escape       9       10        8   0.212338256    0.119355715    0.130055775 5.527403e-04 1.967755e-02 3.206830e-03 4.730074e-02
# #  3:   KDM6A     CD4 cells        escape      25       42       37   0.368032442    0.322603547    0.311385496 1.983052e-02 2.583463e-01 2.580258e-03 4.567056e-02
# #  4:   P2RY8     CD4 cells           PAR     179      139      124   0.335692426    0.350334762    0.368912696 3.683891e-02 3.451224e-01 5.775762e-06 2.044620e-04
# #  5:    PGK1     CD4 cells    non-escape      12       17       17   0.007570298    0.001314203    0.005913177 2.095135e-01 7.009080e-01 0.000000e+00 0.000000e+00
# #  6:    RBM3     CD4 cells    non-escape      41       54       51   0.009577343    0.004257320    0.005934489 1.448282e-03 4.296571e-02 5.715912e-02 3.783580e-01
# #  7: SEPTIN6     CD4 cells        escape     112       92       89   0.220998484    0.231609996    0.246046951 1.039545e-02 1.850999e-01 2.994442e-03 4.730074e-02
# #  8:  TMSB4X     CD8 cells    non-escape      27       23       25   0.007978322    0.013732486    0.015965129 1.333507e-04 7.912139e-03 8.713459e-05 2.203260e-03
# #  9:  TMSB4X      NK cells    non-escape      22       24       25   0.019325245    0.037921790    0.032564251 1.959919e-04 8.721640e-03 4.515837e-04 9.991288e-03
# # 10:   USP9X     CD4 cells        escape     103      115      108   0.178521327    0.130377749    0.128294522 1.049638e-19 9.341775e-18 3.540741e-18 2.089037e-16
# # 11:   USP9X     CD8 cells        escape      40       54       53   0.214667483    0.183931366    0.178419323 2.024501e-03 5.148018e-02 3.922269e-05 1.157069e-03
# # 12:    XIAP     CD4 cells    non-escape      78      112      113   0.015993937    0.007499745    0.006761544 0.000000e+00 0.000000e+00 1.115861e-07 4.937685e-06

# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# ### boxplot of escape per lineage/celltype and condition
# Fig_data <- Table_S16[mean_Nind>3,]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[escape_status!='PAR'], aes(x = factor(condition, names(cond_color)), y = 100 * escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.size = .3, outlier.colour = "lightgrey", linewidth = .3)
# p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") + scale_y_continuous(transform = "sqrt", breaks=c(1,4,10,20,30,40,50)) + facet_grid(cols = vars(factor(lineage, lineage_order)))
# p <- p + ylab("Percentage of RNA transcribed from Xi\n (per gene)")

# pdf(sprintf("%s/Figure3_panels/3x_Pct_Escape__all_Genes__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 3.4, height = 2.3) # 2.7, height = 2.5
# print(p)
# dev.off()

# ### boxplot of escape per lineage/celltype and condition
# Fig_data <- Table_S16
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data, aes(x = factor(condition, names(cond_color)), y = 100 * escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.size = .3, outlier.colour = "lightgrey", linewidth = .3)
# p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") + scale_y_continuous(transform = "sqrt", breaks=c(1,4,10,20,30,40,50)) + facet_grid(cols = vars(factor(lineage, lineage_order)), rows = vars(escape_status))
# p <- p + ylab("Percentage of RNA transcribed from Xi\n (per gene)")

# pdf(sprintf("%s/Figure3_panels/3x_Pct_Escape__all_Genes__NS_vs_STIM_boxplot_split.pdf", FIGURE_DIR), width = 2.7, height = 3)
# print(p)
# dev.off()

does_STIM_modify_escape=melt(Table_S18,id.vars=c('Gene','lineage','escape_status'))
 does_STIM_modify_escape[,stat:=gsub('(.*)_(NS|COV|IAV)','\\1',variable)]
 does_STIM_modify_escape[,condition:=gsub('(.*)_(NS|COV|IAV)','\\2',variable)]
 NS_escape <- dcast(does_STIM_modify_escape[condition=='NS',], Gene+lineage+escape_status~variable)
 STIM_escape <- dcast(does_STIM_modify_escape[condition!='NS',], Gene+lineage+escape_status+condition~paste0(stat,'_STIM'))
 does_STIM_modify_escape <- merge(NS_escape,STIM_escape,by=c('Gene','lineage','escape_status'))


### TODO: make comparison plot NS vs COV and NS vs IAV, with gene names
Fig_data <- does_STIM_modify_escape[Nind_NS>=3 & Nind_STIM >=3, ]
p <- ggplot(Fig_data, aes(x = escape_Pct_NS, y = escape_Pct_STIM, col = lineage, alpha = FDR_STIM < .05, size = FDR_STIM < .05)) +
  facet_grid(col = vars(condition))
p <- p + geom_abline(slope = 1, yintercept = 0, linetype = 2) + geom_point() + scale_alpha_manual(values = c("FALSE" = .3, "TRUE" = 1)) + scale_size_manual(values = c("FALSE" = .3, "TRUE" = 1))
p <- p + theme_plot(lpos = "right") + scale_color_manual(values = lineage_color)
p <- p + xlim(c(0, 0.5)) + xlab("Percentage of RNA transcribed from Xi (NS)")
p <- p + ylim(c(0, 0.5)) + ylab("Percentage of RNA transcribed from Xi\n(Stimulated)")
p <- p + geom_text_repel(data = Fig_data[FDR_STIM < 0.05 &(escape_Pct_NS>0.03 | escape_Pct_STIM>0.03), ], aes(label = Gene), col = "black", size = 2, max.overlaps = 20)
pdf(sprintf("%s/Figure3_panels/3H_Pct_Escape_Gene__NS_vs_STIM_scatter.pdf", FIGURE_DIR), width = 4.5, height = 2.25)
print(p)
dev.off()
fwrite(Fig_data, file=sprintf("%s/Figure3_panels/3H_Pct_Escape_Gene__NS_vs_STIM_scatter_sourcedata.tsv", FIGURE_DIR),sep='\t')

# dcast(Table_S16,Gene+lineage+escape_status~condition,value.var='escape_Pct')[, .(
# 	delta_Esc_COV=mean(COV-NS,na.rm=T),
# 	delta_Esc_IAV=mean(IAV-NS,na.rm=T),
#   P_wilcox_COV = wilcox.test(COV-NS)$p.value,
#   P_wilcox_IAV = wilcox.test(IAV-NS)$p.value
#  ),keyby = .(lineage,escape_status)]
### no significant differences between conditions with that method (too few genes)

# escape_per_lineage_IID <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, lineage, condition, IID)]
# escape_per_lineage_IID <- escape_per_lineage_IID[total_gene > 30, .(escape_gene_ratio = mean((Xi_count_gene / total_gene)[Gene_class == "nonPAR_escape"]), all_gene_ratio = mean(Xi_count_gene / total_gene)), by = .(lineage, condition, IID)]
# escape_per_lineage_IID <- merge(escape_per_lineage_IID, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")

# escape_per_lineage_IID_cond <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, lineage, condition, IID)]
# escape_per_lineage_IID_cond <- escape_per_lineage_IID_cond[total_gene > 30, .(escape_gene_ratio = mean((Xi_count_gene / total_gene)[Gene_class == "nonPAR_escape"]), all_gene_ratio = mean(Xi_count_gene / total_gene)), by = .(lineage, condition, IID)]
# escape_per_lineage_IID_cond <- merge(escape_per_lineage_IID_cond, unique(sc_meta[, .(IID = sample_id, AGE, GENDER)]), by = "IID")


#######################################################################################################################################
################# pooling cells irrespective of IID, and using fisher exact to assess effect of condition (not udsed in final) #############################
#######################################################################################################################################

escape_per_lineage <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa, .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, lineage, condition)]
escape_per_lineage[, total_X_inactive := sum(total_gene[Gene_class == "nonPAR_inactive"], na.rm = T), by = .(lineage, condition)]
escape_per_lineage[, total_Xi_inactive := sum(Xi_count_gene[Gene_class == "nonPAR_inactive"], na.rm = T), by = .(lineage, condition)]

escape_per_lineage[, mean_informative_XchrRead_gene := mean(total_gene), by = .(Gene, lineage)]

is_escape_lineage <- escape_per_lineage[total_gene > 0, quantify_escape(.SD), by = .(Gene, lineage, condition)]
is_escape_lineage[value == -999, value := NA]
is_escape_lineage <- dcast(is_escape_lineage, Gene + lineage + condition ~ var)
escape_per_lineage <- merge(escape_per_lineage, is_escape_lineage, by = c("Gene", "lineage", "condition"))

escape_per_lineage[, p_escape := test_escape(.SD), by = .(Gene, lineage, condition)]
escape_per_lineage[p_escape == -999, p_escape := NA]
escape_per_lineage[, FDR_escape := p.adjust(p_escape, "BH")]

escape_per_lineage[, p_inactive := test_inactivation(.SD), by = .(Gene, lineage, condition)]
escape_per_lineage[p_inactive == -999, p_inactive := NA]
escape_per_lineage[, FDR_inactive := p.adjust(p_inactive, "BH")]

escape_per_lineage_wide <- dcast(escape_per_lineage, Gene + lineage ~ condition, value.var = c("Xi_count_gene", "total_gene"), fill = 0)

does_COV_modify_escape_lineage <- escape_per_lineage_wide[, test_diff_inactivation_COV(.SD), by = .(Gene, lineage)]
does_COV_modify_escape_lineage[value == -999, value := NA]
does_COV_modify_escape_lineage <- dcast(does_COV_modify_escape_lineage, Gene + lineage ~ var)
does_COV_modify_escape_lineage[, FDR_diff_COV := p.adjust(p_COV, "BH")]
does_COV_modify_escape_lineage[, condition := "COV"]

does_IAV_modify_escape_lineage <- escape_per_lineage_wide[, test_diff_inactivation_IAV(.SD), by = .(Gene, lineage)]
does_IAV_modify_escape_lineage[value == -999, value := NA]
does_IAV_modify_escape_lineage <- dcast(does_IAV_modify_escape_lineage, Gene + lineage ~ var)
does_IAV_modify_escape_lineage[, FDR_diff_IAV := p.adjust(p_IAV, "BH")]
does_IAV_modify_escape_lineage[, condition := "IAV"]
colnames(does_IAV_modify_escape_lineage) <- gsub("_IAV", "", colnames(does_IAV_modify_escape_lineage))
colnames(does_COV_modify_escape_lineage) <- gsub("_COV", "", colnames(does_COV_modify_escape_lineage))

escape_per_lineage_NS <- escape_per_lineage[condition == "NS", -"condition"]
w <- which(!colnames(escape_per_lineage_NS) %in% c("Gene", "Gene_class", "lineage"))
colnames(escape_per_lineage_NS)[w] <- paste0(colnames(escape_per_lineage_NS)[w], "_NS")
escape_per_lineage_NS <- merge(escape_per_lineage_NS, escape_per_lineage[condition != "NS", .(Gene, lineage, condition, total_gene_STIM = total_gene, escape_Pct_STIM = escape_Pct)], by = c("Gene", "lineage"))

does_STIM_modify_escape_lineage <- rbind(does_IAV_modify_escape_lineage, does_COV_modify_escape_lineage)
does_STIM_modify_escape_lineage <- merge(escape_per_lineage_NS, does_STIM_modify_escape_lineage, by = c("Gene", "lineage", "condition"))

# a=0.05
# escape_per_lineage[total_gene>10,.(pi1_escape=1-mean(p_escape>a)/(1-a),pi1_inactive=1-mean(p_inactive>a)/(1-a)),.(by=Gene_class)]
escape_per_lineage[total_gene > 10, .(Pct_escape = mean(FDR_escape < 0.05), Pct_inactivated = mean(FDR_inactive < .05)), by = Gene_class]
# does_IAV_modify_escape_lineage[p_IAV<0.05,.(.N,median(OR_IAV)),keyby=lineage]
escape_COV <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition != "NS", paste(Gene, lineage)]
escape_IAV <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition != "NS", paste(Gene, lineage)]
escape_NS_sugg <- escape_per_lineage[p_escape < 0.05 & condition == "NS", paste(Gene, lineage)]
escape_genes_COV <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition == "COV", unique(Gene)]
escape_genes_IAV <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition == "IAV", unique(Gene)]
escape_genes_NS <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition == "NS", unique(Gene)]
escape_genes_any <- union(escape_genes_NS, escape_genes_COV) %>% union(., escape_genes_IAV)

escape_genes_COV <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition == "COV" & escape_Pct > .1, unique(Gene)]
escape_genes_IAV <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition == "IAV" & escape_Pct > .1, unique(Gene)]
escape_genes_NS <- escape_per_lineage[total_gene > 30 & FDR_escape < 0.05 & condition == "NS" & escape_Pct > .1, unique(Gene)]

escape_COV_specific <- setdiff(escape_COV, escape_NS_sugg)
escape_IAV_specific <- setdiff(escape_IAV, escape_NS_sugg)
does_COV_modify_escape_lineage[paste(Gene, lineage) %in% escape_COV_specific & p_COV < .05, ]
does_IAV_modify_escape_lineage[paste(Gene, lineage) %in% escape_IAV_specific & p_IAV < .05, ]

escape_COV_enhanced <- does_COV_modify_escape_lineage[paste(Gene, lineage) %in% escape_COV & FDR_diff_COV < 0.05, paste(Gene, lineage)]
escape_IAV_enhanced <- does_IAV_modify_escape_lineage[paste(Gene, lineage) %in% escape_IAV & FDR_diff_IAV < 0.05, paste(Gene, lineage)]

Gene_to_plot <- union(does_COV_modify_escape_lineage[paste(Gene, lineage) %in% escape_COV & FDR_diff_COV < 0.05, Gene], does_IAV_modify_escape_lineage[paste(Gene, lineage) %in% escape_IAV & FDR_diff_IAV < 0.05, Gene])
escape_per_lineage[Gene %in% Gene_to_plot, ]
escape_per_lineage[, any_escape := any(FDR_escape < .05 & total_gene > 30), by = Gene]
STIM_dependent_escape_genes <- does_STIM_modify_escape_lineage[FDR_diff < .05, unique(Gene)]




dir.create(sprintf("%s/06_per_lineage_gene_escape/", FIGURE_DIR))


###########################################################################################
###########################################################################################
####  APPLICATION 2: per lineage x IID x cond x gene estimates of XCI escape  #############
###########################################################################################
###########################################################################################


is_escape_lineage <- escape_per_lineage_IID_cond[total_gene > 0, quantify_escape(.SD), by = .(Gene, lineage, condition, IID)]
is_escape_lineage[value == -999, value := NA]
is_escape_lineage <- dcast(is_escape_lineage, Gene + lineage + condition + IID ~ var)
escape_per_lineage_IID_cond <- merge(escape_per_lineage_IID_cond, is_escape_lineage, by = c("Gene", "lineage", "condition", 'IID'))

escape_per_lineage_IID_cond[, p_escape := test_escape(.SD), by = .(Gene, lineage, condition, IID)]
escape_per_lineage_IID_cond[p_escape == -999, p_escape := NA]
escape_per_lineage_IID_cond[, FDR_escape := p.adjust(p_escape, "BH")]

escape_per_lineage_IID_cond[, p_inactive := test_inactivation(.SD), by = .(Gene, lineage, condition, IID)]
escape_per_lineage_IID_cond[p_inactive == -999, p_inactive := NA]
escape_per_lineage_IID_cond[, FDR_inactive := p.adjust(p_inactive, "BH")]

escape_per_lineage_IID_cond_wide <- dcast(escape_per_lineage_IID_cond, Gene + lineage + IID ~ condition, value.var = c("Xi_count_gene", "total_gene"), fill = 0)

does_COV_modify_escape_lineage_IID_cond <- escape_per_lineage_IID_cond_wide[, test_diff_inactivation_COV(.SD), by = .(Gene, lineage, IID)]
does_COV_modify_escape_lineage_IID_cond[value == -999, value := NA]
does_COV_modify_escape_lineage_IID_cond <- dcast(does_COV_modify_escape_lineage_IID_cond, Gene + lineage + IID ~ var)
does_COV_modify_escape_lineage_IID_cond[, FDR_diff_COV := p.adjust(p_COV, "BH")]
does_COV_modify_escape_lineage_IID_cond[, condition := "COV"]

does_IAV_modify_escape_lineage_IID_cond <- escape_per_lineage_IID_cond_wide[, test_diff_inactivation_IAV(.SD), by = .(Gene, lineage, IID)]
does_IAV_modify_escape_lineage_IID_cond[value == -999, value := NA]
does_IAV_modify_escape_lineage_IID_cond <- dcast(does_IAV_modify_escape_lineage_IID_cond, Gene + lineage + IID ~ var)
does_IAV_modify_escape_lineage_IID_cond[, FDR_diff_IAV := p.adjust(p_IAV, "BH")]
does_IAV_modify_escape_lineage_IID_cond[, condition := "IAV"]
colnames(does_IAV_modify_escape_lineage_IID_cond) <- gsub("_IAV", "", colnames(does_IAV_modify_escape_lineage_IID_cond))
colnames(does_COV_modify_escape_lineage_IID_cond) <- gsub("_COV", "", colnames(does_COV_modify_escape_lineage_IID_cond))

escape_per_lineage_IID_NS <- escape_per_lineage_IID_cond[condition == "NS", -"condition"]
w <- which(!colnames(escape_per_lineage_IID_NS) %in% c("Gene", "Gene_class", "lineage",'IID'))
colnames(escape_per_lineage_IID_NS)[w] <- paste0(colnames(escape_per_lineage_IID_NS)[w], "_NS")
escape_per_lineage_IID_NS <- merge(escape_per_lineage_IID_NS, escape_per_lineage_IID_cond[condition != "NS", .(Gene, lineage, condition, IID, total_gene_STIM = total_gene, escape_Pct_STIM = escape_Pct)], by = c("Gene", "lineage",'IID'))

does_STIM_modify_escape_lineage_IID_cond <- rbind(does_IAV_modify_escape_lineage_IID_cond, does_COV_modify_escape_lineage_IID_cond)
does_STIM_modify_escape_lineage_IID_cond <- merge(escape_per_lineage_IID_NS, does_STIM_modify_escape_lineage_IID_cond, by = c("Gene", "lineage", "condition","IID"))

Table_S19 <- does_STIM_modify_escape_lineage_IID_cond[total_gene_NS>100 & total_gene_STIM>100,]
Table_S19[,FDR_diff:=p.adjust(p,'BH')]
fwrite(Table_S19,file=sprintf('%s/Tables/Table_S19_STIM_effect_per_IID_lineage_condition_Over100reads_per_condition.tsv', FIGURE_DIR),sep='\t')

Target_gene <- c("TASL","IL3RA")
Target_gene_and_IID <- Table_S19[FDR_diff_per_lineage<0.05,][order(Gene,FDR_diff_per_lineage),head(.SD,1),by=(Gene)][,.(Gene,IID,total_gene_NS,lineage)]
matched_gene <- Table_S19[!IID%in%Target_gene_and_IID[,IID],]
matched_gene <- merge(matched_gene,Target_gene_and_IID,by=c('Gene','lineage'),suffix=c('','.target'))
matched_gene <- matched_gene[order(Gene,abs(total_gene_NS.target-total_gene_NS)),head(.SD,1),by=.(Gene,lineage)]

matched_gene[,.(Gene,lineage,IID,IID.target,total_gene_NS,total_gene_NS.target)]

# Target_gene <- c("TASL","IL3RA")
Fig_data <- escape_per_lineage_IID_cond[lineage %in% lineage_order[1:5] & paste(Gene,lineage,IID)%in%c(matched_gene[,paste(Gene,lineage,IID)],matched_gene[,paste(Gene,lineage,IID.target)]), ]
Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
Fig_data[, Ncond := length(unique(condition)), by = .(IID, lineage, Gene)]
Fig_data[, Nlineage := length(unique(lineage)), by = .(IID, Gene)]

#Fig_data <- Fig_data[Gene %in% Target_gene & Ncond==3, ]
#IID_order <- Fig_data[condition=='NS',mean(Ratio),by=.(IID)][order(V1),IID]
IID_order=c(matched_gene$IID,matched_gene$IID.target)
 p <- ggplot(Fig_data) #+ facet_grid(col=vars(lineage))
 p <- p + scale_color_manual(values = cond_color) + geom_hline(yintercept=50,col='lightgrey',linetype="dashed")
 p <- p + geom_pointrange(aes(x = factor(IID,IID_order), y = escape_Pct*100, ymin = escape_lo*100, ymax = escape_high*100, col = factor(condition, names(cond_color))), position=position_dodge(width=.7), size = .05)
 p <- p + theme_plot(rotate.x=90) + facet_grid(cols = vars(paste(Gene,gsub('Myeloid cells','Myeloids',lineage),sep='\n')),scales = "free", space = "free") + ylab('Percentage of RNA\ntranscribed from Xi')+ xlab('donor ID')
 p <- p + scale_y_continuous(transform='sqrt',breaks=c(0,1,4,10,20,30,40,50))
 pdf(sprintf("%s/Figure3_panels/3I_Pct_Escape_Gene__vs_IID_all.pdf", FIGURE_DIR), width = 3, height = 2.7)
 print(p)
 dev.off()

fwrite(Fig_data,file=sprintf("%s/Figure3_panels/3I_Pct_Escape_Gene__vs_IID_all_sourcedata.tsv", FIGURE_DIR),sep='\t')


### specific examples
Target_gene <- "TASL"
# Target_gene <- "DDX3X"
# Target_gene <- "USP9X"
# Target_gene <- "KDM6A"
# Target_gene <- "JPX"

lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
Fig_data <- escape_per_lineage_IID_cond[lineage %in% lineage_order[1:5] & Gene==Target_gene & total_gene>30, ]
Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
Fig_data[, Ncond := length(unique(condition)), by = .(IID, lineage)]
Fig_data <- Fig_data[Gene == Target_gene & lineage=='Myeloid cells' & Ncond==3, ][order(condition,Ratio)]
IID_order=Fig_data[condition=='NS',gsub('LabExMI-','',IID)]

 p <- ggplot(Fig_data[Gene == Target_gene & lineage=='Myeloid cells' & Ncond==3, ][order(condition,Ratio)]) #+ facet_grid(col=vars(lineage))
 p <- p + scale_color_manual(values = cond_color) + geom_hline(yintercept=50,col='lightgrey',linetype="dashed")
 p <- p + geom_pointrange(aes(x = factor(gsub('LabExMI-','',IID),IID_order), y = escape_Pct*100, ymin = escape_lo*100, ymax = escape_high*100, col = factor(condition, names(cond_color))), position=position_dodge(width=.7), size = .05)
 p <- p + theme_plot(rotate.x=90) + facet_grid(cols = vars(paste(Target_gene,lineage,sep=' - '))) + ylab('Percentage of reads from Xi')+ xlab('donor ID')
 p <- p + theme(axis.text.y = element_text(angle = 90, hjust = .5, vjust = 1))
 pdf(sprintf("%s/FigureS14_panels/S14E_Pct_Escape_Gene__vs_IID__%s.pdf", FIGURE_DIR, Target_gene), width = 3.4, height = 2.7)
 print(p)
 dev.off()
fwrite(Fig_data,file=sprintf("%s/FigureS14_panels/S14E_Pct_Escape_Gene_vs_IID__%s__sourcedata.tsv", FIGURE_DIR,Target_gene),sep='\t')

### careful this depends on FigData and the target gene considered
Fig_data[total_gene_mean > 50, .(
  P_wilcox_COV = wilcox.test(escape_Pct[condition == "NS"] - escape_Pct[condition == "COV"])$p.value,
  P_wilcox_IAV = wilcox.test(escape_Pct[condition == "NS"] - escape_Pct[condition == "IAV"])$p.value
),
keyby = lineage
]

# p <- ggplot(Fig_data[Gene == Target_gene, ]) #+ facet_grid(col=vars(lineage))
# p <- p + geom_pointrange(aes(x = log10(total_gene), y = escape_Pct, ymin = escape_lo, ymax = escape_high, col = factor(condition, names(cond_color))), size = .2)
# p <- p + scale_color_manual(values = cond_color)
# p <- p + theme_plot() + facet_grid(cols = vars(factor(lineage, lineage_order)))
# pdf(sprintf("%s/Figure3_panels/3G_Pct_Escape_Gene__vs_expr__%s.pdf", FIGURE_DIR, Target_gene), width = 4, height = 2)
# print(p)
# dev.off()

Target_gene <- "TMSB4X"
Fig_data <- escape_per_lineage_IID_cond[lineage %in% lineage_order[1:5] & Gene==Target_gene & total_gene>30, ]
Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
Fig_data[, Ncond := length(unique(condition)), by = .(IID, lineage)]
Fig_data[, Nlineage := length(unique(lineage)), by = .(IID)]

Fig_data <- Fig_data[Gene == Target_gene & Ncond==3 & Nlineage>3, ]
IID_order=Fig_data[condition=='NS',mean(Ratio),by=.(IID)][order(V1),IID]
 p <- ggplot(Fig_data[Gene == Target_gene & Ncond==3, ][order(condition,Ratio)]) #+ facet_grid(col=vars(lineage))
 p <- p + scale_color_manual(values = cond_color) + geom_hline(yintercept=50,col='lightgrey',linetype="dashed")
 p <- p + geom_pointrange(aes(x = factor(IID,IID_order), y = escape_Pct*100, ymin = escape_lo*100, ymax = escape_high*100, col = factor(condition, names(cond_color))), position=position_dodge(width=.7), size = .05)
 p <- p + theme_plot(rotate.x=90) + facet_grid(cols = vars('Target_gene'),rows=vars(factor(lineage,lineage_order))) + ylab('Percentage of reads from Xi')+ xlab('donor ID')
 p <- p + scale_y_continuous(transform='sqrt',breaks=c(1,4,10,20,30,40,50))
 pdf(sprintf("%s/FigureS14_panels/S14x__Pct_Escape_Gene__vs_IID__%s.pdf", FIGURE_DIR, Target_gene), width = 3, height = 4.7)
 print(p)
 dev.off()
fwrite(Fig_data,file=sprintf("%s/FigureS14_panels/S14x__Pct_Escape_Gene__vs_IID__%s__sourcedata.tsv", FIGURE_DIR,Target_gene),sep='\t')


Target_gene <- "XIAP"
Fig_data <- escape_per_lineage_IID_cond[lineage %in% lineage_order[1:5] & Gene==Target_gene & total_gene>30, ]
Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
Fig_data[, Ncond := length(unique(condition)), by = .(IID, lineage)]
Fig_data[, Nlineage := length(unique(lineage)), by = .(IID)]

Fig_data <- Fig_data[Gene == Target_gene & Ncond==3 & Nlineage>3, ]
IID_order=Fig_data[condition=='NS',mean(Ratio),by=.(IID)][order(V1),IID]
 p <- ggplot(Fig_data[Gene == Target_gene & Ncond==3, ][order(condition,escape_Pct)]) #+ facet_grid(col=vars(lineage))
 p <- p + scale_color_manual(values = cond_color) + geom_hline(yintercept=50,col='lightgrey',linetype="dashed")
 p <- p + geom_pointrange(aes(x = factor(IID,IID_order), y = escape_Pct*100, ymin = escape_lo*100, ymax = escape_high*100, col = factor(condition, names(cond_color))), position=position_dodge(width=.7), size = .05)
 p <- p + theme_plot(rotate.x=90) + facet_grid(cols = vars('Target_gene'),rows=vars(factor(lineage,lineage_order))) + ylab('Percentage of reads from Xi')+ xlab('donor ID')
 p <- p + scale_y_continuous(transform='sqrt',breaks=c(1,4,10,20,30,40,50))
 pdf(sprintf("%s/Figure3_panels/S14x_Pct_Escape_Gene__vs_IID__%s.pdf", FIGURE_DIR, Target_gene), width = 3, height = 4.7)
 print(p)
 dev.off()
fwrite(Fig_data,file=sprintf("%s/FigureS14_panels/S14x__Pct_Escape_Gene__vs_IID__%s__sourcedata.tsv", FIGURE_DIR,Target_gene),sep='\t')

###################check case of TASL 

escape_per_lineage_IID_cond[Gene=='TASL' & total_gene>140 & condition=='NS',]
#   Gene       lineage condition         IID      Gene_class total_gene Xi_count_gene      Ratio   AGE GENDER total_X_inactive total_Xi_inactive escape_Pct escape_high  escape_lo     p_escape      FDR_escape   p_inactive FDR_inactive
# 1:   TASL Myeloid cells        NS LabExMI-223 nonPAR_variable        145             6 0.04137931    42 female             5704              1115 0.04137931  0.08788769 0.01533456 1.000000e+00	 1.000000e+00 2.722047e-34 2.076047e-33
# 2:   TASL Myeloid cells        NS LabExMI-885 nonPAR_variable        163            49 0.30061350    74 female             8547              1278 0.30061350  0.37725630 0.23138319 7.453494e-07	 5.390805e-06 1.902654e-07 2.925562e-07

escape_per_lineage_IID_cond[Gene=='TASL' & IID %in% c('LabExMI-223','LabExMI-885'),]
#      Gene       lineage condition         IID      Gene_class total_gene Xi_count_gene      Ratio   AGE GENDER total_X_inactive total_Xi_inactive escape_Pct escape_high  escape_lo     p_escape   FDR_escape   p_inactive FDR_inactive
# 1:   TASL Myeloid cells       COV LabExMI-223 nonPAR_variable        201            57 0.28358209    42 female             5165               765 0.28358209  0.35127196 0.22239955 6.119272e-07 4.492360e-06 3.578647e-10 6.184680e-10
# 2:   TASL Myeloid cells       COV LabExMI-885 nonPAR_variable        242            58 0.23966942    74 female             3934               642 0.23966942  0.29852819 0.18730844 1.392366e-03 5.782376e-03 9.293495e-17 2.933247e-16
# 3:   TASL Myeloid cells       IAV LabExMI-223 nonPAR_variable        589           127 0.21561969    42 female             6978               959 0.21561969  0.25106648 0.18305404 1.548109e-07 1.240487e-06 6.076411e-46 6.574614e-45
# 4:   TASL Myeloid cells       IAV LabExMI-885 nonPAR_variable        446           101 0.22645740    74 female             7290              1185 0.22645740  0.26816928 0.18841749 2.826087e-04 1.320356e-03 1.455569e-32 1.035458e-31
# 5:   TASL Myeloid cells        NS LabExMI-223 nonPAR_variable        145             6 0.04137931    42 female             5704              1115 0.04137931  0.08788769 0.01533456 1.000000e+00 1.000000e+00 2.722047e-34 2.076047e-33
# 6:   TASL Myeloid cells        NS LabExMI-885 nonPAR_variable        163            49 0.30061350    74 female             8547              1278 0.30061350  0.37725630 0.23138319 7.453494e-07 5.390805e-06 1.902654e-07 2.925562e-07

TASL_explo <- raw_exp_result[!cell_barcode %in% cells_with_Xi_more_expressed_than_Xa & Gene=='TASL' & lineage=='Myeloid cells' & IID%in%c('LabExMI-223','LabExMI-885'), .(total_gene = sum(Xi_count + Xa_count, na.rm = T), Xi_count_gene = sum(Xi_count, na.rm = T)), by = .(Gene, Gene_class, condition, IID, SNP_ID)]
TASL_explo[SNP_ID=='X:30559107:C:T',][order(-condition,IID)]
#      Gene      Gene_class condition         IID         SNP_ID total_gene Xi_count_gene
# 1:   TASL nonPAR_variable        NS LabExMI-223 X:30559107:C:T         37             1
# 2:   TASL nonPAR_variable        NS LabExMI-885 X:30559107:C:T         35             9
# 3:   TASL nonPAR_variable       IAV LabExMI-223 X:30559107:C:T        121            27
# 4:   TASL nonPAR_variable       IAV LabExMI-885 X:30559107:C:T        122            29
# 5:   TASL nonPAR_variable       COV LabExMI-223 X:30559107:C:T         39            11
# 6:   TASL nonPAR_variable       COV LabExMI-885 X:30559107:C:T         65            16

TASL_explo[SNP_ID=='X:30559068:G:C',][order(-condition,IID)]
#      Gene      Gene_class condition         IID         SNP_ID total_gene Xi_count_gene
# 1:   TASL nonPAR_variable        NS LabExMI-223 X:30559068:G:C         29             1
# 2:   TASL nonPAR_variable        NS LabExMI-885 X:30559068:G:C         39             7
# 3:   TASL nonPAR_variable       IAV LabExMI-223 X:30559068:G:C        133            24
# 4:   TASL nonPAR_variable       IAV LabExMI-885 X:30559068:G:C        131            33
# 5:   TASL nonPAR_variable       COV LabExMI-223 X:30559068:G:C         37            11
# 6:   TASL nonPAR_variable       COV LabExMI-885 X:30559068:G:C         77            20





Target_gene <- "JPX"

Fig_data <- escape_per_lineage_IID_cond[lineage %in% lineage_order[1:5] & Gene==Target_gene & total_gene>30, ]
Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
Fig_data[, Ncond := length(unique(condition)), by = .(IID, lineage)]
Fig_data[, Nlineage := length(unique(lineage)), by = .(IID)]

  Fig_data <- Fig_data[Gene == Target_gene & Ncond==3 & lineage=='Myeloid cells', ]
  p <- ggplot() #+ facet_grid(col=vars(lineage))
  lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
  # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
  # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
  p <- p + geom_boxplot(data = Fig_data, aes(x = factor(condition, names(cond_color)), y = Ratio*100, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
  p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
  p <- p + xlab("lineage") #+ guides(fill='none')
  p <- p + ylim(c(0, 0.5)*100) + ylab("Percentage of JPX RNA transcribed from Xi")
  pdf(sprintf("%s/FigureS14_panels/S14x_Pct_Escape_Gene__condition__%s.pdf", FIGURE_DIR, Target_gene), width = 1.5, height = 2.5)
  print(p)
  dev.off()
fwrite(Fig_data,file=sprintf("%s/FigureS14_panels/S14x_Pct_Escape_Gene__condition__%s__source_data.tsv", FIGURE_DIR, Target_gene),sep='\t')

# Fig_data[total_gene_mean > 50, .(
#   delta_Esc_COV = mean(escape_Pct[condition == "COV"] - escape_Pct[condition == "NS"]),
#   delta_Esc_IAV = mean(escape_Pct[condition == "IAV"] - escape_Pct[condition == "NS"]),
#   P_wilcox_COV = wilcox.test(escape_Pct[condition == "NS"] - escape_Pct[condition == "COV"])$p.value,
#   P_wilcox_IAV = wilcox.test(escape_Pct[condition == "NS"] - escape_Pct[condition == "IAV"])$p.value
# ),
# keyby = .(lineage, Gene_class)
# ]



# ### boxplot of escape per lineage/celltype and condition
# Fig_data <- escape_per_lineage[lineage != "other" & lineage != "Progenitor cells", ]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[mean_informative_XchrRead_gene > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# p <- p + ylim(c(0, 0.5)) + ylab("Fraction of RNA transcribed from Xi\n (per gene)")


# pdf(sprintf("%s/06_per_lineage_gene_escape/06a_Pct_Escape__all_Genes__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()



# dcast(Fig_data, Gene + lineage + meanRatio ~ condition, value.var = "escape_Pct")[, .(
#   delta_Esc_COV = mean(COV - NS, na.rm = T),
#   delta_Esc_IAV = mean(IAV - NS, na.rm = T),
#   P_wilcox_COV = wilcox.test(COV - NS)$p.value,
#   P_wilcox_IAV = wilcox.test(IAV - NS)$p.value
# ), keyby = .(lineage, ifelse(meanRatio > .1, "escape", "inactive"))]
# #           lineage   ifelse delta_Esc_COV delta_Esc_IAV P_wilcox_COV P_wilcox_IAV
# #            <char>   <char>         <num>         <num>        <num>        <num>
# #  1:       B cells   escape  0.0165880281  1.671418e-02 5.604788e-02 0.1106480556
# #  2:       B cells inactive -0.0013130337 -1.704332e-04 8.380291e-01 0.9611168638
# #  3:     CD4 cells   escape -0.0044406261  1.965093e-02 7.277992e-01 0.3501658424
# #  4:     CD4 cells inactive  0.0006684745 -9.470041e-04 5.849245e-01 0.3824701719
# #  5:     CD8 cells   escape -0.0151700567 -7.133501e-03 3.308264e-01 0.7541953268
# #  6:     CD8 cells inactive  0.0005687868 -9.896565e-05 5.028021e-01 0.3984969290
# #  7: Myeloid cells   escape -0.0034853276  1.423464e-03 6.986183e-01 1.0000000000
# #  8: Myeloid cells inactive  0.0091137725  7.949725e-03 1.216858e-05 0.0001415577
# #  9:      NK cells   escape  0.0101331024  1.575562e-02 2.899208e-01 0.2810646947
# # 10:      NK cells inactive -0.0021495835  9.551232e-04 3.710085e-01 0.3429305053

# dcast(Fig_data, Gene + lineage + meanRatio ~ condition, value.var = "escape_Pct")[, .(
#   delta_Esc_COV = mean(COV - NS, na.rm = T),
#   delta_Esc_IAV = mean(IAV - NS, na.rm = T),
#   P_wilcox_COV = wilcox.test(COV - NS)$p.value,
#   P_wilcox_IAV = wilcox.test(IAV - NS)$p.value
# ), keyby = .(lineage)]

# #          lineage delta_Esc_COV delta_Esc_IAV P_wilcox_COV P_wilcox_IAV
# #           <char>         <num>         <num>        <num>        <num>
# # 1:       B cells  1.624576e-03   0.002600376 0.3517394005 0.3095213323
# # 2:     CD4 cells -5.873324e-05   0.001984818 0.8396474211 0.8142776244
# # 3:     CD8 cells -1.985324e-03  -0.001240535 0.8132655541 0.4002058480
# # 4: Myeloid cells  7.023092e-03   0.006866765 0.0004145494 0.0009218091
# # 5:      NK cells  1.721437e-04   0.003752777 0.9513658140 0.1781288759


# Fig_data[,.(P_COV=wilcox.test(escape_Pct[condition=='COV'],escape_Pct[condition=='NS'])$p.value,
# 						P_IAV=wilcox.test(escape_Pct[condition=='IAV'],escape_Pct[condition=='NS'])$p.value
# ),keyby=.(lineage,meanRatio>.1)]

# Fig_data[,.(P_COV=wilcox.test(escape_Pct[condition=='COV'],escape_Pct[condition=='NS'])$p.value,
# 						P_IAV=wilcox.test(escape_Pct[condition=='IAV'],escape_Pct[condition=='NS'])$p.value
# ),keyby=.(lineage)]


# Fig_data <- escape_per_lineage[lineage != "other" & lineage!='Progenitor cells' & any_escape, ]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[mean_informative_XchrRead_gene > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# p <- p + ylim(c(0, 0.5)) + ylab("Fraction of RNA transcribed from inactive X\n (per gene)")

# pdf(sprintf("%s/06_per_lineage_gene_escape/06b_Pct_Escape__any_escape_Genes__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()

# ### boxplot of escape per lineage/celltype and condition
# Fig_data <- escape_per_lineage[lineage != "other" & lineage!='Progenitor cells' & Gene_class=='nonPAR_escape', ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# #p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylim(c(0, 0.5)) + ylab("Fraction of RNA transcribed from inactive X\n (per gene)")
# pdf(sprintf("%s/06_per_lineage_gene_escape/06b_Pct_Escape__known_escape_Genes__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()

# ### boxplot of escape per lineage/celltype and condition
# ymax <- 0.06
# Fig_data <- escape_per_lineage[lineage != "other" & lineage != "Progenitor cells" & Gene_class == "nonPAR_inactive", ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.shape = NA, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# # p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") + ylim(c(0, ymax))
# pdf(sprintf("%s/06_per_lineage_gene_escape/06c_Pct_Escape__inactive_Genes__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()


# ### boxplot of escape per lineage/celltype and condition
# ymax=0.05
# Fig_data <- escape_per_lineage[ Gene_class=='nonPAR_inactive' & condition=='NS', ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none",rotate.x=90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# #p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") + coord_cartesian(ylim=c(0,ymax))
# pdf(sprintf("%s/06_per_lineage_gene_escape/06d_Pct_Escape__inactive_Genes__by_lineage_NS_boxplot.pdf", FIGURE_DIR), width =  1.8, height = 2.5)
# print(p)
# dev.off()



# ### boxplot of escape per lineage/celltype and condition
# ymax=.5
# Fig_data <- escape_per_lineage[Gene_class=='nonPAR_escape' & condition=='NS', ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none",rotate.x=90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# #p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") + coord_cartesian(ylim=c(0,ymax))
# pdf(sprintf("%s/06_per_lineage_gene_escape/06d2_Pct_Escape__known_escape_Genes__by_lineage_NS_boxplot.pdf", FIGURE_DIR), width =  1.8, height = 2.5)
# print(p)
# # dev.off()

# escape_genes <- escape_per_lineage[condition == "NS" & total_gene > 30 & FDR_escape < .05, unique(Gene)]

# Fig_data <- escape_per_lineage[condition == "NS" & lineage != "other", ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = log10(1 + 100 * escape_Pct), fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# # p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") #+ coord_cartesian(ylim=c(0,ymax))
# pdf(sprintf("%s/06_per_lineage_gene_escape/06d3_Pct_Escape__all_Genes__by_lineage_NS_boxplot.pdf", FIGURE_DIR), width = 1.8, height = 2.5)
# print(p)
# dev.off()


# Fig_data <- escape_per_lineage[condition == "NS" & lineage != "other", ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_violin(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), scale = "width")
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct), notch = FALSE, width = .2, outlier.colour = "lightgrey", fill = "darkgrey", outlier.size = .05)
# p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# # p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") + coord_cartesian(ylim = c(0, ymax))
# pdf(sprintf("%s/06_per_lineage_gene_escape/06d4_Pct_Escape__all_Genes__by_lineage_NS_violin.pdf", FIGURE_DIR), width = 1.8, height = 2.5)
# print(p)
# dev.off()

# MONO_gene <- escape_per_lineage[condition == "NS" & lineage == "Myeloid cells" & mean_informative_XchrRead_gene > 50, unique(Gene)]
# CD4_gene <- escape_per_lineage[condition == "NS" & lineage == "CD4 cells" & mean_informative_XchrRead_gene > 50, unique(Gene)]
# Fig_data <- escape_per_lineage[Gene %in% intersect(MONO_gene, CD4_gene) & condition == "NS", ]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = log10(1 + 100 * escape_Pct), fill = factor(lineage, lineage_order)), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none", rotate.x = 90) + scale_fill_manual(values = lineage_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# # p <- p + facet_grid(Gene_class~1, scales='free_y')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)") #+ coord_cartesian(ylim=c(0,ymax))
# pdf(sprintf("%s/06_per_lineage_gene_escape/06d5_Pct_Escape__shared_Genes__by_lineage_NS_boxplot.pdf", FIGURE_DIR), width = 1.8, height = 2.5)
# print(p)
# dev.off()




# MONO_gene <- escape_per_lineage[lineage == "Myeloid cells" & mean_informative_XchrRead_gene > 50, unique(Gene)]
# CD4_gene <- escape_per_lineage[lineage == "CD4 cells" & mean_informative_XchrRead_gene > 50, unique(Gene)]


# ### boxplot of escape per lineage/celltype and condition
# Fig_data <- escape_per_lineage[(lineage == "Myeloid cells" | lineage == "CD4 cells") & Gene %in% intersect(MONO_gene, CD4_gene) & Gene_class != "nonPAR_escape", ]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[mean_informative_XchrRead_gene > 50, ], aes(x = factor(lineage, lineage_order), y = log(1 + 100 * escape_Pct), fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# p <- p + ylab("Fraction of RNA transcribed from inactive X\n (per gene)")

# pdf(sprintf("%s/06_per_lineage_gene_escape/06a2_Pct_Escape__all_Genes__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()

# FigData <- escape_per_lineage[!grepl('XIST',Gene),.(total_gene=mean(total_gene),escape_Pct=median(escape_Pct)),by=.(Gene,Gene_class,condition)]
# FigData[,mean_informative_XchrRead_gene:=mean(total_gene),by=.(Gene,Gene_class)]

# p <- ggplot()
# p <- p + geom_boxplot(data = FigData[mean_informative_XchrRead_gene > 50 & condition=='NS', ], aes(x = factor(Xchr_mapping[Gene_class], Xchr_mapping), y = 100*escape_Pct, fill = Xchr_mapping[Gene_class]), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none",rotate.x=90) + scale_fill_manual(values = Xchr_colors)
# p <- p + xlab("") + ylim(c(0,50)) #+ guides(fill='none')
# p <- p + ylab("Fraction of RNA\ntranscribed from Xi\n(per gene)")

# pdf(sprintf("%s/06_per_lineage_gene_escape/06f_Pct_Escape_by_class_NS.pdf", FIGURE_DIR), width = 1.5, height = 2)
# print(p)
# dev.off()

# p <- ggplot()
# p <- p + geom_boxplot(data = FigData[mean_informative_XchrRead_gene > 50 & condition!='NS', ], aes(x = factor(Xchr_mapping[Gene_class], Xchr_mapping), y = 100*escape_Pct, fill = Xchr_mapping[Gene_class]), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "none",rotate.x=90) + scale_fill_manual(values = Xchr_colors)
# p <- p + xlab("") + facet_grid(cols=vars(condition))
# p <- p + ylab("Fraction of RNA\ntranscribed from Xi\n (per gene)")

# pdf(sprintf("%s/06_per_lineage_gene_escape/06g_Pct_Escape_by_class_STIM.pdf", FIGURE_DIR), width = 2, height = 2)
# print(p)
# dev.off()


#ISG_scores <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/figures/age_sex_mainfig2/ISG_plots/all_celltypes_aggregated_ISG_lmm_corrected_scores.csv")
ISG_scores <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/figures/age_sex_mainfig2/ISG_plots/lineage_aggregated_ISG_lmm_corrected_scores.csv")
ISG_scores[, IID := gsub("(LabExMI-.*)_(NS|IAV|COV)_.*", "\\1", V1)]
ISG_scores[,lineage:=celltype_L1]

INF_scores <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/figures/age_sex_mainfig2/ISG_plots/lineage_aggregated_Inflammatory_lmm_corrected_scores.csv")
INF_scores[, IID := gsub("(LabExMI-.*)_(NS|IAV|COV)_.*", "\\1", V1)]
INF_scores[,lineage:=celltype_L1]

# df_aggregated_scores.to_csv("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/figures/age_sex_mainfig2/ISG_plots/lineage_aggregated_ISG_lmm_corrected_scores.csv")
 


# ISG_scores <- merge(ISG_scores, lineage_annot[, .(celltype_L2 = celltype, lineage = lineage_V2)], by = "celltype_L2")

Escape_per_IND_cond <- fread(sprintf("%s/EscapeRatio_aggregated_per_IND_lineage_cond.tsv", FIGURE_DIR))
Escape_per_IND_cond_withISG <- merge(Escape_per_IND_cond, ISG_scores[,-"AGE"], by = c("condition", "lineage", "IID"))
Escape_per_IND_cond_withINF <- merge(Escape_per_IND_cond, INF_scores[,-"AGE"], by = c("condition", "lineage", "IID"))

Escape_per_IND_cond_withISG[, ISG_inrt := inrt(ISG_score_corrected), by = .(lineage, condition,escape_status)]
Escape_per_IND_cond_withISG[, .(beta_escape = summary(lm(ISG_inrt ~ inrt_Ratio + AGE))$coef[2, 1], P = summary(lm(ISG_inrt ~ inrt_Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition,escape_status)][, FDR := p.adjust(P, "BH")][1:.N]
Escape_per_IND_cond_withINF[, INF_inrt := inrt(Inflammatroy_score_corrected), by = .(lineage, condition,escape_status)]
Escape_per_IND_cond_withINF[, .(beta_escape = summary(lm(INF_inrt ~ inrt_Ratio + AGE))$coef[2, 1], P = summary(lm(INF_inrt ~ inrt_Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition,escape_status)][, FDR := p.adjust(P, "BH")][1:.N]

Escape_per_IND <- fread(sprintf("%s/EscapeRatio_aggregated_per_IND_lineage.tsv", FIGURE_DIR))
Escape_per_IND[, inrt_Ratio := inrt(Ratio), by = .(lineage,escape_status)]

Escape_per_IND_withISG <- merge(Escape_per_IND, ISG_scores[,-"AGE"], by = c("lineage", "IID"))
Escape_per_IND_withISG[, ISG_inrt := inrt(ISG_score_corrected), by = .(lineage, condition)]
Escape_per_IND_withINF <- merge(Escape_per_IND, INF_scores[,-"AGE"], by = c("lineage", "IID"))
Escape_per_IND_withINF[, INF_inrt := inrt(Inflammatroy_score_corrected), by = .(lineage, condition)]
GlobalEffect_XCIescape_vs_ISG <- Escape_per_IND_withISG[, .(beta_escape = summary(lm(ISG_inrt ~ inrt_Ratio + AGE))$coef[2, 1], P = summary(lm(ISG_inrt ~ inrt_Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition, escape_status)][, FDR := p.adjust(P, "BH"),by=escape_status][1:.N]
GlobalEffect_XCIescape_vs_ISG[,score:='Hallmark_type_I_IFN_response']

#Escape_per_IND_withISG[, .(beta_escape = summary(lm(ISG_score_corrected ~ Ratio + AGE))$coef[2, 1], P = summary(lm(ISG_score_corrected ~ Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition, escape_status)][, FDR := p.adjust(P, "BH"),by=escape_status][1:.N][escape_status=='escape']
GlobalEffect_XCIescape_vs_INF <- Escape_per_IND_withINF[, .(beta_escape = summary(lm(INF_inrt ~ inrt_Ratio + AGE))$coef[2, 1], P = summary(lm(INF_inrt ~ inrt_Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition, escape_status)][, FDR := p.adjust(P, "BH"),by=escape_status][1:.N]
#Escape_per_IND_withISG[, .(beta_escape = summary(lm(Inflammatroy_score_corrected ~ Ratio + AGE))$coef[2, 1], P = summary(lm(Inflammatroy_score_corrected ~ Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition, escape_status)][, FDR := p.adjust(P, "BH"),by=escape_status][1:.N][escape_status=='escape']
GlobalEffect_XCIescape_vs_INF[,score:='Hallmark_Inflammatory']

GlobalEffect_XCIescape <- rbind(GlobalEffect_XCIescape_vs_INF,GlobalEffect_XCIescape_vs_ISG)
fwrite(GlobalEffect_XCIescape,file=sprintf('%s/Tables/Table_Sx_GlobalEffect_XCIescape_on_immune_response.tsv',FIGURE_DIR))

# LCMS=Escape_per_IND_withISG[, .(ARI = logLik(lm(ISG_inrt ~ inrt_Ratio))+logLik(lm(inrt_Ratio ~ AGE)),
#                            AIR = logLik(lm(inrt_Ratio ~ ISG_inrt))+logLik(lm(ISG_inrt ~ AGE)),
#                            RAI = logLik(lm(inrt_Ratio ~ AGE))+logLik(lm(ISG_inrt ~ AGE))),by = .(lineage, condition, escape_status)]

# LCMS=Escape_per_IND_withINF[, .(ARI = logLik(lm(INF_inrt ~ inrt_Ratio))+logLik(lm(inrt_Ratio ~ AGE)),
#                            AIR = logLik(lm(inrt_Ratio ~ INF_inrt))+logLik(lm(INF_inrt ~ AGE)),
#                            RAI = logLik(lm(inrt_Ratio ~ AGE))+logLik(lm(INF_inrt ~ AGE))),by = .(lineage, condition, escape_status)]

pdf(sprintf("%s/FigureS14_panels/S14x_Pct_Escape_vs_ISG_score.pdf", FIGURE_DIR), width = 4, height = 6)
p <- ggplot(Escape_per_IND_withISG[escape_status=='escape',], aes(x = inrt_Ratio, y = ISG_inrt, col=lineage)) +
  geom_point(size=.5,alpha=.5) +
  theme_plot() +
  geom_smooth(method = "lm",color='black',stroke=.1) +
  facet_grid(lineage~condition,scales='free')
p <- p + scale_color_manual(values=lineage_color)
print(p)
dev.off()

pdf(sprintf("%s/FigureS14_panels/S14x_Pct_nonEscape_vs_ISG_score.pdf", FIGURE_DIR), width = 4, height = 6)
p <- ggplot(Escape_per_IND_withISG[escape_status=='non-escape',], aes(x = inrt_Ratio, y = ISG_inrt, col=lineage)) +
  geom_point(size=.5,alpha=.5) +
  theme_plot() +
  geom_smooth(method = "lm",color='black',stroke=.1) +
  facet_grid(lineage~condition,scales='free')
p <- p + scale_color_manual(values=lineage_color)
print(p)
dev.off()

pdf(sprintf("%s/FigureS14_panels/S14x_Pct_Escape_vs_INF_score.pdf", FIGURE_DIR), width = 4, height = 6)
p <- ggplot(Escape_per_IND_withINF[escape_status=='escape',], aes(x = inrt_Ratio, y = INF_inrt, col=lineage)) +
  geom_point(size=.5,alpha=.5) +
  theme_plot() +
  geom_smooth(method = "lm",color='black',stroke=.1) +
  facet_grid(lineage~condition,scales='free')
p <- p + scale_color_manual(values=lineage_color)
print(p)
dev.off()

# pdf(sprintf("%s/08_Pct_Escape_vs_ISG_score.pdf", FIGURE_DIR), width = 4, height = 2)
# p <- ggplot(Escape_per_IND_cond_withISG[celltype_L2 == "T.CD4.N", ], aes(x = inrt_Ratio, y = ISG_inrt)) +
#   geom_point() +
#   theme_plot() +
#   geom_smooth(method = "lm") +
#   facet_grid(~condition)
# print(p)
# dev.off()


# pdf(sprintf("%s/08_Pct_Escape_vs_ISG_score.pdf", FIGURE_DIR), width = 4, height = 2)
# p <- ggplot(Escape_per_IND_cond_withISG[celltype_L2 == "MONO.CD14", ], aes(x = inrt_Ratio, y = ISG_inrt)) +
#   geom_point() +
#   theme_plot() +
#   geom_smooth(method = "lm") +
#   facet_grid(~condition)
# print(p)
# dev.off()



# pdf(sprintf("%s/08_Pct_Escape_vs_ISG_score.pdf", FIGURE_DIR), width = 4, height = 2)
# p <- ggplot(Escape_per_IND_cond_withISG[celltype_L2 == "B.Switched_memory", ], aes(x = inrt_Ratio, y = ISG_inrt)) +
#   geom_point() +
#   theme_plot() +
#   geom_smooth(method = "lm") +
#   facet_grid(~condition)
# print(p)
# dev.off()

escape_per_lineage_IID_cond_withISG <- merge(escape_per_lineage_IID_cond, ISG_scores[,-"AGE"], by = c("condition", "lineage", "IID"), allow.cartesian = TRUE)
escape_per_lineage_IID_cond_withISG[, ISG_inrt := inrt(ISG_score_corrected), by = .(lineage, condition, Gene)]
escape_per_lineage_IID_cond_withISG[, Nobs := .N, by = .(lineage, condition, Gene)]
Effect_perGene_XCIescape_vs_ISG <- escape_per_lineage_IID_cond_withISG[Nobs > 50, .(beta_escape = summary(lm(ISG_inrt ~ Ratio + AGE))$coef[2, 1], P = summary(lm(ISG_inrt ~ Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition, Gene)][, FDR := p.adjust(P, "BH")][order(P)]
Effect_perGene_XCIescape_vs_ISG[,score:='Hallmark_type_I_IFN_response']

escape_per_lineage_IID_cond_withINF <- merge(escape_per_lineage_IID_cond, INF_scores[,-"AGE"], by = c("condition", "lineage", "IID"), allow.cartesian = TRUE)
escape_per_lineage_IID_cond_withINF[, INF_inrt := inrt(Inflammatroy_score_corrected), by = .(lineage, condition, Gene)]
escape_per_lineage_IID_cond_withINF[, inrt_Ratio := inrt(Ratio), by = .(lineage, condition, Gene)]

escape_per_lineage_IID_cond_withINF[, Nobs := .N, by = .(lineage, condition, Gene)]

Effect_perGene_XCIescape_vs_INF <- escape_per_lineage_IID_cond_withINF[Nobs > 50, .(beta_escape = summary(lm(INF_inrt ~ inrt_Ratio + AGE))$coef[2, 1], P = summary(lm(INF_inrt ~ inrt_Ratio + AGE))$coef[2, c(4)]), by = .(lineage, condition, Gene)][, FDR := p.adjust(P, "BH")][order(P)]
Effect_perGene_XCIescape_vs_INF[,score:='Hallmark_Inflammatory']
Effect_perGene_XCIescape <- rbind(Effect_perGene_XCIescape_vs_INF,Effect_perGene_XCIescape_vs_ISG)

fwrite(Effect_perGene_XCIescape,file=sprintf('%s/Tables/Table_S20_perGene_Effect_XCIescape_on_immune_response.tsv',FIGURE_DIR))


pdf(sprintf("%s/Figure3_panels/3J_Pct_Escape_SEPTIN6_vs_ISG_score.pdf", FIGURE_DIR), width = 1.8, height = 2.4)
FigData <- escape_per_lineage_IID_cond_withISG[lineage == "CD4 cells" & Gene == "SEPTIN6", ]
p <- ggplot(FigData, aes(x = Ratio, y = ISG_score_corrected, col=condition)) +
  geom_point(size = .4) + scale_color_manual(values=cond_color) +
  theme_plot() +
  geom_smooth(method = "lm") # + facet_grid(~condition)
p <- p + xlab("Pct XCI Escaping at SEPTIN6") + ylab("ISG score in CD4 cells")
print(p)
dev.off()
fwrite(FigData,file=sprintf("%s/Figure3_panels/3J_Pct_Escape_SEPTIN6_vs_ISG_score__sourcedata.tsv", FIGURE_DIR),sep='\t')

pdf(sprintf("%s/FigureS14_panels/S14F_Pct_Escape_P2RY8_vs_ISG_score.pdf", FIGURE_DIR), width = 1.8, height = 2.4)
FigData <- escape_per_lineage_IID_cond_withISG[lineage == "CD4 cells" & Gene == "P2RY8", ]

p <- ggplot(FigData[condition!='NS'], aes(x = Ratio, y = ISG_inrt, col=condition)) +
  geom_point(size = .4) + scale_color_manual(values=cond_color) +
  theme_plot() +
  geom_smooth(method = "lm") # + facet_grid(~condition)
p <- p + xlab("Pct XCI Escaping at P2RY8") + ylab("ISG score in CD4 cells")
print(p)
dev.off()
fwrite(FigData,file=sprintf("%s/FigureS14_panels/S14F_Pct_Escape_P2RY8_vs_ISG_score__sourcedata.tsv", FIGURE_DIR),sep='\t')


# ### boxplot of RNA,transcribed from inactive X (per cell)
# p <- ggplot(haplotype_count_per_cell[total_X >= 30 & lineage != "other", ])
# p <- p + geom_boxplot(aes(x = factor(lineage, lineage_order), y = Pct_leakage_inactiveX_all, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage")
# p <- p + ylim(c(0, 0.5)) + ylab("Fraction of RNA transcribed from inactive X\n (per cell)")

# pdf(sprintf("%s/ZZ_Pct_Escape_cell__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()

# haplotype_count_per_cell[total_X >= 30 & lineage != "other", .(
#   P_wilcox_COV = wilcox.test(Pct_leakage_inactiveX_all[condition == "NS"], Pct_leakage_inactiveX_all[condition == "COV"])$p.value,
#   P_wilcox_IAV = wilcox.test(Pct_leakage_inactiveX_all[condition == "NS"], Pct_leakage_inactiveX_all[condition == "IAV"])$p.value
# ),
# keyby = lineage
# ]
# #          lineage P_wilcox_COV P_wilcox_IAV
# #           <char>        <num>        <num>
# # 1:       B cells 0.0077433656 1.031453e-02
# # 2:     CD4 cells 0.0001205541 4.414697e-08
# # 3:     CD8 cells 0.0004842935 2.095784e-05
# # 4: Myeloid cells 0.0023839056 5.710615e-01
# 5:      NK cells 0.7161329235 7.297099e-02

# ### TODO: make heatmap
# Fig_data <- escape_per_lineage[lineage != "other", ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene)]
# library(ComplexHeatmap)

# plot_heatmap <- function(gene_list) {
#   fig_data <- Fig_data[Gene %in% gene_list, ]
#   Pct_escape <- dcast(fig_data, Gene_class + Gene + total_gene_mean ~ factor(lineage, lineage_order) + factor(condition, names(cond_color)), value.var = "escape_Pct")
#   Pct_escape_mat <- as.matrix(Pct_escape[, -c("Gene_class", "Gene", "total_gene_mean")])
#   rownames(Pct_escape_mat) <- Pct_escape[, Gene]

#   split <- gsub("_.*$", "", colnames(Pct_escape_mat))
#   column_ha <- HeatmapAnnotation(
#     lineage = gsub("_.*$", "", colnames(Pct_escape_mat)), condition = gsub("^.*_", "", colnames(Pct_escape_mat)),
#     col = list(lineage = lineage_color[1:5], condition = cond_color), simple_anno_size = unit(.2, "cm"),
#     gp = gpar(fontsize = 6, col = "white"), annotation_name_gp = gpar(fontsize = 7),
#     annotation_legend_param = list(
#       lineage = list(title = "Lineage", title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6), legend_height = unit(2, "cm")),
#       condition = list(title = "Condition", title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6), legend_height = unit(2, "cm"))
#     )
#   )
#   # Gene_class_color=

#   row_ha <- rowAnnotation(
#     Gene_class = Pct_escape[, Gene_class], total_count = Pct_escape[, log10(total_gene_mean)],
#     # col = list(Gene_class = Gene_class_color,
#     #          total_count= #colorRampPalette()
#     # ),
#     simple_anno_size = unit(.2, "cm"),
#     gp = gpar(fontsize = 6, col = "white"), annotation_name_gp = gpar(fontsize = 7),
#     annotation_legend_param = list(
#       Gene_class = list(title = "XCI status", title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6), legend_height = unit(2, "cm")),
#       total_count = list(title = "informative read count (log10)", title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6), legend_height = unit(2, "cm"))
#     )
#   )

#   ht <- Heatmap(Pct_escape_mat,
#     name = "Percentage of RNA transcribed from inactive X", rect_gp = gpar(col = "white", lwd = 2),
#     bottom_annotation = column_ha,
#     left_annotation = row_ha,
#     column_title = "genes with stimulation-dependant XCI escape", column_title_gp = gpar(fontsize = 8),
#     cluster_rows = FALSE, show_row_names = TRUE, row_names_side = "left",
#     cluster_columns = FALSE, column_split = split, show_column_names = TRUE,
#     col = colorRamp2(seq(0, 1, l = 9)**2 * max(Pct_escape_mat), brewer.pal(9, "YlOrRd")),
#     row_names_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 6),
#     heatmap_legend_param = list(title = "XCI escape", title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6), legend_height = unit(2, "cm"))
#   )
#   pdf(sprintf("%s/ZZ_Pct_Escape_Gene__heatmap_lineage.pdf", FIGURE_DIR), width = 6, height = 4)
#   draw(ht)
#   dev.off()
# }


# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# # data_boxes=data.table(xmin=1:Fig_data[,length(unique(lineage))]-0.5, xmax=1:Fig_data[,length(unique(lineage))]+0.5, ymin=(-1)* 100, ymax=(1.5)* 100,lineage=lineage_order)
# # p <- p + geom_rect(data=data_boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=lineage),col=NA,alpha=.2) + coord_cartesian(ylim=c(0,0.5))
# p <- p + geom_boxplot(data = Fig_data[total_gene_mean > 50, ], aes(x = factor(lineage, lineage_order), y = escape_Pct, fill = factor(condition, names(cond_color))), position = position_dodge(width = .8), notch = FALSE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot(lpos = "top") + scale_fill_manual(values = cond_color)
# p <- p + xlab("lineage") #+ guides(fill='none')
# p <- p + ylim(c(0, 0.5)) + ylab("Fraction of RNA transcribed from inactive X\n (per gene)")

# pdf(sprintf("%s/ZZ_Pct_Escape_Gene__NS_vs_STIM_boxplot.pdf", FIGURE_DIR), width = 2.7, height = 2.5)
# print(p)
# dev.off()

# ### TODO: make comparison plot NS vs COV and NS vs IAV, with gene names
# Fig_data <- does_STIM_modify_escape_lineage[lineage != "other" & total_gene_NS > 100 & total_gene_STIM > 100 & lineage != "Progenitor cells", ]
# p <- ggplot(Fig_data, aes(x = escape_Pct_NS, y = escape_Pct_STIM, col = lineage, alpha = FDR_diff < .05, size = FDR_diff < .05)) +
#   facet_grid(col = vars(condition))
# p <- p + geom_abline(slope = 1, yintercept = 0, linetype = 2) + geom_point() + scale_alpha_manual(values = c("FALSE" = .3, "TRUE" = 1)) + scale_size_manual(values = c("FALSE" = .3, "TRUE" = 1))
# p <- p + theme_plot(lpos = "right") + scale_color_manual(values = lineage_color)
# p <- p + xlim(c(0, 0.5)) + xlab("Fraction of RNA transcribed from Xi (NS)")
# p <- p + ylim(c(0, 0.5)) + ylab("Fraction of RNA transcribed from Xi\n(Stimulated)")
# p <- p + geom_text_repel(data = Fig_data[FDR_diff < 0.05 & (escape_Pct_NS > .05 | escape_Pct_STIM > .05), ], aes(label = Gene), col = "black", size = 2, max.overlaps = 20)
# pdf(sprintf("%s/06_per_lineage_gene_escape/06e_Pct_Escape_Gene__NS_vs_STIM_scatter.pdf", FIGURE_DIR), width = 4.5, height = 2.25)
# print(p)
# dev.off()
# ### TODO: make plot of expression vs escaping

# ### genome wide trend
# Fig_data <- escape_per_lineage[lineage != "other", ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# p <- ggplot(Fig_data[total_gene_mean > 100 & escape_Pct < .5, ], aes(x = log10(total_gene), y = escape_Pct, col = lineage)) +
#   geom_point(size = .4)
# p <- p + theme_plot() + geom_smooth(method = "lm") + facet_grid(cols = vars(factor(condition, names(cond_color)))) + scale_color_manual(values = lineage_color[lineage_order])
# pdf(sprintf("%s/ZZ_Pct_Escape_Gene__vs_expr__GW.pdf", FIGURE_DIR), width = 5, height = 2.5)
# print(p)
# dev.off()

# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# p <- ggplot(Fig_data[total_gene_mean > 100 & escape_Pct < .5, ], aes(x = log10(total_gene), y = escape_Pct, col = factor(condition, names(cond_color)))) +
#   geom_point(size = .4)
# p <- p + theme_plot() + geom_smooth(method = "lm") + facet_grid(cols = vars(factor(lineage, lineage_order))) + scale_color_manual(values = cond_color)
# pdf(sprintf("%s/ZZ_Pct_Escape_Gene__vs_expr__GW_v2.pdf", FIGURE_DIR), width = 5, height = 2.5)
# print(p)
# dev.off()

# p <- ggplot() #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# p <- ggplot(Fig_data[total_gene_mean > 50 & escape_Pct < .5, ], aes(x = ifelse(escape_Pct > .1, "escape", "inactive"), y = log10(total_gene), fill = factor(condition, names(cond_color))))
# p <- p + geom_boxplot(position = position_dodge(width = .8), notch = TRUE, width = .6, outlier.size = .3, outlier.colour = "lightgrey")
# p <- p + theme_plot() + facet_grid(cols = vars(factor(lineage, lineage_order))) + scale_fill_manual(values = cond_color)
# pdf(sprintf("%s/ZZ_Pct_Escape_Gene__vs_expr__GW_v3.pdf", FIGURE_DIR), width = 5, height = 2.5)
# print(p)
# dev.off()

# ### specific examples
# Target_gene <- "TASL"
# Target_gene <- "DDX3X"
# Target_gene <- "USP9X"
# Target_gene <- "KDM6A"
# Target_gene <- "JPX"

# Fig_data <- escape_per_lineage[lineage != "other", ]
# Fig_data[, total_gene_mean := mean(total_gene), by = .(Gene, lineage)]
# p <- ggplot(Fig_data[Gene == Target_gene & escape_Pct < .5, ]) #+ facet_grid(col=vars(lineage))
# lineage_order <- names(lineage_color)[names(lineage_color) != "other"]
# p <- p + geom_pointrange(aes(x = log10(total_gene), y = escape_Pct, ymin = escape_lo, ymax = escape_high, col = factor(condition, names(cond_color))), size = .2)
# p <- p + scale_color_manual(values = cond_color)
# p <- p + theme_plot() + facet_grid(cols = vars(factor(lineage, lineage_order)))
# pdf(sprintf("%s/ZZ_Pct_Escape_Gene__vs_expr__%s.pdf", FIGURE_DIR, Target_gene), width = 4, height = 2)
# print(p)
# dev.off()

















# p <- ggplot(haplotype_count_per_cell[total_X >= 10, ], aes(x = Pct_leakage_inactiveX_nonEsc, y = Pct_leakage_inactiveX_Esc, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.1), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + geom_smooth(method = "lm") + ylab("Pct leakage from inactiveX (scLinaX Calls -  known escape genes)")
# p <- p + theme_plot() + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") #+xlim(c(0,1))+ylim(c(0,1))

# pdf(sprintf("%s/call_from_Phasing/02a_Pct_leakage_inactiveX_Esc_vs_nonEsc.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_Phasing/02b_Pct_leakage_inactiveX_all_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_all, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - all genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,.5))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_Phasing/02c_Pct_leakage_inactiveX_nonEsc_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_nonEsc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ scale_x_continuous(lim=c(0,1)) #
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_Phasing/02d_Pct_leakage_inactiveX_Esc_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_Esc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_Phasing/02d_Pct_leakage_inactiveX_PAR_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Xi_count_PAR / total_PAR, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_Phasing/02e_Pct_leakage_inactiveX_nonEsc_histogram_bynRead_nonEsc.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_nonEsc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_nonEsc, c(0, 5, 15, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_Phasing/02f_Pct_leakage_inactiveX_Esc_histogram_bynReads_Esc.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_Esc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_Esc, c(0, 5, 15, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()



# pdf(sprintf('%s/01b_Pct_leakage_inactiveX_Esc_histogram.pdf',FIGURE_DIR), width=6, height=4)
# p <- ggplot(haplotype_count_per_cell[total_Esc>=10,],aes(x=Pct_leakage_inactiveX_Esc, fill=condition))
# p <- p + geom_histogram() + scale_fill_manual(values=cond_color)
# p <- p + geom_smooth(method='lm')+ ylab('Pct leakage from inactiveX (WGS phasing Calls -  known escape genes)')
# p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (WGS phasing Calls - non escape genes)')+xlim(c(0,1))+ylim(c(0,1))
# print(p)
# dev.off()

# p <- ggplot(haplotype_count_perSample, aes(x = IID, y = leakage_all, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90) + xlab("donor") + ylab("average percentage of expression leakage (all genes)")
# pdf(sprintf("%s/call_from_Phasing/03a_Xleakage_all_per_Ind.pdf", FIGURE_DIR), width = 6, height = 4)
# # print(p)
# # dev.off()

# # ##############################################################
# # ######################## call from non Escape ################
# ##############################################################

# dir.create(sprintf("%s/call_from_nonEsc", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)

# p <- ggplot(haplotype_count_per_cell[total_nonEsc >= 10, ], aes(x = Pct_leakage_inactiveX_nonEsc__nEcall, y = Pct_leakage_inactiveX_Esc__nEcall, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.1), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + geom_smooth(method = "lm") + ylab("Pct leakage from inactiveX (WGS phasing Calls -  known escape genes)")
# p <- p + theme_plot() + xlab("Pct leakage from inactiveX (WGS phasing Calls - non escape genes)") + xlim(c(0, 1)) + ylim(c(0, 1))

# pdf(sprintf("%s/call_from_nonEsc/02a_Pct_leakage_inactiveX_Esc_vs_nonEsc.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_nonEsc/02b_Pct_leakage_inactiveX_all_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_all__nEcall, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (WGS phasing Calls - all genes)") + ylab("Number of cells")
# p <- p + theme_plot() + xlim(c(0, .5))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_nonEsc/02c_Pct_leakage_inactiveX_nonEsc_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_nonEsc__nEcall, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (WGS phasing Calls - non escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() + xlim(c(0, 1))
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_nonEsc/02d_Pct_leakage_inactiveX_Esc_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_Esc__nEcall, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (WGS phasing Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() + xlim(c(0, 1))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_nonEsc/02e_Pct_leakage_inactiveX_nonEsc_histogram_bynRead_nonEsc.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_nonEsc__nEcall, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_nonEsc, c(0, 5, 15, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (WGS phasing Calls - non escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() + xlim(c(0, 1))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_nonEsc/02f_Pct_leakage_inactiveX_Esc_histogram_bynReads_Esc.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_Esc__nEcall, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_Esc, c(0, 5, 15, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (WGS phasing Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() + xlim(c(0, 1))
# print(p)
# dev.off()


# pdf(sprintf('%s/01b_Pct_leakage_inactiveX_Esc_histogram.pdf',FIGURE_DIR), width=6, height=4)
# p <- ggplot(haplotype_count_per_cell[total_Esc>=10,],aes(x=Pct_leakage_inactiveX_Esc, fill=condition))
# p <- p + geom_histogram() + scale_fill_manual(values=cond_color)
# p <- p + geom_smooth(method='lm')+ ylab('Pct leakage from inactiveX (WGS phasing Calls -  known escape genes)')
# p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (WGS phasing Calls - non escape genes)')+xlim(c(0,1))+ylim(c(0,1))
# print(p)
# # dev.off()


# haplotype_count_perSample <- haplotype_count_per_cell[total_X > 20, .(.N, leakage_nonEsc = mean(Pct_leakage_inactiveX_nonEsc__nEcall), leakage_Esc = mean(Pct_leakage_inactiveX_Esc__nEcall), leakage_all = mean(Pct_leakage_inactiveX_all__nEcall)), by = .(IID, condition)]
# haplotype_count_perSample_wide <- dcast(haplotype_count_perSample, IID ~ factor(condition, names(cond_color)), value.var = c("N", "leakage_nonEsc", "leakage_Esc", "leakage_all"))

# haplotype_count_perSample_wide[N_NS > 10 & N_COV > 10, cor(leakage_nonEsc_NS, leakage_nonEsc_COV, use = "p")] # 0.86 (Pct leakage seem to be an individual property, phasing error ?)
# haplotype_count_perSample_wide[N_NS > 10 & N_IAV > 10, cor(leakage_nonEsc_NS, leakage_nonEsc_IAV, use = "p")] # 0.83 (Pct leakage seem to be an individual property, phasing error ?)

# haplotype_count_perSample_wide[N_NS > 10 & N_COV > 10, cor(leakage_Esc_NS, leakage_Esc_COV, use = "p")] # 0.92 (Pct leakage seem to be an individual property, phasing error ?)
# haplotype_count_perSample_wide[N_NS > 10 & N_IAV > 10, cor(leakage_Esc_NS, leakage_Esc_IAV, use = "p")] # 0.92 (Pct leakage seem to be an individual property, phasing error ?)

# haplotype_count_perSample_wide[N_NS > 10 & N_COV > 10, cor(leakage_all_NS, leakage_all_COV, use = "p")] # 0.95 (Pct leakage seem to be an individual property, phasing error ?)
# haplotype_count_perSample_wide[N_NS > 10 & N_IAV > 10, cor(leakage_all_NS, leakage_all_IAV, use = "p")] # 0.95 (Pct leakage seem to be an individual property, phasing error ?)

# haplotype_count_perSample_wide[N_NS > 10, cor(leakage_nonEsc_NS, leakage_Esc_NS, use = "p")] # 0.008868901 (Pct leakage independent between escape and non escape)
# haplotype_count_perSample_wide[N_IAV > 10, cor(leakage_nonEsc_IAV, leakage_Esc_IAV, use = "p")] # -0.03 (Pct leakage independent between escape and non escape)
# haplotype_count_perSample_wide[N_COV > 10, cor(leakage_nonEsc_COV, leakage_Esc_COV, use = "p")] # 0.01 (Pct leakage independent between escape and non escape)


# p <- ggplot(haplotype_count_perSample, aes(x = IID, y = leakage_all, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90) + xlab("donor") + ylab("average percentage of expression leakage (all genes)")
# pdf(sprintf("%s/call_from_nonEsc/03a_Xleakage_all_per_Ind.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()

# leakage_IND <- haplotype_count_perSample[leakage_all < 0.2, IID]


# p <- ggplot(haplotype_count_perSample, aes(x = IID, y = leakage_all, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90) + xlab("donor") + ylab("average percentage of expression leakage (non escape genes)")
# pdf(sprintf("%s/call_from_nonEsc/03a_Xleakage_all_per_Ind.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# p <- ggplot(haplotype_count_perSample, aes(x = leakage_nonEsc, y = leakage_Esc, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + geom_smooth(method = "lm") + ylab("Pct leakage from inactiveX (WGS phasing Calls -  known escape)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + xlab("Pct leakage from inactiveX (WGS phasing Calls - non escape genes)") + xlim(c(0, 1)) + ylim(c(0, 1))
# pdf(sprintf("%s/call_from_nonEsc/03b_Xleakage_per_Ind_escape_vs_nonescape.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()

# perCond_leakage <- melt(haplotype_count_perSample_wide, id.vars = c("IID", "leakage_all_NS"), measure.vars = c("leakage_all_IAV", "leakage_all_COV"))
# perCond_leakage[, condition := gsub("leakage_all_", "", variable)]
# p <- ggplot(perCond_leakage, aes(x = leakage_all_NS, y = value, col = condition)) +
#   geom_abline(yintercept = 0, slope = 1, type = 2)
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color[-1]) + facet_grid(col = vars(factor(condition, names(cond_color)[-1])))
# p <- p + geom_smooth(method = "lm") + xlab("Pct leakage from inactiveX (NS)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + ylab("Pct leakage from inactiveX (stimulated)") + xlim(c(0, .5)) + ylim(c(0, .5))
# pdf(sprintf("%s/call_from_nonEsc/03c_Xleakage_per_Ind_NS_vs_STIM.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()

######################################################################################
########### 		TODO: check gene level Xi calls (with our method vs scLinaX) ###########
######################################################################################

#########################################################
########### 		checks PCA idea for calling XCI ###########
# #########################################################
# dir.create(sprintf("%s/XCI_pcaCalls", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)

# mySID <- "LabExMI-20__IAV"
# myIID <- "LabExMI-20"

# myIID_cells <- raw_exp_result[IID == myIID, ]
# myIID_cells[, Diff_allele := REFcount - ALTcount]
# cell_matrix <- as.matrix(dcast(myIID_cells, SNP_ID ~ cell_barcode, value.var = "Diff_allele", fill = 0)[, -"SNP_ID"])
# library(pcaMethods)
# PC_cells <- pca(t(cell_matrix))

# PC_cells_uv <- pca(t(cell_matrix), scale = "uv")
# myIID_cells[, Diff_allele_log := log(1 + REFcount) - log(1 + ALTcount)]
# pdf(sprintf("%s/XCI_pcaCalls/04a_PC_Diff_loadings.pdf", FIGURE_DIR), width = 6, height = 4)
# plot(sort(PC_cells@loadings[, 1]), type = "h")
# dev.off()
# pdf(sprintf("%s/XCI_pcaCalls/04a_PC_Diff_scores.pdf", FIGURE_DIR), width = 6, height = 4)
# plot(sort(PC_cells@scores[, 1]), type = "h")
# dev.off()


# pdf(sprintf("%s/XCI_pcaCalls/04b_PC_uv_Diff_loadings.pdf", FIGURE_DIR), width = 6, height = 4)
# plot(sort(PC_cells_uv@loadings[, 1]), type = "h")
# dev.off()
# pdf(sprintf("%s/XCI_pcaCalls/04b_PC_uv_Diff_scores.pdf", FIGURE_DIR), width = 6, height = 4)
# plot(sort(PC_cells_uv@scores[, 1]), type = "h")
# dev.off()

# cell_matrix_log <- as.matrix(dcast(myIID_cells, SNP_ID ~ cell_barcode, value.var = "Diff_allele_log", fill = 0)[, -"SNP_ID"])
# library(pcaMethods)
# PC_cells_log <- pca(t(cell_matrix_log))
# pdf(sprintf("%s/XCI_pcaCalls/04c_PC_log_Diff_loadings.pdf", FIGURE_DIR), width = 6, height = 4)
# plot(sort(PC_cells_log@loadings[, 1]), type = "h")
# dev.off()
# pdf(sprintf("%s/XCI_pcaCalls/04b_PC_log_Diff_scores.pdf", FIGURE_DIR), width = 6, height = 4)
# plot(sort(PC_cells_log@scores[, 1]), type = "h")
# dev.off()

# calls_activeX <- myIID_cells[, .(.N, scLinaX = paste(sort(gsub("Allele_", "", unique(Xa))), collapse = "/"), manual = paste(unique(inactive_X_all_AB))), by = .(cell_barcode)]
# cor(PC_cells_uv@scores[, 1], PC_cells_log@scores[, 1])

# for each individual, call Xi

# p <- ggplot(haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,], aes(x=Pct_leakage_inactiveX_inactive_AB,y=Pct_leakage_inactiveX_escapeRegions_AB))
# p <- p + rasterize(geom_point(alpha=0.1),dpi=400)
# p <- p +	geom_smooth(method='lm') + ylab('Pct leakage from inactiveX (scLinaX calls - known escape/variable genes)')
# p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (scLinaX calls - non escape genes)')+xlim(c(0,1))+ylim(c(0,1))
# print(p)
# pdf(sprintf('%s/plot_Xleakage_scLinaX_escape_vs_others.pdf',FIGURE_DIR), width=6, height=4)
# print(p)
# dev.off()

# p <- ggplot(haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,], aes(x=Pct_leakage_inactiveX_all,y=Pct_leakage_inactiveX_all_AB))
# p <- p + rasterize(geom_point(alpha=0.1),dpi=400)
# p <- p +	geom_smooth(method='lm')+  ylab('Pct leakage from inactiveX (WGS phasing Calls - all genes)')
# p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (scLinaX calls - all genes)')+xlim(c(0,1))+ylim(c(0,1))
# print(p)

# pdf(sprintf('%s/plot_Xleakage_WGS_vs_scLinaX.pdf',FIGURE_DIR), width=6, height=4)
# print(p)
# dev.off()

# 	p <- ggplot(haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,], aes(x=Pct_leakage_inactiveX_all,y=Pct_leakage_inactiveX_all_AB, col=Xa))
# 	p <- p + rasterize(geom_point(alpha=0.1),dpi=400)
# 	p <- p +	geom_smooth(method='lm')+  ylab('Pct leakage from inactiveX (WGS phasing Calls - all genes)')
# 	p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (scLinaX calls - all genes)')+xlim(c(0,1))+ylim(c(0,1))
# 	print(p)

# 	pdf(sprintf('%s/plot_Xleakage_WGS_vs_scLinaX.pdf',FIGURE_DIR), width=6, height=4)
# 	print(p)
# 	dev.off()


# 	p <- ggplot(haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,], aes(x=Pct_leakage_inactiveX_all,y=Pct_leakage_inactiveX_all_AB_v2, col=Xa))
# 	p <- p + rasterize(geom_point(alpha=0.1),dpi=400)
# 	p <- p +	geom_smooth(method='lm')+  ylab('Pct leakage from inactiveX (WGS phasing Calls - all genes)')
# 	p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (scLinaX calls - all genes)')+xlim(c(0,1))+ylim(c(0,1))

# 	pdf(sprintf('%s/plot_Xleakage_WGS_vs_scLinaX_v2pdf',FIGURE_DIR), width=6, height=4)
# 	print(p)
# 	dev.off()

# haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10 & Pct_leakage_inactiveX_all_AB_v2>0.5,]
# haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,][,.(nCell_with_over10reads=.N, Pct_leakage_inactiveX=mean(Pct_leakage_inactiveX_all,na.rm=T)),by=Sample_ID][nCell_with_over10reads>50,][order(Pct_leakage_inactiveX),]

# haplotype_count_per_cell_inactive_nonPAR[(Hap1+Hap2)>=10][,.(nCell_with_over10reads=.N,Pct_leakage_inactiveX=mean(pmin(Hap1,Hap2)/(Hap1+Hap2)),Pct_leakage_inactiveX_scLinaX=mean(pmin(A_allele,B_allele)/(A_allele+B_allele))),by=Sample_ID][nCell_with_over10reads>50,][order(Pct_leakage_inactiveX),]

# haplotype_count_per_cell_inactive_nonPAR[(Hap1+Hap2)>=10][,.(nCell_with_over10reads=.N,Pct_leakage_inactiveX=mean(pmin(Hap1,Hap2)/(Hap1+Hap2)),Pct_leakage_inactiveX_scLinaX=mean(pmin(A_allele,B_allele)/(A_allele+B_allele))),by=Sample_ID][nCell_with_over10reads>50,][order(Pct_leakage_inactiveX),]


# haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,][,.(nCell_with_over10reads=.N,
# 																																		 Pct_leakage_inactiveX=mean(Pct_leakage_inactiveX_all,na.rm=T),
# 																																		 Pct_leakage_inactiveX_non_escape=mean(Pct_leakage_inactiveX_inactive,na.rm=T),
# 																																		 Pct_leakage_inactiveX_known_escape=mean(Pct_leakage_inactiveX_escapeRegions,na.rm=T)
# 																																		 ),by=Sample_ID][nCell_with_over10reads>20,][order(Pct_leakage_inactiveX),]

# haplotype_count_ind_nonPAR=haplotype_count_per_cell_nonPAR[Hap1_inactive+Hap2_inactive>=10,][,.(nCell_with_over10reads=.N,
# 																																		 Pct_leakage_inactiveX=mean(Pct_leakage_inactiveX_all,na.rm=T),
# 																																		 Pct_leakage_inactiveX_non_escape=mean(Pct_leakage_inactiveX_inactive,na.rm=T),
# 																																		 Pct_leakage_inactiveX_known_escape=mean(Pct_leakage_inactiveX_escapeRegions,na.rm=T)
# 																																		 ),by=Sample_ID][order(Pct_leakage_inactiveX),]

# 	p <- ggplot(	haplotype_count_ind_nonPAR, aes(x=Pct_leakage_inactiveX_non_escape,y=Pct_leakage_inactiveX_known_escape))
# 	p <- p + rasterize(geom_point(alpha=0.1),dpi=400)
# 	p <- p +	geom_smooth(method='lm')+  ylab('Pct leakage from inactiveX (WGS phasing Calls - non escape genes)')
# 	p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (WGS phasing Calls - known escape genes)')+xlim(c(0,1))+ylim(c(0,1))

# 	pdf(sprintf('%s/plot_Xleakage_non escape_vs_exacpe_per_sample.pdf',FIGURE_DIR), width=6, height=4)
# 	print(p)
# 	dev.off()

# 	p <- ggplot(	haplotype_count_ind_nonPAR, aes(x=gsub(".*__(.*)", "\\1", Sample_ID),y=Pct_leakage_inactiveX_known_escape, col=gsub(".*__(.*)", "\\1", Sample_ID)))
# 	p <- p + geom_boxplot(notch=TRUE)+ scale_color_manual(values=c('NS'='grey','IAV'='red','COV'='blue'))
# 	p <- p +	 ylab('Pct leakage from inactiveX (WGS phasing Calls - known escape genes)')
# 	p <- p + theme_plot()+ xlab('condition')+ylim(c(0,1))

# pdf(sprintf('%s/plot_Xleakage_known_escape_per_condition.pdf',FIGURE_DIR), width=6, height=4)
# print(p)
# dev.off()


# 	p <- ggplot(	haplotype_count_ind_nonPAR, aes(x=gsub(".*__(.*)", "\\1", Sample_ID),y=Pct_leakage_inactiveX_non_escape, col=gsub(".*__(.*)", "\\1", Sample_ID)))
# 	p <- p +  geom_boxplot(notch=TRUE) + scale_color_manual(values=c('NS'='grey','IAV'='red','COV'='blue'))
# 	p <- p + ylab('Pct leakage from inactiveX (WGS phasing Calls - non escape genes)')
# 	p <- p + theme_plot()+ xlab('condition')+ylim(c(0,1))

# pdf(sprintf('%s/plot_Xleakage_non_escape_per_condition.pdf',FIGURE_DIR), width=6, height=4)
# 	print(p)
# 	dev.off()


# haplotype_count_per_cell_nonPAR[!is.na(Hap1_inactive) & !is.na(Hap2_inactive),P_diff:=as.numeric(try(binom.test(Hap1_inactive,Hap1_inactive+Hap2_inactive)$p.value)),by=.(cell_barcode,Sample_ID)]
# haplotype_count_per_cell_nonPAR[P_diff<0.05]



# raw_exp_result[,Gene_class2:=Gene_class]
# raw_exp_result[Gene=='MAP7D2',Gene_class2:='nonPAR_escape']
# raw_exp_result[Gene=='ERCC6L',Gene_class2:='nonPAR_escape']
# raw_exp_result[Gene=='SEPTIN6',Gene_class2:='nonPAR_escape']
# raw_exp_result[Gene=='NKRF',Gene_class2:='nonPAR_escape']

# as.data.table(PBMC_summary)[Gene=='DOCK11'][,mean(minor_allele_ratio)]
# as.data.table(PBMC_summary_noFilter)[Gene=='DOCK11'][,mean(minor_allele_ratio)]



# dir.create(sprintf("%s/call_from_Phasing", FIGURE_DIR), recursive = TRUE, showWarnings = FALSE)

# haplotype_count_per_cell <- merge(haplotype_count_per_cell, LabExMI_celltype, by = "cell_barcode")
# haplotype_count_per_cell[, .(.N, XCI_skew = pmin(mean(scLinaX_inactive == "A"), mean(scLinaX_inactive == "B"))), keyby = .(SampleID, Annotation)][, .(mean(XCI_skew), mean(N)), by = Annotation]
# haplotype_count_per_cell[, .(.N, XCI_skew = pmin(mean(scLinaX_inactive == "A"), mean(scLinaX_inactive == "B")), XCI_dev2 = (mean(scLinaX_inactive == "A") - 0.5)^2 / .N), keyby = .(Sample_ID, Annotation)]

# per_celltype_estimates <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, Xi_count_all = sum(Xi_count_all), total_X = sum(total_X)), keyby = .(celltype, condition)]
# per_celltype_estimates[, Pct_leakage := Xi_count_all / total_X]
# per_celltype_estimates[, lo := binom.test(Xi_count_all, total_X)$conf.int[1], by = .(celltype, condition)]
# per_celltype_estimates[, hi := binom.test(Xi_count_all, total_X)$conf.int[2], by = .(celltype, condition)]
# per_celltype_estimates[, N_mean := mean(N), by = celltype]

# per_lineage_estimates <- haplotype_count_per_cell[total_X > 30 & Pct_leakage_inactiveX_all < .5, .(.N, Xi_count_all = sum(Xi_count_all), total_X = sum(total_X)), keyby = .(lineage, condition)]
# per_lineage_estimates[, Pct_leakage := Xi_count_all / total_X]
# per_lineage_estimates[, lo := binom.test(Xi_count_all, total_X)$conf.int[1], by = .(lineage, condition)]
# per_lineage_estimates[, hi := binom.test(Xi_count_all, total_X)$conf.int[2], by = .(lineage, condition)]

# plotted_celltype <- per_celltype_estimates[N_mean > 20, unique(celltype)]
# RG_Pct <- per_celltype_estimates[N_mean > 20, c(0, max(hi))]
# p <- ggplot()
# # p_betas <- p_betas + geom_hline(aes(yintercept=0),col='lightgrey',linetype=2 )
# # p_betas <- p_betas + geom_pointrange(data=d_betas,aes(x=factor(celltype,celltype_order),y=beta, ymin=beta_low, ymax=beta_high,color=factor(state,names(color_conditions))),position=position_dodge(width=.5),size=.5,fatten =.5)
# # p_betas <- p_betas + scale_color_manual("Condition",values=color_conditions) #c("#66a61e","#7570b3"))
# data_boxes <- data.table(xmin = 1:length(plotted_celltype) - 0.5, xmax = 1:length(plotted_celltype) + 0.5, ymin = (-1 + RG_Pct[1]) * 100, ymax = (1 + RG_Pct[2]) * 100, celltype = names(cell_color)[names(cell_color) %in% plotted_celltype])
# p <- p + geom_rect(data = data_boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = celltype), col = NA, alpha = .2)
# p <- p + geom_pointrange(data = per_celltype_estimates[N_mean > 20, ], position = position_dodge(width = .5), size = .5, aes(x = factor(celltype, names(cell_color)), y = Pct_leakage * 100, ymin = lo * 100, ymax = hi * 100, col = factor(condition, names(cond_color))))
# p <- p + scale_fill_manual("celltype", values = cell_color) + coord_cartesian(xlim = c(1, length(plotted_celltype)), ylim = RG_Pct * 100)
# p <- p + theme_plot(rotate.x = 90) + ylab("Pct transcripts expressed from Xi") + scale_color_manual(values = cond_color) + guides(fill = "none")
# pdf(sprintf("%s/ZZ_Pct_leakage_inactiveX_per_celltype_v2.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()

# p <- ggplot(per_celltype_estimates, aes(x = factor(Annotation, names(cell_color)), y = Pct_leakage * 100, ymin = lo * 100, ymax = hi * 100, col = condition, fill = celltype)) +
#   geom_pointrange(position = position_dodge(width = .5), size = .5)
# p <- p + theme_plot(rotate.x = 90) + ylab("Pct transcripts expressed from Xi") + scale_color_manual(values = cond_color) + scale_fill_manual(values = cell_color)
# pdf(sprintf("%s/ZZ_Pct_leakage_inactiveX_percelltype.pdf", FIGURE_DIR), width = 6, height = 6)
# print(p)
# # dev.off()


# p <- ggplot(haplotype_count_per_cell[total_X >= 10, ], aes(x = Pct_leakage_inactiveX_nonEsc, y = Pct_leakage_inactiveX_Esc, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.1), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + geom_smooth(method = "lm") + ylab("Pct leakage from inactiveX (scLinaX Calls -  known escape genes)")
# p <- p + theme_plot() + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") #+xlim(c(0,1))+ylim(c(0,1))

# pdf(sprintf("%s/QC_plots_XCI/02a_Pct_leakage_inactiveX_Esc_vs_nonEsc.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_Phasing/02b_Pct_leakage_inactiveX_all_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_all, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - all genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,.5))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_Phasing/02c_Pct_leakage_inactiveX_nonEsc_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_nonEsc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ scale_x_continuous(lim=c(0,1)) #
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_Phasing/02d_Pct_leakage_inactiveX_Esc_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_Esc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()


# pdf(sprintf("%s/call_from_Phasing/02d_Pct_leakage_inactiveX_PAR_histogram_bynReads.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Xi_count_PAR / total_PAR, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_X, c(0, 10, 30, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_Phasing/02e_Pct_leakage_inactiveX_nonEsc_histogram_bynRead_nonEsc.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_nonEsc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_nonEsc, c(0, 5, 15, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()

# pdf(sprintf("%s/call_from_Phasing/02f_Pct_leakage_inactiveX_Esc_histogram_bynReads_Esc.pdf", FIGURE_DIR), width = 6, height = 6)
# p <- ggplot(haplotype_count_per_cell, aes(x = Pct_leakage_inactiveX_Esc, fill = condition))
# p <- p + geom_histogram(position = "dodge") + scale_fill_manual(values = cond_color) + facet_grid(rows = vars(cut(total_Esc, c(0, 5, 15, Inf))), scale = "free_y")
# p <- p + xlab("Pct leakage from inactiveX (scLinaX Calls - escape genes)") + ylab("Number of cells")
# p <- p + theme_plot() #+ xlim(c(0,1))
# print(p)
# dev.off()



# # pdf(sprintf('%s/01b_Pct_leakage_inactiveX_Esc_histogram.pdf',FIGURE_DIR), width=6, height=4)
# # p <- ggplot(haplotype_count_per_cell[total_Esc>=10,],aes(x=Pct_leakage_inactiveX_Esc, fill=condition))
# # p <- p + geom_histogram() + scale_fill_manual(values=cond_color)
# # p <- p + geom_smooth(method='lm')+ ylab('Pct leakage from inactiveX (WGS phasing Calls -  known escape genes)')
# # p <- p + theme_plot()+ xlab('Pct leakage from inactiveX (WGS phasing Calls - non escape genes)')+xlim(c(0,1))+ylim(c(0,1))
# # print(p)
# # dev.off()

# p <- ggplot(haplotype_count_perSample, aes(x = IID, y = leakage_all, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90) + xlab("donor") + ylab("average percentage of expression leakage (all genes)")
# pdf(sprintf("%s/call_from_Phasing/03a_Xleakage_all_per_Ind.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()

# p <- ggplot(haplotype_count_perSample, aes(x = factor(condition, names(cond_color)), y = leakage_all, fill = factor(condition, names(cond_color))))
# p <- p + geom_boxplot(notch = TRUE) + scale_fill_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90, lpos = "none") + xlab("condition") + ylab("Average percentage of XCI leakage (all genes)")
# pdf(sprintf("%s/call_from_Phasing/03a_Xleakage_all_per_Ind_condition.pdf", FIGURE_DIR), width = 1.5, height = 3)
# print(p)
# dev.off()

# # leakage_IND=haplotype_count_perSample[leakage_all<0.2,IID]


# p <- ggplot(haplotype_count_perSample, aes(x = IID, y = leakage_nonEsc, col = condition))
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + theme_plot(rotate.x = 90) + xlab("donor") + ylab("average percentage of expression leakage (non escape genes)")
# pdf(sprintf("%s/call_from_Phasing/03a_Xleakage_nonEsc_per_Ind.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# p <- ggplot(haplotype_count_perSample, aes(x = leakage_nonEsc, y = leakage_Esc, col = condition))
# p <- p + geom_abline(slope = 1, yintercept = 0, type = 2) + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color)
# p <- p + geom_smooth(method = "lm") + ylab("Pct leakage from inactiveX (scLinaX Calls -  known escape)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + xlab("Pct leakage from inactiveX (scLinaX Calls - non escape genes)") + xlim(c(0, 1)) + ylim(c(0, 1))
# pdf(sprintf("%s/call_from_Phasing/03b_Xleakage_per_Ind_escape_vs_nonescape.pdf", FIGURE_DIR), width = 6, height = 3.5)
# print(p)
# dev.off()


# perCond_leakage <- melt(haplotype_count_perSample_wide, id.vars = c("IID", "leakage_all_NS"), measure.vars = c("leakage_all_IAV", "leakage_all_COV"))
# perCond_leakage[, condition := gsub("leakage_all_", "", variable)]
# p <- ggplot(perCond_leakage, aes(x = leakage_all_NS, y = value, col = condition)) +
#   geom_abline(yintercept = 0, slope = 1, type = 2)
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color[-1]) + facet_grid(col = vars(factor(condition, names(cond_color)[-1])))
# p <- p + geom_smooth(method = "lm") + xlab("Pct leakage from inactiveX (NS)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + ylab("Pct leakage from inactiveX (stimulated)") + xlim(c(0, .5)) + ylim(c(0, .5))
# pdf(sprintf("%s/call_from_Phasing/03c_Xleakage_per_Ind_NS_vs_STIM.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# perCond_leakage <- melt(haplotype_count_perSample_wide, id.vars = c("IID", "leakage_nonEsc_NS"), measure.vars = c("leakage_nonEsc_IAV", "leakage_nonEsc_COV"))
# perCond_leakage[, condition := gsub("leakage_nonEsc_", "", variable)]
# p <- ggplot(perCond_leakage, aes(x = leakage_nonEsc_NS, y = value, col = condition)) +
#   geom_abline(yintercept = 0, slope = 1, type = 2)
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400) + scale_color_manual(values = cond_color[-1]) + facet_grid(col = vars(factor(condition, names(cond_color)[-1])))
# p <- p + geom_smooth(method = "lm") + xlab("Pct leakage from inactiveX (NS, non escape)") + facet_grid(col = vars(factor(condition, names(cond_color))))
# p <- p + theme_plot() + ylab("Pct leakage from inactiveX (stimulated, non escape)") + xlim(c(0, .5)) + ylim(c(0, .5))
# pdf(sprintf("%s/call_from_Phasing/03c_Xleakage_nonEsc_per_Ind_NS_vs_STIM.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()


# p <- ggplot(haplotype_count_perSample_wide, aes(x = leakage_all_IAV, y = leakage_all_COV)) +
#   geom_abline(yintercept = 0, slope = 1, type = 2)
# p <- p + rasterize(geom_point(alpha = 0.5), dpi = 400)
# p <- p + geom_smooth(method = "lm") + xlab("Pct leakage from inactiveX (IAV)")
# p <- p + theme_plot() + ylab("Pct leakage from inactiveX (COV)") + xlim(c(0, .5)) + ylim(c(0, .5))
# pdf(sprintf("%s/call_from_Phasing/03c_Xleakage_per_Ind_IAV_vs_COV.pdf", FIGURE_DIR), width = 6, height = 4)
# print(p)
# dev.off()
