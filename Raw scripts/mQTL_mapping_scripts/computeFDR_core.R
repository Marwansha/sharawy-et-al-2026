# 6a_computeFDR_core.R

############### @ START SCRIPT
options(stringsAsFactors = FALSE, max.print = 9999, width = 300, datatable.fread.input.cmd.message = FALSE)
.libPaths("/pasteur/helix/projects/evo_immuno_pop/single_cell/resources/R_libs/4.1.0")

suppressMessages(library(data.table))
suppressMessages(library(dplyr))
suppressMessages(library(tictoc))

#SUMSTATS_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/19_eqtl_outputs/RUN1_expression_all_celltypes_and_conditions_finemapping200kb/B.cells__COV/"
#BESTP_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/19_eqtl_outputs/RUN1_expression_all_celltypes_and_conditions/B.cells__COV/bestP_perFeature/"
#OUT_DIR <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/19_eqtl_outputs/RUN1_expression_all_celltypes_and_conditions_eQTL_lists/"


# define default values
USE_SUSIE <- TRUE
STRAT_BY_DIST <- FALSE
STRAT_BY_NEFF <- FALSE
REPORT_ALL_COMPONENTS <- FALSE
myASSOC <- "eQTL"
cmd <- commandArgs()
print(cmd)
for (i in seq_along(cmd)) {
  if (cmd[i] == "--summary_stat_dir" || cmd[i] == "-s") {
    SUMSTATS_DIR <- cmd[i + 1]
  } # directory where to look for summary stat files
  if (cmd[i] == "--bestP_dir" || cmd[i] == "-b") {
    BESTP_DIR <- cmd[i + 1]
  } # directory where to look for bestP_per_feature files
  if (cmd[i] == "--output_dir" || cmd[i] == "-o") {
    OUT_DIR <- cmd[i + 1]
  } # directory where the output should be written (will be created if needed)
  if (cmd[i] == "--use_susie" || cmd[i] == "-u") {
    USE_SUSIE <- cmd[i + 1]
  } # should multiple eQTL per gene be allowed for FDR calculations (default: TRUE)
  if (cmd[i] == "--strat_by_dist" || cmd[i] == "-d") {
    STRAT_BY_DIST <- cmd[i + 1]
  } # should FDR be stratified by distance (bins 0-10kn, 10-50kb, 50-100kb, 100-200kb, default: TRUE)
  if (cmd[i] == "--strat_by_Neff" || cmd[i] == "-n") {
    STRAT_BY_NEFF <- cmd[i + 1]
  } # should FDR be stratified by effective number of SNPs in the window (bins : 0-50, 50-100, 100-200,200-500,>500, default: TRUE)
  if (cmd[i] == "--all" || cmd[i] == "-a") {
    REPORT_ALL_COMPONENTS <- cmd[i + 1]
  } # should we output all susie components wthat converged and with lbf>3, or only the "official" susie credible sets. (default: FALSE)
  if (cmd[i] == "--type" || cmd[i] == "-t") {
    myASSOC <- cmd[i + 1]
  }
  if (any(cmd == "--help" | cmd == "-h")) {
    usage()
    quit(save = "no", status = 0)
  }
}

cis_dist_thresholds <- c(0, 1e4, 5e4, 1e5, Inf)
Neff_thresholds <- c(0, 50, 100, 200, 500, Inf)

# list summary stats files
sumStats_FILES <- list.files(SUMSTATS_DIR, full.names = TRUE, recursive = FALSE, pattern = ".txt.gz")
# list bestP-value files
bestP_FILES <- list.files(BESTP_DIR, full.names = TRUE, recursive = TRUE, pattern = "bestP_perFeature.txt.gz")
# exclude donors.txt from best Pvalues files
bestP_FILES <- bestP_FILES[!grepl("donors.txt.gz", bestP_FILES)]

dir.create(sprintf("%s/Neff_features", OUT_DIR), recursive = TRUE)
if (USE_SUSIE) {
  dir.create(sprintf("%s/FDR_estimates/SuSiE", OUT_DIR), recursive = TRUE)
  if (REPORT_ALL_COMPONENTS) {
    dir.create(sprintf("%s/CredibleSets/SuSiE_95_all", OUT_DIR), recursive = TRUE)
    dir.create(sprintf("%s/IndexSNPs/SuSiE_all", OUT_DIR), recursive = TRUE)
  } else {
    dir.create(sprintf("%s/CredibleSets/SuSiE_95_highPurity", OUT_DIR), recursive = TRUE)
    dir.create(sprintf("%s/IndexSNPs/SuSiE_highPurity", OUT_DIR), recursive = TRUE)
  }
} else {
  dir.create(sprintf("%s/FDR_estimates/bestP", OUT_DIR), recursive = TRUE)
  dir.create(sprintf("%s/IndexSNPs/bestP", OUT_DIR), recursive = TRUE)
}

############################################################
###### process all chromosomes to identify best SNPs  ######
############################################################
tic("reading bestP files")
bestP_list <- list()
for (i_file in seq_along(bestP_FILES)) {
  cat("reading file", i_file, "/", length(bestP_FILES), "\n")
  bestP_list[[i_file]] <- fread(bestP_FILES[i_file])
}
bestP_list <- rbindlist(bestP_list)
toc()

tic("reading SumStats files")
SumStats_list <- list()
for (i_file in seq_along(sumStats_FILES)) {
  cat("reading file", i_file, "/", length(sumStats_FILES), "\n")
  SumStats_list[[i_file]] <- fread(sumStats_FILES[i_file])
  SumStats_list[[i_file]][, perm := grepl("perm", sumStats_FILES[i_file])]
  SumStats_list[[i_file]][, perm := as.numeric(perm)]
}
SumStats_list <- rbindlist(SumStats_list)
toc()

myCOND <- SumStats_list[, unique(condition)]
myCELLTYPE <- SumStats_list[, unique(celltype)]
myPOP <- "ALL"
mySETUP <- paste(myASSOC, myCELLTYPE, myCOND, myPOP, sep = "_")

tic("estimate Neff per feature & condition")
bestP_list[, E := mean(pvalue[perm != "0"]), by = .(featureID, celltype, condition, population)]
bestP_list[, Neff_moments := 1 / E - 1, by = .(featureID, celltype, condition, population)]
get_Neff_ML <- function(pvalue) {
  minuslogL <- function(Neff) {
    sum(-dbeta(pvalue, 1, Neff, log = TRUE))
  }
  Neff <- try(optimize(minuslogL, interval = c(0, 10000))$minimum)
  if (class(Neff) == "try-error") {
    Neff <- NA
  }
  return(as.numeric(Neff))
}
bestP_list[, Neff_ML := get_Neff_ML(pvalue[perm != "0"]), by = .(featureID, celltype, condition, population)]
Neff_features <- bestP_list[perm == 0, .(featureID, celltype, condition, population, Neff_ML, Neff_moments)]
fwrite(Neff_features, file = sprintf("%s/Neff_features/Neff_features__%s.txt.gz", OUT_DIR, mySETUP), sep = "\t")
toc()

tic("compare observed and permuted to estimate FDR")
# move non converged to the end for observed and permuted to minimize their impact
if (USE_SUSIE) {
  SumStats_list[converged == FALSE, lbf_top_component := 0]
  best_predictors_only <- unique(SumStats_list[rank_top_component == 1, ], by = c("featureID", "top_component", "perm"))
} else {
  best_predictors_only <- unique(SumStats_list[order(-abs(zval)), ], by = c("featureID", "perm"))
}
QTL_zval <- merge(best_predictors_only, Neff_features[, .(featureID, celltype, condition, population, Neff = Neff_ML)], by = c("celltype", "condition", "population", "featureID"))

if (USE_SUSIE) {
  QTL_zval <- QTL_zval[order(-abs(lbf_top_component)), ]
} else {
  QTL_zval <- QTL_zval[order(-abs(zval)), ]
}

if (STRAT_BY_DIST == TRUE) {
  QTL_zval[, dist_bin := cut(CisDist, cis_dist_thresholds, labels = c("0-10kb", "10-50kb", "50-100kb", ">100kb"), include.lowest = TRUE)]
} else {
  QTL_zval[, dist_bin := "any"]
}
c(0, 50, 100, 200, 500, Inf)
if (STRAT_BY_NEFF == TRUE) {
  QTL_zval[, Neff_bin := cut(Neff, Neff_thresholds, labels = c("0-50", "50-100", "100-200", "200-500", ">500"), include.lowest = TRUE)]
} else {
  QTL_zval[, Neff_bin := "any"]
}


QTL_zval[, Nb_FP := cumsum(perm > 0) / length(setdiff(perm, 0)), keyby = .(dist_bin, Neff_bin)]
QTL_zval[, Nb_Pos := cumsum(perm == 0), keyby = .(dist_bin, Neff_bin)]
QTL_zval[, FDR := pmin(rev(cummin(rev(Nb_FP / Nb_Pos))), 1), keyby = .(dist_bin, Neff_bin)]

# QTL_zval[perm == 0 & FDR < .05, min(abs(zval)), keyby = .(dist_bin, Neff_bin)]

# print( QTL_zval[perm == 0 & FDR < .05 & credible_set!='' , .(.N,length(unique(featureID)),length(unique(paste(featureID,top_component))))])
# print( QTL_zval[perm == 0 & FDR < .05 & lbf_top_component>3, .(.N,length(unique(featureID)),length(unique(paste(featureID,top_component))))])
# print( QTL_zval[perm == 0 & FDR < .05, .(.N,length(unique(featureID)),length(unique(paste(featureID,top_component))))])

# print( QTL_zval[perm == 0 & FDR < .01 & credible_set!='' , .(.N,length(unique(featureID)),length(unique(paste(featureID,top_component))))])
# print( QTL_zval[perm == 0 & FDR < .01 & lbf_top_component>3, .(.N,length(unique(featureID)),length(unique(paste(featureID,top_component))))])
# print( QTL_zval[perm == 0 & FDR < .01, .(.N,length(unique(featureID)),length(unique(paste(featureID,top_component))))])


cat(QTL_zval[perm == 0 & FDR < .05, .N], myASSOC, "at 5% FDR")
if (USE_SUSIE) {
  fwrite(QTL_zval[perm == 0, ], file = sprintf("%s/FDR_estimates/SuSiE/FDR_estimates__%s.txt", OUT_DIR, mySETUP), sep = "\t")
  SumStats_list[, FDR :=  QTL_zval[, FDR][match(paste(featureID, top_component, perm), QTL_zval[,  paste(featureID,top_component,perm)])]]
} else {
  fwrite(QTL_zval[perm == 0, ], file = sprintf("%s/FDR_estimates/bestP/FDR_estimates__%s.txt", OUT_DIR, mySETUP), sep = "\t")
  SumStats_list[, FDR :=  QTL_zval[, FDR][match(paste(featureID,perm), QTL_zval[, paste(featureID,perm)])]]
  }


if (USE_SUSIE) {
  if (REPORT_ALL_COMPONENTS) {
    # extract credible sets
    credible_sets <- SumStats_list[minCSlevel_top_component < .95 & perm == 0, ]
    credible_sets[, total_CS_probability:= sum(pip_top_component), keyby = .(featureID, top_component)]
    fwrite(credible_sets, file = sprintf("%s/CredibleSets/SuSiE_95_all/CredibleSets_allComponents__%s.txt.gz", OUT_DIR, mySETUP), sep = "\t")
    # extract index SNPs
    index_SNPs <- SumStats_list[rank_top_component == 1 & perm == 0, ][order(-abs(lbf_top_component)), ]
    fwrite(index_SNPs, file = sprintf("%s/IndexSNPs/SuSiE_all/IndexSNPs_allCS__%s.txt.gz", OUT_DIR, mySETUP), sep = "\t")
  } else {
    # extract credible sets
    credible_sets <- SumStats_list[credible_set != "" & minCSlevel_top_component < .95 & perm == 0, ]
    credible_sets[, total_CS_probability:= sum(pip_top_component), keyby = .(featureID, top_component)]
    fwrite(credible_sets, file = sprintf("%s/CredibleSets/SuSiE_95_highPurity/CredibleSets__%s.txt.gz", OUT_DIR, mySETUP), sep = "\t")
    # extract index SNPs
    index_SNPs <- SumStats_list[credible_set != "" & perm == 0 & rank_top_component == 1, ][order(-abs(lbf_top_component)), ]
    index_SNPs <- unique(index_SNPs, by = c("featureID"))
    fwrite(index_SNPs, file = sprintf("%s/IndexSNPs/SuSiE_highPurity/IndexSNPs__%s.txt.gz", OUT_DIR, mySETUP), sep = "\t")
  }
} else {
  index_SNPs <- SumStats_list[perm == 0, ][order(-abs(zval)), ]
  index_SNPs <- unique(index_SNPs, by = c("featureID"))
  fwrite(index_SNPs, file = sprintf("%s/IndexSNPs/bestP/IndexSNPs__%s.txt.gz", OUT_DIR, mySETUP), sep = "\t")
}
toc()

cat("All Done!\n")
