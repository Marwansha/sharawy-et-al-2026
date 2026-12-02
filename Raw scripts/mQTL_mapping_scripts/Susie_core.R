# 5a_Susie_core.R

############### @ START SCRIPT
options(stringsAsFactors = FALSE, max.print = 9999, width = 300, datatable.fread.input.cmd.message = FALSE)
.libPaths("/pasteur/helix/projects/evo_immuno_pop/single_cell/resources/R_libs/4.1.0")

# define default values
TEST <- FALSE
CIS_DIST <- 2e5
SUSIE_COVERAGE <- 0.95
myASSOC <- "eQTL"
N_PRED_MAX <- 10
MIN_NB_IN_WINDOW <- 50
RUN_ID <- "test_run" # <<<<update when rerunning to generate files in a separate folder >>>>

cmd <- commandArgs()
usage <- function() {
  cat("Usage:\n")
  cat("--predictor_file | -p : Predictor matrix file in zipped .tsv format\n")
  cat("--predictor_map | -m : Predictor annotation in bed format\n")
  cat("--summary_stats_file | -s : Summary statistics file from FineMapping\n")
  cat("--donor_file | -d : Donor file\n")
  cat("--output_dir | -o : Output directory\n")
  cat("--run_id | -u : Unique ID of the run\n")
  cat("--test | -s : Run on a small subset of features to test code\n")
  cat("--cis_dist | -c : Distance in cis to consider in the analysis, default: 2e5\n")
  cat("--min_nb_in_window | -w : Minimum number of predictors (eg. SNPs) in the fine mapping window\n")
  cat("--susie_coverage | -v : Coverage of the fine mapping set in the susieR fine mapping output\n")
  cat("--n_pred_max | -n : Maximum number of predictors to look for in each feature\n")
  cat("--type | -t : Type of association (eQTL, caQTL, reQTL, rcaQTL, eaR, raR, ...), used for naming output files\n")
  cat("--help | -h : Print this usage information\n")
}

for (i in seq_len(length(cmd))) {
  if (cmd[i] == "--predictor_file" || cmd[i] == "-p") {
    PREDICTOR_FILE <- cmd[i + 1]
  }
  if (cmd[i] == "--predictor_map" || cmd[i] == "-m") {
    PREDICTOR_MAP <- cmd[i + 1]
  }
  if (cmd[i] == "--summary_stats_file" || cmd[i] == "-s") {
    SUMMARY_STATS_FILE <- cmd[i + 1]
  }
  if (cmd[i] == "--donor_file" || cmd[i] == "-d") {
    DONOR_FILE <- cmd[i + 1]
  }
  if (cmd[i] == "--output_dir" || cmd[i] == "-o") {
    OUTPUT_DIR <- cmd[i + 1]
  }
  if (cmd[i] == "--run_id" || cmd[i] == "-u") {
    RUN_ID <- cmd[i + 1]
  }
  if (cmd[i] == "--test" || cmd[i] == "-s") {
    TEST <- as.logical(cmd[i + 1])
  }
  if (cmd[i] == "--cis_dist" || cmd[i] == "-c") {
    CIS_DIST <- as.numeric(cmd[i + 1])
    CIS_DIST_TEXT <- ifelse(CIS_DIST < 1e6, paste0(CIS_DIST / 1000, "kb"), paste0(CIS_DIST / 1e6, "Mb"))
  }
  if (cmd[i] == "--min_nb_in_window" || cmd[i] == "-w") {
    MIN_NB_IN_WINDOW <- as.numeric(cmd[i + 1])
  }
  if (cmd[i] == "--susie_coverage" || cmd[i] == "-v") {
    SUSIE_COVERAGE <- as.numeric(cmd[i + 1])
  }
  if (cmd[i] == "--n_pred_max" || cmd[i] == "-n") {
    N_PRED_MAX <- as.numeric(cmd[i + 1])
  }
  if (cmd[i] == "--type" || cmd[i] == "-t") {
    myASSOC <- cmd[i + 1]
  }
  if (any(cmd == "--help" | cmd == "-h")) {
    usage()
    quit(save = "no", status = 0)
  }
}

#### make a few QC to check consistency of inputs

suppressMessages(library(dplyr))
suppressMessages(library(data.table))
suppressMessages(require(susieR))
suppressMessages(library(tictoc))
# suppressMessages(library(rtracklayer))

seqLevels_UCSC <- c("chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY")

##################################################
##### load predictor data (eg. SNP)          #####
##################################################

tic("loading predictor data (eg. SNP)")
# PREDICTOR_FILE <- sprintf("%s/predictors/predictors__chr22.tsv.gz",INPUT_DIR)
# PREDICTOR_MAP <- sprintf("%s/predictors/predictors__SNPannot__chr22.bed",INPUT_DIR)
predictors <- fread(file = PREDICTOR_FILE)
predictor_annot <- fread(file = PREDICTOR_MAP)
# quality check
if (nrow(predictors) != nrow(predictor_annot)) {
  stop("number of rows in predictor file and annotation file do not match")
}
rownames(predictors) <- predictor_annot$name
# extract job parameters from input summary stats
CHR <- unique(predictor_annot$chr)
CHR_num <- match(CHR, seqLevels_UCSC)

if (grepl("R$", myASSOC)) {
  predictor_name <- "region"
} else {
  predictor_name <- "snps"
}
toc()

tic("loading donor file")
#DONOR_FILE <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/19_eqtl_outputs/RUN1_expression_all_lineage/CD4.cells__COV/bestP_perFeature/perm0/donors.txt.gz"
#
# DONOR_FILE <- sprintf("%s/%s/%s__%s/bestP_perFeature/perm%s/donors.txt.gz", WORK_DIR, RUN_ID, myCELLTYPE, myCOND, PERM), sep = "\t")
# DONOR_FILE = sprintf("%s/covariates/covariates_expr_NS_Progenitors.tsv",INPUT_DIR)
# TODO: write donor files for each perm and read this file instead of covariates
donor_IDs <- fread(file = DONOR_FILE)
donor_IDs <- donor_IDs[donorID %chin% colnames(predictors), .(donorID)] # remove once donor files are written for each perm
toc()


tic("loading summary stats (eg. eQTL)")

# RUN_ID="RUN1_expression_all_celltypes_and_conditions"
# myASSOC="eQTL"
# myPOP="ALL"
# myCELLTYPE="B.cells"
# myCOND="COV"
# SUMMARY_STATS_FILE= sprintf("%s/results/19_eqtl_outputs/%s/%s__%s/%s_%s_%s_assoc.txt.gz", PROJECT_DIR,RUN_ID,myCELLTYPE,myCOND,myASSOC,myPOP,CHR)

SumStats <- try(fread(file = SUMMARY_STATS_FILE))
if (any(class(SumStats) == "try-error")) {
  cat("error", myCELLTYPE, myCOND, CHR)
  SumStats <- NULL
} else {
  SumStats <- as.data.table(SumStats)[CisDist < CIS_DIST, ]
}
SumStats[, zval := sign(beta) * abs(qnorm(pvalue / 2))]
# extract job parameters from input summary stats
myCELLTYPE <- unique(SumStats$celltype)
myCOND <- unique(SumStats$condition)
myPOP <- "ALL"
toc()

cat("\n\n\n", CHR, "-", myCELLTYPE, "-", myCOND, "-", myPOP, "\n\n")
dir.create(sprintf("%s/%s_finemapping%s/%s__%s/SuSiE", OUTPUT_DIR, RUN_ID, CIS_DIST_TEXT, myCELLTYPE, myCOND), showWarnings = FALSE, recursive = TRUE)

# susie.method <- function(zval, R, n) {
#   #  zval=sign(beta)*abs(qnorm(pval/2))
#   fitted_rss <- susie_rss(zval, R, L = N_EQTL_MAX, niter = 200, n = n, coverage=SUSIE_COVERAGE)
#   fitted_rss
# }

################################### run susie on all features
feature_List <- unique(SumStats[, featureID])
if (TEST) {
  N <- min(10, length(feature_List))
} else {
  N <- length(feature_List)
}

donor_IDs[, population := "ALL"]

# average time with 200kb : ~3-4s per feature
counter <- 0
for (FEATURE in feature_List[seq_len(N)]) {
  counter <- counter + 1
  # FEATURE=unique(SumStats[,featureID])[i]
  tic(paste(counter, "/", N, ":", FEATURE, "\n"))
  predictors_list <- SumStats[featureID == FEATURE, get(predictor_name)]
  # remove predictors for which genotype is missing
  predictors_list <- predictors_list[predictors_list %chin% predictor_annot$name]

  if (length(predictors_list) > MIN_NB_IN_WINDOW) {
    predictors <- predictors[, mget(donor_IDs$donorID)]

    if (length(unique(donor_IDs[, population])) > 1) {
      POPadjusted_predictors <- t(apply(as.matrix(predictors), 1, function(trait) {
        DT <- data.table(trait, population = donor_IDs[, population])
        lm(trait ~ population, data = DT)$res
      }))
      rownames(POPadjusted_predictors) <- predictor_annot$name
    } else {
      POPadjusted_predictors <- as.matrix(predictors)
      rownames(POPadjusted_predictors) <- predictor_annot$name
    }

    R <- cor(t(POPadjusted_predictors)[, predictors_list], use = "p")
    N_IND_POP <- donor_IDs[, length(unique(donorID))]
    # fine map eQTL for observed data
    susie.obj <- susie_rss(SumStats[featureID == FEATURE, zval], R, coverage = SUSIE_COVERAGE, n = N_IND_POP, L = N_PRED_MAX, niter = 200)
    if (grepl("perm", tolower(SUMMARY_STATS_FILE))) {newsuff <- "permuted"} 
    else {newsuff <- ""}
    if (newsuff != "permuted") saveRDS(susie.obj, file = sprintf("%s/%s_finemapping%s/%s__%s/SuSiE/SuSiE_output_%s_%s.RDS", OUTPUT_DIR, RUN_ID, CIS_DIST_TEXT, myCELLTYPE, myCOND, FEATURE, newsuff))

    CSlist <- susie.obj$sets$cs
    SumStats[featureID == FEATURE, credible_set := ""]
    for (i in seq_along(CSlist)) {
      SumStats[featureID == FEATURE & get(predictor_name) %in% predictors_list[CSlist[[i]]], credible_set := names(CSlist)[i]]
    }
    # keep top component for each SNP
    SumStats[featureID == FEATURE, top_component := apply(susie.obj$alpha, 2, which.max)]
    ### compute rank of each SNP on top component and cumulative probability for each SNP (to define 95% CI for each component)
    # rank SNPs by decreasing alpha (PIP) in each component
    rank_mat <- apply(-susie.obj$alpha, 1, rank, ties.method = "random")
    # for SNP with the k_th highest PIP, compute cumulative_PIP_k = sum_i=1..k { alpha_(i) }
    sorted_cumulative_PIP <- apply(susie.obj$alpha, 1, function(x) {
      c(0, -cumsum(sort(-x))[-length(x)])
    })
    # reorder to have cumulative_PIP associated to each SNP with the original order
    cumulative_PIP <- sorted_cumulative_PIP
    for (j in seq_len(ncol(sorted_cumulative_PIP))) {
      cumulative_PIP[, j] <- sorted_cumulative_PIP[rank_mat[, j], j]
    }
    SumStats[featureID == FEATURE, rank_top_component := rank_mat[as.matrix(SumStats[featureID == FEATURE, .(seq_len(.N), top_component)])]]
    SumStats[featureID == FEATURE, minCSlevel_top_component := cumulative_PIP[as.matrix(SumStats[featureID == FEATURE, .(seq_len(.N), top_component)])]]
    SumStats[featureID == FEATURE, pip_top_component := susie.obj$alpha[as.matrix(SumStats[featureID == FEATURE, .(top_component, seq_len(.N))])]]
    SumStats[featureID == FEATURE, lbf_top_component := susie.obj$lbf[top_component]]
    SumStats[featureID == FEATURE, converged := rep(susie.obj$converged, .N)]
  } else {
    # for observed data
    SumStats[featureID == FEATURE, minCSlevel_top_component := NA]
    SumStats[featureID == FEATURE, pip_top_component := NA]
    SumStats[featureID == FEATURE, lbf_top_component := NA]
    SumStats[featureID == FEATURE, converged := FALSE]
  }
  toc()
  # fine map eQTL for permuted data
}
converged <- SumStats[, .(converged = any(converged)), by = featureID]
print(converged[, paste("FineMapping converged for", sum(converged, na.rm = TRUE), "/", sum(!is.na(converged)), "features")])

if (grepl("perm", tolower(SUMMARY_STATS_FILE))) {
  SUFFIX <- "_permuted"
} else {
  SUFFIX <- ""
}

fwrite(SumStats, file = sprintf("%s/%s_finemapping%s/%s__%s/%s_%s_chr%s_assoc%s_finemapped.txt.gz", OUTPUT_DIR, RUN_ID, CIS_DIST_TEXT, myCELLTYPE, myCOND, myASSOC, myPOP, CHR_num, SUFFIX), sep = "\t")
