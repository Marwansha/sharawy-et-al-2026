# 4a_MatrixEQTL_core.R

############### @ START SCRIPT
options(stringsAsFactors = FALSE, max.print = 9999, width = 300, datatable.fread.input.cmd.message = FALSE)
.libPaths("/pasteur/helix/projects/evo_immuno_pop/single_cell/resources/R_libs/4.1.0")

suppressMessages(library(dplyr))
suppressMessages(library(data.table))
suppressMessages(library(MatrixEQTL))
suppressMessages(library(tictoc))


##### define default values
#DRIVE <- "/pasteur/helix/projects/LabExMI"
#INPUT_DIR <- sprintf("%s/singleCell/V3/scRNA_NS_IAV_COV/results/18_eqtl_inputs", DRIVE)
# OUTPUT_DIR <- sprintf("%s/single_cell/V3/scRNA_NS_IAV_COV/results/19_eqtl_outputs", DRIVE)

TEST <- FALSE # if true, run on a small susbet of SNPs to test code
RUN_ID <- "test_run" # <<<<update when rerunning to generate files in a separate folder >>>>
CIS_DIST <- 2e5 # Distance in Cis to consider in the analysis.
PV_CIS <- 1 # min P-value in cis to report a variant
PERM <- 0 # number of the permutation (0 for non permutation, default: 0)
myPOP <- "ALL" # TODO : implement population specific eQTL mapping
myASSOC <- "eQTL" # type of association (caQTL, eQTL, reQTL, rcaQTL, eaR, raR, ...) (used for naming output files. snps gets renamed to region if it ends with "R")


cmd <- commandArgs()
usage <- function() {
  cat("Usage:\n")
  cat("--perm | -r : Number of the permutation (0 for non permutation, default: 0)\n")
  cat("--dist | -d : Distance in Cis to consider in the analysis, default: 2e5\n")
  cat("--pvalue | -v : Min P-value in cis to report an association, default 1\n")
  cat("--feature_file | -f : Feature matrix file in zipped .tsv format\n")
  cat("--feature_annot | -a : Feature annotation in bed format\n")
  cat("--predictor_file | -x : Predictor matrix file in zipped .tsv format\n")
  cat("--predictor_map | -m : Predictor annotation in bed format\n")
  cat("--covariate_file | -v : File containing covariates for eQTL mapping\n")
  cat("--output_dir | -o : Output directory\n")
  cat("--run_id | -u : Unique ID of the run\n")
  cat("--test | -t : Run on a small subset of SNPs to test code\n")
  cat("--population | -p : Population specific eQTL mapping\n")
  cat("--type | -y : type of association (caQTL, eQTL, reQTL, rcaQTL, eaR, raR, ...) (used for naming output files. snps gets renamed to region if it ends with \"R\")\n") # TODO : implement population specific eQTL mapping\n")
  cat("--help | -h : Print this usage information\n")
}

for (i in seq_len(length(cmd))) {
  if (cmd[i] == "--perm" || cmd[i] == "-r") {
    PERM <- cmd[i + 1]
  }
  if (cmd[i] == "--dist" || cmd[i] == "-d") {
    CIS_DIST <- as.numeric(cmd[i + 1])
  }
  if (cmd[i] == "--pvalue" || cmd[i] == "-v") {
    PV_CIS <- as.numeric(cmd[i + 1])
  }
  if (cmd[i] == "--feature_file" || cmd[i] == "-f") {
    FEATURE_FILE <- cmd[i + 1]
  }
  if (cmd[i] == "--feature_annot" || cmd[i] == "-a") {
    FEATURE_ANNOT <- cmd[i + 1]
  }
  if (cmd[i] == "--predictor_file" || cmd[i] == "-x") {
    PREDICTOR_FILE <- cmd[i + 1]
  }
  if (cmd[i] == "--predictor_map" || cmd[i] == "-m") {
    PREDICTOR_MAP <- cmd[i + 1]
  }
  if (cmd[i] == "--covariate_file" || cmd[i] == "-v") {
    COVARIATE_FILE <- cmd[i + 1]
  }
  if (cmd[i] == "--output_dir" || cmd[i] == "-o") {
    OUTPUT_DIR <- cmd[i + 1]
  }
  if (cmd[i] == "--run_id" || cmd[i] == "-u") {
    RUN_ID <- cmd[i + 1]
  }
  if (cmd[i] == "--test" || cmd[i] == "-t") {
    TEST <- cmd[i + 1]
  }
  if (cmd[i] == "--population" || cmd[i] == "-p") {
    myPOP <- cmd[i + 1]
  }
  if (cmd[i] == "--type" || cmd[i] == "-y") {
    myASSOC <- cmd[i + 1]
  }
  if (cmd[i] == "--help" || cmd[i] == "-h") {
    usage()
    quit(save = "no", status = 0)
  }
}


############### @ START SCRIPT

seqLevels_UCSC <- c("chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY")


##################################################
##### load predictor data (eg. SNP)          #####
##################################################

tic("loading predictor data (eg. SNP)")

predictors <- fread(file = PREDICTOR_FILE)
predictor_annot <- fread(file = PREDICTOR_MAP)

if (nrow(predictors) != nrow(predictor_annot)) {
  stop("number of rows in predictor file and annotation file do not match")
}
rownames(predictors) <- predictor_annot$name
CHR <- unique(predictor_annot$chr)
CHR_num <- match(CHR, seqLevels_UCSC)
toc()

##################################################
##### load feature data (eg. expression)     #####
##################################################

tic("loading batch-adjusted CPM data")

features <- fread(file = FEATURE_FILE)
feature_annot <- fread(file = "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/18_eqtl_inputs/0_expression_data/gene_annotation.csv")

setnames(feature_annot, "gene_name", "featureID")
# quality check
if (!all(features$featureID %chin% feature_annot$featureID)) {
  stop("featureIDs do not match between FEATURE_FILE and feature_annot")
}
shared_features <- intersect(features$featureID, feature_annot$featureID)
features <- features[features$featureID %chin% shared_features, ]
feature_annot <- feature_annot[feature_annot$featureID %chin% shared_features, ]
toc()





###################
myCELLTYPE <- unique(features$celltype)
myCOND <- unique(features$condition)

# Define RUN NAME
# RUN_NAME <- sprintf("%s_%s%s_%s%s_%s", myCELLTYPE, myCOND, RUN_LOGFC, gsub(sprintf("^%s_%s", CELLTYPE, myCOND), "", COV_RUN_NAME), RUN_CELLPROP, RUN_ID)

# create output directories
dir.create(sprintf("%s/%s/%s__%s/bestP_perFeature/perm%s", OUTPUT_DIR, RUN_ID, myCELLTYPE, myCOND, PERM), recursive = TRUE)



donors_IDs_features <- unique(features$wgs_ID)
donors_IDs_predictors <- unique(colnames(predictors))
donors_IDs_common <- intersect(donors_IDs_features, donors_IDs_predictors)
# intersect with covariates
print(length(donors_IDs_common))

# subset predictors, features and covariates to common donors
predictors <- predictors[, mget(donors_IDs_common)]

rownames(predictors) <- predictor_annot$name
features <- features[wgs_ID %chin% donors_IDs_common, ]


tic("generate feature matrix file and ranktransform it")

feature_mat <- dcast(features, featureID ~ wgs_ID, value.var = "logCPM")

feature_annot <- feature_annot[order(chr, start), .(featureID, chr, start, end)]
feature_to_use <- feature_annot$featureID
feature_mat <- feature_mat[match(feature_to_use, feature_mat$featureID), mget(donors_IDs_common)]
# ranktransform gene expression data
rankTransform <- function(x) {
  require(DescTools)
  notNA <- which(!is.na(x))
  percentile <- rank(x[notNA], ties.method = "random", na.last = NA) / (length(x) + 1)
  mean_level <- mean(DescTools::Winsorize(x[notNA]))
  sd_level <- sd(DescTools::Winsorize(x[notNA]))
  x[notNA] <- qnorm(percentile, mean_level, sd_level)
  x
}

set.seed(123)



feature_mat <- t(apply(feature_mat, 1, rankTransform))
rownames(feature_mat) <- feature_to_use

toc()
drop_cols <- c("donorID", "genotype_id", "sample_id", "population", 
               "AS", "SMOKING", "logCPM", "featureID", "run", "celltype", 
               "condition", "optimal_n", "wgs_PC1","wgs_PC2","WGS_PC1","WGS_PC2")

                                
covariates <- features[!duplicated(wgs_ID), ]
cov_ids <- covariates$wgs_ID
covariates <- covariates[, .SD, .SDcols = setdiff(names(features), drop_cols)]

# Read the PCA data file and rename columns as needed
new_pc1 <- fread("/pasteur/helix/projects/LabExMI/wgs_association/Analysis/raw_data/covariates/MI/genotypepca.txt")
setnames(new_pc1, c("SampleID", "WGS_PC1", "WGS_PC2"))

# Merge covariates with the new PCA data
relevant_pc1 <- new_pc1[, .(SampleID, WGS_PC1, WGS_PC2)]
covariates <- merge(covariates, relevant_pc1, by.x = "wgs_ID", by.y = "SampleID", all.x = TRUE)
# 
row.names(covariates) <- covariates$wgs_ID
covariates$wgs_ID <- NULL

covariate_mat <- model.matrix(~ 1 + ., covariates)[, -1]
transp_cov_mat <- t(covariate_mat[donors_IDs_common, ])


donors_IDs <- data.table(donorID = donors_IDs_common)

#donors_IDs <- Covariates[match(donors_IDs_common, Covariates$donorID), .(donorID)]

########################################################################
## 										Genes by Pop - Standard - Cis 									##
########################################################################

RESCIS <- list()
QTL_pvalues <- list()
tim <- Sys.time()


# permute predictors (within population)
if (PERM > 0) {
  set.seed(PERM)
  donors_IDs[, donorID := sample(donorID)]
}
fwrite(donors_IDs, file = sprintf("%s/%s/%s__%s/bestP_perFeature/perm%s/donors.txt.gz", OUTPUT_DIR, RUN_ID, myCELLTYPE, myCOND, PERM), sep = "\t")

# downsample for testing
nPRED <- predictors[, .N]
if (TEST) {
  wPRED <- seq_len(min(10000, nPRED)) # downsample to test on first 10000
} else {
  wPRED <- seq_len(nPRED)
}

# apply permutation and downsampling

predictors <- as.matrix(predictors[wPRED, mget(donors_IDs$donorID)])
predictor_annot <- predictor_annot[wPRED, c("name", "chr", "start", "end")]
rownames(predictors) <- predictor_annot$name

# format for MatrixeQTL
Predictor_Mat <- SlicedData$new()
Predictor_Mat$CreateFromMatrix(predictors)
Predictor_Mat$ResliceCombined(sliceSize = 5000)
show(Predictor_Mat)

Feature_Mat <- SlicedData$new()
Feature_Mat$CreateFromMatrix(feature_mat)
Feature_Mat$ResliceCombined(sliceSize = 5000)
show(Feature_Mat)


#transp_cov_mat <- t(covariate_mat[donors_IDs_common, ])
Cov_Mat <- SlicedData$new()
Cov_Mat$CreateFromMatrix(transp_cov_mat)

show(Cov_Mat)

# run MatrixeQTL
res <- Matrix_eQTL_main(Predictor_Mat,
  Feature_Mat,
  Cov_Mat,
  output_file_name = NULL,
  pvOutputThreshold = 0,
  output_file_name.cis = NULL,
  pvOutputThreshold.cis = PV_CIS,
  cisDist = CIS_DIST,
  snpspos = predictor_annot[, -"end"],
  genepos = feature_annot,
  min.pv.by.genesnp = TRUE
)


Pvalues <- merge(data.table(
  featureID = names(res$cis$min.pv.gene),
  pvalue = res$cis$min.pv.gene,
  celltype = myCELLTYPE,
  condition = myCOND,
  perm = PERM
), feature_annot)
QTL_pvalues <- Pvalues[chr == paste("chr", CHR_num, sep = ""), mget(c("perm", "celltype", "condition", "featureID", "pvalue"))]

print(Sys.time() - tim)
print(head(QTL_pvalues[order(pvalue), ]))
print(head(QTL_pvalues))
# QTL_pvalues=dcast(QTL_pvalues,featureID+QTL_type~condition,value.var='pvalue')
# QTL_pvalues[,Min_Pvalue:=min(pvalue_NS,pvalue_LPS,pvalue_PAM3CSK4,pvalue_R848,pvalue_IAV))
fwrite(QTL_pvalues, file = sprintf("%s/%s/%s__%s/bestP_perFeature/perm%s/eQTL_%s_chr%s_bestP_perFeature.txt.gz", OUTPUT_DIR, RUN_ID, myCELLTYPE, myCOND, PERM, myPOP, CHR_num), sep = "\t")


RESCIS <- as.data.table(res$cis$eqtls)
setnames(RESCIS, "gene", "featureID")
RESCIS[, celltype := rep(myCELLTYPE, .N)]
RESCIS[, condition := rep(myCOND, .N)]

if (PERM <= 1) {
  RESCIS[, snps := as.character(snps)]
  RESCIS[, featureID := as.character(featureID)]
  dfFull <- res$param$dfFull
  RESCIS[, R2 := statistic^2 / (statistic^2 + dfFull)]
  RESCIS[, se := beta / statistic]
  RESCIS[, FDR := NULL]
  wPRED <- match(RESCIS$snp, predictor_annot$name)
  wFeature <- match(RESCIS$featureID, feature_annot$featureID)
  sameChr <- predictor_annot[wPRED, chr] == feature_annot[wFeature, chr]
  before_feature <- feature_annot[wFeature, start] - predictor_annot[wPRED, end]
  after_feature <- predictor_annot[wPRED, start] - feature_annot[wFeature, end]
  RESCIS[, CisDist := ifelse(!sameChr, Inf, pmax(before_feature, 0, after_feature))]
  print(head(RESCIS))
  
  if (grepl("R$", myASSOC)) {
    setnames(RESCIS, "snps", "region")
  }
  if (PERM == 0) {
    fwrite(RESCIS, file = sprintf("%s/%s/%s__%s/%s_%s_chr%s_assoc.txt.gz", OUTPUT_DIR, RUN_ID, myCELLTYPE, myCOND, myASSOC, myPOP, CHR_num), sep = "\t")
  } else {
    fwrite(RESCIS, file = sprintf("%s/%s/%s__%s/%s_%s_chr%s_assoc_permuted.txt.gz", OUTPUT_DIR, RUN_ID, myCELLTYPE, myCOND, myASSOC, myPOP, CHR_num), sep = "\t")
  }
}


cat("All done!\n")
q("no")
