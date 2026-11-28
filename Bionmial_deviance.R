#!/usr/bin/env Rscript
library(scry)
library(SingleCellExperiment)
library(zellkonverter)

setwd("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/full_object")
adata <- readH5AD("adata.h5ad",reader="R",use_hdf5 = True,)
#raw data layer
# read RDS the sce object
sce = devianceFeatureSelection(adata, assay="X");

binomial_deviance_data <- rowData(sce)$binomial_deviance

# Create a data frame with the extracted data
binomial_deviance_df <- data.frame(binomial_deviance = binomial_deviance_data)

# Save the data frame to a CSV file
write.csv(binomial_deviance_df, file = "binomial_deviance_data.csv", row.names = FALSE)

#saveRDS(sce, file = "sce.RDS")
