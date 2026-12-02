library(data.table)
library(PCAForQTL)
library(ggplot2)

indir <- "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/18_eqtl_inputs/new_expr_data/"
setwd(indir)

# --- List all expr files ---
files <- list.files(pattern = "^expr_.*\\.tsv(\\.gz)?$")

PCs_list <- list()

# Create output subfolder
outdir <- file.path(indir, "expr_withpcs")
if (!dir.exists(outdir)) dir.create(outdir)

for (f in files) {
  message("Processing: ", f)
  
  # --- Parse filename
  fname <- basename(f)
  stub <- sub("^expr_", "", fname)
  stub <- sub("\\.tsv(\\.gz)?$", "", stub)
  parts <- strsplit(stub, "_", fixed = TRUE)[[1]]
  cond <- parts[1]
  celltype <- paste(parts[-1], collapse = "_")
  
  # --- Read data
  df <- fread(f)
  
  # Wide donors × genes
  expr_matrix <- dcast(df, sample_id ~ featureID, value.var = "logCPM")
  sample_ids <- expr_matrix$sample_id
  expr_matrix <- as.matrix(expr_matrix[, -1, with = FALSE])
  rownames(expr_matrix) <- sample_ids
  
  # Remove zero-variance features
  keep_cols <- apply(expr_matrix, 2, var, na.rm = TRUE) > 0
  expr_matrix <- expr_matrix[, keep_cols, drop = FALSE]
  
  if (ncol(expr_matrix) > 1) {
    # --- PCA
    prc <- prcomp(expr_matrix, center = TRUE, scale. = TRUE)
    
    # Optimal PCs via elbow
    n_pcs <- as.integer(PCAForQTL::runElbow(prcompResult = prc))
    
    # Scores
    pc_scores <- prc$x[, 1:min(15, ncol(prc$x)), drop = FALSE]
    top_PCs <- as.data.table(
      data.frame(sample_id = rownames(pc_scores), pc_scores, check.names = FALSE)
    )
    #top_PCs[, condition := cond]
    #top_PCs[, celltype := celltype]
    top_PCs[, optimal_n := n_pcs]
    
    # --- Save in loop to collect later
    PCs_list[[fname]] <- top_PCs
    
    # --- Add PCs back to original df (long format with features)
    df_withPCs <- merge(df, top_PCs, by = "sample_id")
    
    # Save updated file to subfolder
    outfile <- file.path(outdir, paste0("expr_", stub, "_withpcs.tsv.gz"))
    fwrite(df_withPCs, outfile, sep = "\t")
  }
}

# --- Bind all PCs together
all_PCs <- rbindlist(PCs_list, fill = TRUE)

# Save master PCs table
fwrite(all_PCs, file = "all_PCs.tsv", sep = "\t")
