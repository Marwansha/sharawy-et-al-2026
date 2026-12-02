.libPaths("/pasteur/helix/projects/evo_immuno_pop/single_cell/resources/R_libs/4.1.0")
library(data.table)
library(fgsea)
library(msigdbr)
msigdbr_collections()

gene_sets_df <- msigdbr(species = 'Homo sapiens', collection  = 'C5', subcollection = 'GO:BP')

gene_sets_df_hallmark <- msigdbr(species = 'Homo sapiens', collection  =  "H")


gene_sets_df_Reactome<- msigdbr(species = 'Homo sapiens', subcollection =  "CP:REACTOME", collection  ="C2" )
gene_sets_df_Reactome
gene_sets_list_GO_bp <- split(gene_sets_df$gene_symbol, gene_sets_df$gs_name)
gene_sets_list_hallmark <- split(gene_sets_df_hallmark$gene_symbol, gene_sets_df_hallmark$gs_name)
gene_sets_list_Reactome <- split(gene_sets_df_Reactome$gene_symbol, gene_sets_df_Reactome$gs_name)

collections <- list(
  "GO_BP"     = gene_sets_list_GO_bp,
  "Hallmark"  = gene_sets_list_hallmark,
  "Reactome"  = gene_sets_list_Reactome
)


 df_all <- fread("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/Chp2/deseq_condition_effect_allCTs.csv")



# Remove rows with NA stat
df_all <- df_all[!is.na(stat)]

# Get unique celltype-condition combos
combos <- unique(df_all[, .(celltype, condition)])






results_list <- list()

for (i in seq_len(nrow(combos))) {
  ct  <- combos$celltype[i]
  cnd <- combos$condition[i]
  print(ct)
  # Filter and create ranked list sorted by stat
  sub <- df_all[celltype == ct & condition == cnd]
  sub <- sub[order(-stat)]
  
  # Named vector: stat values named by gene
  ranks <- setNames(sub$stat, sub$gene)
  
  for (coll_name in names(collections)) {
    
    gene_sets <- collections[[coll_name]]
    
    fgsea_res <- fgsea(pathways = gene_sets,
                       stats    = ranks,
                       minSize  = 10,eps=0,
                       maxSize  = 500)
    
    # Add metadata columns
    fgsea_res[, celltype   := ct]
    fgsea_res[, condition  := cnd]
    fgsea_res[, collection := coll_name]
    
    results_list[[paste(ct, cnd, coll_name, sep = "_")]] <- fgsea_res
    
    message(paste("Done:", ct, "|", cnd, "|", coll_name))
  }
}
fgsea_all_results <- rbindlist(results_list, fill = TRUE)
# Combine all results into one data.table
print(fgsea_all_results)




fwrite(fgsea_all_results, "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/Chp2/fgsea_allcelltypes_condiiton_effect.csv")



#cmv

library(data.table)

setwd("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/50_final_deseq_all/min5cells_fix2cmv/")

csv_files <- list.files(pattern = "_deseq2\\.csv$")

targets <- c("CMV")

filtered_files <- csv_files[grepl(paste(targets, collapse = "|"), csv_files)]
print(filtered_files)

dataframes <- lapply(filtered_files, function(filename) {
    dt <- fread(filename)
    setnames(dt, old = names(dt)[1], new = "gene")
    descriptor <- sub("_deseq2\\.csv$", "", filename)
    dt[, file := descriptor]
    dt
})

CMV <- rbindlist(dataframes, fill = TRUE)

CMV[is.na(padj), padj := 1]

df_all <-CMV[celltype %in% c("T.CD8.EM", "T.CD8.EMRA", "T.CD4.CTL", "T.CD8.NKT", "NK.M.LIKE")]

df_all <- df_all[!is.na(stat)]

combos <- unique(df_all[, .(celltype, condition)])


# np

library(data.table)

setwd("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/50_final_deseq_all/min5cells_fix2cmv/")

csv_files <- list.files(pattern = "_deseq2\\.csv$")

targets <- c("NP")

filtered_files <- csv_files[grepl(paste(targets, collapse = "|"), csv_files)]
print(filtered_files)

dataframes <- lapply(filtered_files, function(filename) {
    dt <- fread(filename)
    setnames(dt, old = names(dt)[1], new = "gene")
    descriptor <- sub("_deseq2\\.csv$", "", filename)
    dt[, file := descriptor]
    dt
})

NP <- rbindlist(dataframes, fill = TRUE)

NP[is.na(padj), padj := 1]



NP <- NP[!is.na(stat)]

combos <- unique(NP[, .(celltype, condition)])

results_list <- list()
for (i in seq_len(nrow(combos))) {
  ct  <- combos$celltype[i]
  cnd <- combos$condition[i]
  print(ct)
  # Filter and create ranked list sorted by stat
  sub <- NP[celltype == ct & condition == cnd]
  sub <- sub[order(-stat)]
  
  # Named vector: stat values named by gene
  ranks <- setNames(sub$stat, sub$gene)
  
  for (coll_name in names(collections)) {
    
    gene_sets <- collections[[coll_name]]
    
    fgsea_res <- fgsea(pathways = gene_sets,
                       stats    = ranks,
                       minSize  = 10,eps=0,
                       maxSize  = 500)
    
    # Add metadata columns
    fgsea_res[, celltype   := ct]
    fgsea_res[, condition  := cnd]
    fgsea_res[, collection := coll_name]
    
    results_list[[paste(ct, cnd, coll_name, sep = "_")]] <- fgsea_res
    
    message(paste("Done:", ct, "|", cnd, "|", coll_name))
  }
}
fgsea_all_results <- rbindlist(results_list, fill = TRUE)
# Combine all results into one data.table
print(fgsea_all_results)

fwrite(fgsea_all_results, "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/Chp2/fgsea_NP.csv")


# SPIKE

library(data.table)

setwd("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/50_final_deseq_all/min5cells_fix2cmv/")

csv_files <- list.files(pattern = "_deseq2\\.csv$")

targets <- c("RBD")

filtered_files <- csv_files[grepl(paste(targets, collapse = "|"), csv_files)]
print(filtered_files)

dataframes <- lapply(filtered_files, function(filename) {
    dt <- fread(filename)
    setnames(dt, old = names(dt)[1], new = "gene")
    descriptor <- sub("_deseq2\\.csv$", "", filename)
    dt[, file := descriptor]
    dt
})

spike <- rbindlist(dataframes, fill = TRUE)

spike[is.na(padj), padj := 1]



spike <- spike[!is.na(stat)]

combos <- unique(spike[, .(celltype, condition)])

results_list <- list()
for (i in seq_len(nrow(combos))) {
  ct  <- combos$celltype[i]
  cnd <- combos$condition[i]
  print(ct)
  # Filter and create ranked list sorted by stat
  sub <- spike[celltype == ct & condition == cnd]
  sub <- sub[order(-stat)]
  
  # Named vector: stat values named by gene
  ranks <- setNames(sub$stat, sub$gene)
  
  for (coll_name in names(collections)) {
    
    gene_sets <- collections[[coll_name]]
    
    fgsea_res <- fgsea(pathways = gene_sets,
                       stats    = ranks,
                       minSize  = 10,eps=0,
                       maxSize  = 500)
    
    # Add metadata columns
    fgsea_res[, celltype   := ct]
    fgsea_res[, condition  := cnd]
    fgsea_res[, collection := coll_name]
    
    results_list[[paste(ct, cnd, coll_name, sep = "_")]] <- fgsea_res
    
    message(paste("Done:", ct, "|", cnd, "|", coll_name))
  }
}
fgsea_all_results <- rbindlist(results_list, fill = TRUE)
# Combine all results into one data.table
print(fgsea_all_results)

fwrite(fgsea_all_results, "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/Chp2/fgsea_spike.csv")




# FLU

library(data.table)

setwd("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/50_final_deseq_all/min5cells_fix2cmv/")

csv_files <- list.files(pattern = "_deseq2\\.csv$")

targets <- c("FLU")

filtered_files <- csv_files[grepl(paste(targets, collapse = "|"), csv_files)]
print(filtered_files)

dataframes <- lapply(filtered_files, function(filename) {
    dt <- fread(filename)
    setnames(dt, old = names(dt)[1], new = "gene")
    descriptor <- sub("_deseq2\\.csv$", "", filename)
    dt[, file := descriptor]
    dt
})

FLU <- rbindlist(dataframes, fill = TRUE)

FLU[is.na(padj), padj := 1]



FLU <- FLU[!is.na(stat)]

combos <- unique(FLU[, .(celltype, condition)])
combos=combos[7]
results_list <- list()
for (i in seq_len(nrow(combos))) {
  ct  <- combos$celltype[i]
  cnd <- combos$condition[i]
  print(ct)
  # Filter and create ranked list sorted by stat
  sub <- FLU[celltype == ct & condition == cnd]
  sub <- sub[order(-stat)]
  
  # Named vector: stat values named by gene
  ranks <- setNames(sub$stat, sub$gene)
  
  for (coll_name in names(collections)) {
    
    gene_sets <- collections[[coll_name]]
    
    fgsea_res <- fgsea(pathways = gene_sets,
                       stats    = ranks,
                       minSize  = 10,eps=0,
                       maxSize  = 500)
    
    # Add metadata columns
    fgsea_res[, celltype   := ct]
    fgsea_res[, condition  := cnd]
    fgsea_res[, collection := coll_name]
    
    results_list[[paste(ct, cnd, coll_name, sep = "_")]] <- fgsea_res
    
    message(paste("Done:", ct, "|", cnd, "|", coll_name))
  }
}
fgsea_all_results <- rbindlist(results_list, fill = TRUE)
# Combine all results into one data.table
print(fgsea_all_results)

fwrite(fgsea_all_results, "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/paper/table/Chp2/fgsea_flu.csv")