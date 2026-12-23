# Step 04d (Table 2): label-permutation control for the merged mouse database of release 2.1.2 and its four subsets.
# Same data, subsampling, permutations and CellChat settings as step 04. Subsets (curated, >= 2 sources, high tier,
# recommended set) are obtained by restricting each merged result to their pairs, as for the real calls of Table 2.
# Run from the repository folder: Rscript revision/04d_permutations_merged_2.1.2.R <path to WT_2M.rds> (GEO GSE309529, 13,637 nuclei)
source("revision/revision_helpers.R")
suppressPackageStartupMessages({ library(Seurat); library(CellChat) })
args <- commandArgs(trailingOnly = TRUE); seurat_path <- if (length(args) > 0) args[1] else "WT_2M.rds"; label_col <- "cluster_names"; species <- "mouse"
doublet_col <- "DF.classifications_0.25_0.005_1023"
annotated_path <- "release/2.1.2/CellHubDB.rds"; out_dir <- "revision/results/04d_permutations_2.1.2"
max_cells_per_group <- 500; n_perm <- 5; nboot <- 100; cellchat_seed <- 1
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
message("CellChat version: ", as.character(packageVersion("CellChat")), " | database: ", annotated_path, " (MD5 ", unname(tools::md5sum(annotated_path)), ")")
future::plan("sequential")  # the results of Table 2 were produced with the sequential plan

# Expression data: identical to step 04 (joined layers, doublets removed, clean factor levels, stratified subsampling with seed 42)
obj <- readRDS(seurat_path)
DefaultAssay(obj) <- "RNA"
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
n_before <- ncol(obj); obj <- subset(obj, cells = colnames(obj)[obj@meta.data[[doublet_col]] != "Doublet"])
message("Doublets removed: ", n_before - ncol(obj), " of ", n_before, " nuclei")
obj@meta.data[] <- lapply(obj@meta.data, function(x) if (is.factor(x)) droplevels(x) else x)
set.seed(42)
cells <- unlist(lapply(split(colnames(obj), as.character(obj@meta.data[[label_col]])), function(cl) if (length(cl) > max_cells_per_group) sample(cl, max_cells_per_group) else cl), use.names = FALSE)
data_norm <- LayerData(obj, assay = "RNA", layer = "data")[, cells]
meta <- data.frame(labels = droplevels(factor(obj@meta.data[cells, label_col])), row.names = cells)
rm(obj); gc(verbose = FALSE)

# Merged database and the pair keys of each subset
merged <- readRDS(annotated_path)[[species]]; mi <- merged$interaction
lr_key <- function(df) tolower(paste(df$ligand, df$receptor, sep = "|"))
subsets <- list(merged = rep(TRUE, nrow(mi)), consensus_2plus = mi$n_sources >= 2, curated = mi$confidence_tier %in% c("high", "medium"),
                tier_high = mi$confidence_tier == "high",
                recommended = mi$confidence_tier == "high" | (mi$confidence_tier == "medium" & mi$role_corroborated %in% TRUE))
subset_keys <- lapply(subsets, function(s) lr_key(mi[s, ]))

# Real labels (check against Table 2) and five permutations with the seeds of step 04
real <- run_cellchat_db(data_norm, meta, merged, seed = cellchat_seed, nboot = nboot)
perm <- lapply(seq_len(n_perm), function(i) {
  set.seed(42 + i); meta_p <- meta; meta_p$labels <- sample(meta$labels)
  message("Permutation ", i); run_cellchat_db(data_norm, meta_p, merged, seed = cellchat_seed, nboot = nboot)
})
saveRDS(list(real = real, perm = perm), file.path(out_dir, "merged_real_and_permutations.rds"))

# Table 2 rows: real calls, pairs, pathways, permutation mean / max and ratio for each subset
n_calls <- function(res, keys) if (is.null(res) || nrow(res) == 0) 0 else sum(lr_key(res) %in% keys)
rows <- lapply(names(subsets), function(s) {
  k <- subset_keys[[s]]; r <- real[lr_key(real) %in% k, ]; p <- vapply(perm, n_calls, numeric(1), keys = k)
  data.frame(subset = s, n_db_interactions = sum(subsets[[s]]), n_calls = nrow(r), n_lr = length(unique(lr_key(r))), n_pathways = length(unique(r$pathway_name)),
             perm_calls = paste(p, collapse = "/"), perm_calls_mean = mean(p), perm_calls_max = max(p), perm_to_real_ratio = round(mean(p) / max(nrow(r), 1), 3))
})
summary_df <- do.call(rbind, rows)
write.csv(summary_df, file.path(out_dir, "table2_merged_rows.csv"), row.names = FALSE)
print(summary_df)
