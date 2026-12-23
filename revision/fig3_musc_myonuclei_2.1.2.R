# Figure 3d-e: MuSC <-> myonuclei interactions found with CellChatDB and with the recommended set of CellHubDB 2.1.2.
# Same data and steps as the CellChat module of Cell-Hub (all 12,614 nuclei, cluster_names, seed.use = 42, min.cells = 10).
# Run from the repository folder: Rscript revision/fig3_musc_myonuclei_2.1.2.R <path to WT_2M_singlets.rds>
# WT_2M_singlets.rds = WT_2M.rds (GEO GSE309529, 13,637 nuclei) without the 1,023 nuclei called "Doublet" in
# DF.classifications_0.25_0.005_1023 (12,614 nuclei; MD5 11538bef9251c198d955c33e115c8bdb).
suppressPackageStartupMessages({ library(Seurat); library(CellChat) })
args <- commandArgs(trailingOnly = TRUE); seurat_path <- if (length(args) > 0) args[1] else "WT_2M_singlets.rds"; label_col <- "cluster_names"
db_path <- "release/2.1.2/CellHubDB.rds"; out_dir <- "revision/results/fig3_musc_myonuclei_2.1.2"
musc <- "MuSC"; myonuclei <- c("I", "IIa", "IIb", "IIx"); thresh <- 0.05
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
future::plan("sequential")
message("CellChat ", as.character(packageVersion("CellChat")), " | database MD5 ", unname(tools::md5sum(db_path)))

# Expression data and labels, as prepared by Cell-Hub (joined RNA layers, clean factor levels)
message("Seurat object: ", seurat_path, " (MD5 ", unname(tools::md5sum(seurat_path)), ")")
obj <- readRDS(seurat_path); DefaultAssay(obj) <- "RNA"; obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj@meta.data[] <- lapply(obj@meta.data, function(x) if (is.factor(x)) droplevels(x) else x)
message("Nuclei: ", ncol(obj)); stopifnot(ncol(obj) == 12614)
print(table(obj@meta.data[[label_col]]))
data_norm <- LayerData(obj, assay = "RNA", layer = "data")
meta <- data.frame(labels = droplevels(factor(obj@meta.data[[label_col]])), row.names = colnames(obj))
rm(obj); gc(verbose = FALSE)

# Databases: CellChatDB mouse (default of CellChat) and the recommended set of CellHubDB 2.1.2 (high + medium with corroborated roles)
merged <- readRDS(db_path)[["mouse"]]; mi <- merged$interaction
keep <- mi$confidence_tier == "high" | (mi$confidence_tier == "medium" & mi$role_corroborated %in% TRUE)
recommended <- merged; recommended$interaction <- mi[keep, ]
dbs <- list(CellChatDB = CellChatDB.mouse, recommended = recommended)
message("CellChatDB: ", nrow(dbs$CellChatDB$interaction), " interactions | recommended set: ", nrow(dbs$recommended$interaction))

# CellChat run with the steps of the Cell-Hub module
run_one <- function(db) {
  cc <- createCellChat(object = data_norm, meta = meta, group.by = "labels")
  cc@DB <- db
  cc <- subsetData(cc); cc <- identifyOverExpressedGenes(cc); cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, seed.use = 42); cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc); aggregateNet(cc)
}
cells_used <- list()
key <- function(d) paste(d$source, d$target, tolower(d$ligand), tolower(d$receptor), sep = "|")
res <- lapply(names(dbs), function(nm) {
  message("Running CellChat with ", nm)
  cc <- run_one(dbs[[nm]]); saveRDS(cc, file.path(out_dir, paste0("cellchat_", nm, ".rds")))
  cells_used[[nm]] <<- data.frame(cell = names(cc@idents), label = as.character(cc@idents))
  out <- list(musc_to_myo = subsetCommunication(cc, sources.use = musc, targets.use = myonuclei, thresh = thresh),
              myo_to_musc = subsetCommunication(cc, sources.use = myonuclei, targets.use = musc, thresh = thresh))
  for (d in names(out)) write.csv(out[[d]], file.path(out_dir, sprintf("%s_%s.csv", nm, d)), row.names = FALSE)
  out
})
names(res) <- names(dbs)
# Both runs must use exactly the same nuclei with the same labels
same <- identical(cells_used$CellChatDB, cells_used$recommended)
message("Same nuclei and labels in both runs: ", same, " (", nrow(cells_used$CellChatDB), " nuclei)"); stopifnot(same)

# Comparison per direction: calls (sender x receiver x pair) and distinct ligand-receptor pairs, shared and added
summary_rows <- lapply(c("musc_to_myo", "myo_to_musc"), function(d) {
  a <- res$CellChatDB[[d]]; b <- res$recommended[[d]]
  pa <- unique(tolower(paste(a$ligand, a$receptor))); pb <- unique(tolower(paste(b$ligand, b$receptor)))
  data.frame(direction = d, calls_CellChatDB = nrow(a), calls_recommended = nrow(b), calls_shared = sum(key(b) %in% key(a)),
             calls_added = sum(!key(b) %in% key(a)), calls_lost = sum(!key(a) %in% key(b)),
             pairs_CellChatDB = length(pa), pairs_recommended = length(pb), pairs_shared = sum(pb %in% pa),
             pairs_added = sum(!pb %in% pa), pairs_lost = sum(!pa %in% pb))
})
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(out_dir, "summary.csv"), row.names = FALSE); print(summary_df)

# Interactions of the recommended set not found with CellChatDB (to mark on the figure)
added <- do.call(rbind, lapply(c("musc_to_myo", "myo_to_musc"), function(d) {
  b <- res$recommended[[d]]; a <- res$CellChatDB[[d]]; x <- b[!key(b) %in% key(a), c("source", "target", "ligand", "receptor", "prob", "pathway_name")]
  if (nrow(x)) x$direction <- d; x }))
write.csv(added, file.path(out_dir, "added_by_recommended_set.csv"), row.names = FALSE)
print(unique(added[, c("direction", "ligand", "receptor", "pathway_name")]), row.names = FALSE)
