# Figure 3 text: MuSC <-> myonuclei with all tiers of CellHubDB 2.1.2 (merged, 9,800 interactions), same data and steps as
# fig3_musc_myonuclei_2.1.2.R, and the pairs lost or added relative to CellChatDB. Run after that script, from the repository folder,
# with the same Seurat object as argument.
suppressPackageStartupMessages({ library(Seurat); library(CellChat) })
args <- commandArgs(trailingOnly = TRUE); seurat_path <- if (length(args) > 0) args[1] else "WT_2M_singlets.rds"; label_col <- "cluster_names"
db_path <- "release/2.1.2/CellHubDB.rds"; out_dir <- "revision/results/fig3_musc_myonuclei_2.1.2"
musc <- "MuSC"; myonuclei <- c("I", "IIa", "IIb", "IIx"); thresh <- 0.05
future::plan("sequential")
message("Seurat object MD5 ", unname(tools::md5sum(seurat_path)))
obj <- readRDS(seurat_path); DefaultAssay(obj) <- "RNA"; obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj@meta.data[] <- lapply(obj@meta.data, function(x) if (is.factor(x)) droplevels(x) else x)
stopifnot(ncol(obj) == 12614)
data_norm <- LayerData(obj, assay = "RNA", layer = "data")
meta <- data.frame(labels = droplevels(factor(obj@meta.data[[label_col]])), row.names = colnames(obj)); rm(obj); gc(verbose = FALSE)
merged <- readRDS(db_path)[["mouse"]]; message("All tiers: ", nrow(merged$interaction), " interactions")
cc <- createCellChat(object = data_norm, meta = meta, group.by = "labels"); cc@DB <- merged
cc <- subsetData(cc); cc <- identifyOverExpressedGenes(cc); cc <- identifyOverExpressedInteractions(cc)
cc <- computeCommunProb(cc, seed.use = 42); cc <- filterCommunication(cc, min.cells = 10)
cc <- computeCommunProbPathway(cc); cc <- aggregateNet(cc)
saveRDS(cc, file.path(out_dir, "cellchat_all_tiers.rds"))
pair <- function(d) unique(tolower(paste(d$ligand, d$receptor, sep = " - ")))
tier <- setNames(merged$interaction$confidence_tier, tolower(paste(merged$interaction$ligand, merged$interaction$receptor, sep = " - ")))
for (d in c("musc_to_myo", "myo_to_musc")) {
  all_t <- if (d == "musc_to_myo") subsetCommunication(cc, sources.use = musc, targets.use = myonuclei, thresh = thresh) else subsetCommunication(cc, sources.use = myonuclei, targets.use = musc, thresh = thresh)
  write.csv(all_t, file.path(out_dir, sprintf("all_tiers_%s.csv", d)), row.names = FALSE)
  ccdb <- read.csv(file.path(out_dir, sprintf("CellChatDB_%s.csv", d))); rec <- read.csv(file.path(out_dir, sprintf("recommended_%s.csv", d)))
  cat("\n==", d, "== pairs: CellChatDB", length(pair(ccdb)), "| recommended", length(pair(rec)), "| all tiers", length(pair(all_t)), "\n")
  lost <- setdiff(pair(ccdb), pair(rec)); cat("CellChatDB pairs missing from the recommended set:", if (length(lost)) paste(lost, "(", tier[lost], ")", collapse = "; ") else "none", "\n")
  cat("Pairs added by the low tier:", paste(sort(setdiff(pair(all_t), pair(rec))), collapse = "; "), "\n")
}
