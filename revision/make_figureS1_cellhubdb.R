# Supplementary Figure S1 of the CellHubDB paper (NARGAB-2026-310), built from release 2.1.2
# (a) pairs per vertebrate species, curated vs orthology-inferred or predicted only
# (b) % of the pairs of each row species also found in each column species (all pairs)
# (c) same on pairs curated in both species (species with >= 20 curated pairs)
# Pairs are matched by upper-case ligand and receptor symbols; a pair is curated when one of its interactions is not in the low tier
# Usage: Rscript make_figureS1_cellhubdb.R /path/to/CellHubDB.rds [output_dir]
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "CellHubDB_2.1.2.rds"
out_dir <- if (length(args) >= 2) args[2] else "."
stopifnot(file.exists(rds_path))
if (tools::md5sum(rds_path) != "c08462e1beeb9ae9013a87a86fe106d1") warning("MD5 differs from release 2.1.2 (c08462e1...): check the file")
db_all <- readRDS(rds_path)

# Vertebrates in display order (mammals, then other vertebrates) with their display names
vert <- c(human = "Human", mouse = "Mouse", rat = "Rat", chimp = "Chimpanzee", macaque = "Macaque", marmoset = "Marmoset", cow = "Cow",
          horse = "Horse", dog = "Dog", pig = "Pig", sheep = "Sheep", chicken = "Chicken", frog = "Frog", zebrafish = "Zebrafish")
vert <- vert[names(vert) %in% names(db_all)]
label_expr <- function(x) lapply(x, function(s) if (s == "Frog") bquote("Frog (" * italic("X. tropicalis") * ")") else s)

# One row per unique pair and species, curated if any of its interactions has curated support
pairs <- lapply(names(vert), function(sp) {
  it <- db_all[[sp]]$interaction
  key <- paste(toupper(it$ligand), toupper(it$receptor), sep = "|")
  cur <- tolower(as.character(it$confidence_tier)) != "low"
  tapply(cur, key, any)
})
names(pairs) <- names(vert)

# ---- Panel (a) ----
bars <- do.call(rbind, lapply(names(vert), function(sp) {
  p <- pairs[[sp]]
  data.frame(species = vert[[sp]], support = c("Curated", "Orthology-inferred or predicted only"), n = c(sum(p), sum(!p)), total = length(p), pct = 100 * mean(p))
}))
bars$species <- factor(bars$species, levels = rev(unname(vert)))
bars$support <- factor(bars$support, levels = c("Orthology-inferred or predicted only", "Curated"))
lab <- unique(bars[, c("species", "total", "pct")])
p_a <- ggplot(bars, aes(x = n, y = species, fill = support)) +
  geom_col(width = 0.72) +
  geom_text(data = lab, aes(x = total, y = species, label = sprintf("%.1f%%", pct)), inherit.aes = FALSE, hjust = -0.15, size = 2.5) +
  scale_fill_manual(values = c(Curated = "#1A237E", `Orthology-inferred or predicted only` = "#C5CAE9"), breaks = c("Curated", "Orthology-inferred or predicted only"), name = NULL) +
  scale_x_continuous(labels = function(v) format(v, big.mark = ",", scientific = FALSE), expand = expansion(mult = c(0, 0.2))) +
  scale_y_discrete(labels = label_expr(rev(unname(vert)))) +
  labs(x = "Ligand-receptor pairs", y = NULL) + coord_cartesian(clip = "off") +
  theme_classic(base_size = 8.5) +
  theme(axis.text = element_text(colour = "black"), legend.position = "bottom", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7.5), legend.margin = margin(0, 0, 0, 0))

# ---- Overlap matrices ----
overlap <- function(sps, curated_only) {
  do.call(rbind, lapply(sps, function(a) do.call(rbind, lapply(sps, function(b) {
    pa <- pairs[[a]]; pb <- pairs[[b]]
    if (curated_only) { ka <- names(pa)[pa]; kb <- names(pb)[pb] } else { ka <- names(pa); kb <- names(pb) }
    data.frame(row = vert[[a]], col = vert[[b]], pct = 100 * mean(ka %in% kb), n = length(ka))
  }))))
}
heat <- function(df, sps, title, text_size) {
  lv <- unname(vert[sps])
  df$row <- factor(df$row, levels = rev(lv)); df$col <- factor(df$col, levels = lv)
  ggplot(df, aes(x = col, y = row, fill = pct)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = round(pct), colour = pct > 55), size = text_size, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#1A237E")) +
    scale_fill_gradient(low = "#F3F4FB", high = "#1A237E", limits = c(0, 100), name = "% of row\nspecies pairs") +
    scale_x_discrete(labels = label_expr(lv), position = "top") + scale_y_discrete(labels = label_expr(rev(lv))) +
    labs(x = "Found in", y = "Pairs of", subtitle = title) + coord_fixed() +
    theme_minimal(base_size = 8) +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"), axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0),
          legend.key.width = unit(3, "mm"), legend.key.height = unit(8, "mm"), legend.title = element_text(size = 7), plot.subtitle = element_text(size = 8, face = "bold"))
}
all_df <- overlap(names(vert), FALSE)
cur_sps <- names(vert)[vapply(names(vert), function(sp) sum(pairs[[sp]]) >= 20, logical(1))]
cur_df <- overlap(cur_sps, TRUE)
p_b <- heat(all_df, names(vert), "All pairs", 2.1)
p_c <- heat(cur_df, cur_sps, "Pairs curated in both species", 2.6) + theme(legend.position = "none")

# Numbers quoted in the manuscript, to check against the text
cat("Curated pairs per species:\n"); print(setNames(sapply(pairs, sum), vert))
cat("\nSpecies with >= 20 curated pairs:", paste(vert[cur_sps], collapse = ", "), "\n")
hm <- all_df[all_df$row %in% c("Human", "Mouse") & all_df$col %in% c("Human", "Mouse") & all_df$row != all_df$col, ]
print(hm, row.names = FALSE)
print(cur_df[cur_df$col == "Human" & cur_df$row != "Human", ], row.names = FALSE)
write.csv(rbind(cbind(set = "all pairs", all_df), cbind(set = "curated in both", cur_df)), file.path(out_dir, "figureS1_overlap_check.csv"), row.names = FALSE)

# ---- Assembly: (a) and (c) on top, (b) below; 178 mm content plus a 2.5 cm white margin at top and left ----
fig <- ((p_a + labs(tag = "a") | p_c + labs(tag = "c")) + plot_layout(widths = c(1.25, 1))) / (p_b + labs(tag = "b")) +
  plot_layout(heights = c(1, 1.55)) &
  theme(plot.tag = element_text(face = "bold", size = 12))
fig <- fig + plot_annotation(theme = theme(plot.margin = margin(25, 2, 2, 25, unit = "mm")))
w_mm <- 178 + 25 + 2; h_mm <- 215 + 25 + 2
ggsave(file.path(out_dir, "CellHubDB_310_Supplementary_Figure_S1.pdf"), fig, width = w_mm, height = h_mm, units = "mm")
ggsave(file.path(out_dir, "CellHubDB_310_Supplementary_Figure_S1.png"), fig, width = w_mm, height = h_mm, units = "mm", dpi = 300, bg = "white")
cat("\nWritten in", out_dir, "\n")
