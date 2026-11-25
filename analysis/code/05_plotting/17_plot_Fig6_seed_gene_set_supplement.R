# Internal review only: seed expression and frozen top50 gene-set projection.
# Author decision: exclude every output of this script from submission figures.
# Run from the first line. Output is confined to Fig6/supplement and source_data.
root <- "D:/Desktop/water/AROH_thesis_archive"
source(file.path(root, "code/00_shared/annotation_plot_contract.R"))
source(file.path(root, "code/00_shared/publication_plot_style.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
base_dir <- file.path(root, "figures/Fig6")
seed_dir <- file.path(base_dir, "supplement/01_seed_gene_expression")
set_dir <- file.path(base_dir, "supplement/02_gene_set_projection")
table_dir <- file.path(base_dir, "source_data/seed_gene_set_projection")
for (dir in c(seed_dir, set_dir, table_dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
frozen <- "D:/Desktop/water/02.progress/02.projection_to_scRNA_AddModuleScore_clean/05.mouse_T2_HF_related_supplement"
object <- paper_apply_annotation(readRDS(file.path(frozen, "rds/mouse_T2_HF_related_with_AddModuleScore.rds")), "mouse_secondary")
current <- readRDS("D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds")
stopifnot(setequal(colnames(object), colnames(current)))
coordinates <- Embeddings(current, "hf_umap")[colnames(object), 1:2]
stopifnot(isTRUE(all.equal(unname(coordinates),
  unname(Embeddings(object, "hf_umap")[, 1:2]), tolerance = 1e-10)))
rm(current)
object <- paper_use_existing_data(object, assay = "RNA")
DefaultAssay(object) <- "RNA"
metadata <- object@meta.data
data <- data.frame(UMAP_1 = coordinates[, 1], UMAP_2 = coordinates[, 2],
  cell_type = metadata$hf_subtype_label,
  condition = factor(metadata$condition, levels = c("X", "M")),
  row.names = colnames(object))
stopifnot(!anyNA(data), all(is.finite(coordinates)))
density_labels <- c(X = "L", M = "H")
xlim <- range(data$UMAP_1) + c(-1, 1) * diff(range(data$UMAP_1)) * 0.05
ylim <- range(data$UMAP_2) + c(-1, 1) * diff(range(data$UMAP_2)) * 0.05
save_pair <- function(plot, folder, stem, width, height) {
  for (extension in c("pdf", "png")) {
    path <- file.path(folder, paste0(stem, ".", extension))
    ggsave(path, plot, width = width, height = height, units = "mm",
      dpi = 600, bg = "white",
      device = if (extension == "pdf") grDevices::cairo_pdf else "png")
  }
  message("Saved ", stem, " [PDF + PNG]")
}
make_panel <- function(values, title, limits, is_score = FALSE, condition = NULL) {
  frame <- data
  frame$value <- values
  if (!is.null(condition)) frame <- frame[frame$condition == condition, ]
  # Draw lower values first, preserving the coordinates and every cell.
  frame <- frame[order(frame$value), ]
  ggplot(frame, aes(UMAP_1, UMAP_2, colour = value)) +
    geom_point(size = 0.75, shape = 16, stroke = 0) +
    scale_colour_gradientn(
      colours = if (is_score) c("#4575B4", "#FFFFBF", "#D73027") else
        c("#E6E6E6", "#4575B4", "#FFFFBF", "#D73027"),
      limits = limits, oob = scales::squish,
      name = if (is_score) "Module score" else "RNA log-normalized\nexpression") +
    guides(colour = guide_colourbar(barwidth = grid::unit(5, "mm"),
      barheight = grid::unit(18, "mm"))) +
    coord_equal(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    paper_umap_axis_layers(xlim, ylim) +
    labs(title = if (is.null(condition)) title else
      paste(title, density_labels[[condition]], sep = " | ")) +
    theme_void(base_size = 7) +
    theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
      legend.title = element_text(size = 6), legend.text = element_text(size = 6),
      plot.margin = margin(5, 5, 5, 5))
}
seed_symbols <- c("Atp6v1b1", "Gja1", "Gprc5d")
expression <- FetchData(object, vars = seed_symbols, layer = "data")[rownames(data), , drop = FALSE]
seed_overview <- list()
for (gene in seed_symbols) {
  values <- expression[[gene]]
  limit <- c(0, if (any(values > 0)) max(values) else 1)
  pooled <- make_panel(values, gene, limit)
  split <- wrap_plots(lapply(c("X", "M"), function(condition)
    make_panel(values, gene, limit, condition = condition)), nrow = 1, guides = "collect")
  save_pair(pooled, seed_dir, paste0(gene, "_expression_UMAP"), 89, 75)
  save_pair(split, seed_dir, paste0(gene, "_L_H_expression_UMAP"), 155, 75)
  seed_overview[[gene]] <- pooled
}
save_pair(wrap_plots(seed_overview, nrow = 1, guides = "keep"),
  seed_dir, "00_three_seed_expression_overview", 175, 70)
prefixes <- c("HighCHD_DEGup", "LowCHD_DEGdown",
  "CHDpos_WGCNAdarkgreen", "CHDneg_WGCNAmagenta", "ATP6V1B1_All", "GJA1_All", "GPRC5D_All")
labels <- c("High-CHD-up DEG", "Low-CHD-up DEG", "CHD-positive WGCNA",
  "CHD-negative WGCNA", "ATP6V1B1 metagene", "GJA1 metagene", "GPRC5D metagene")
matching <- read.csv(file.path(frozen, "results/mouse_T2_HF_related_program_matching_summary.csv"))
mapping <- read.csv(file.path(frozen, "results/mouse_T2_HF_related_gene_mapping_full.csv"))
stem <- sub("_by_absMM_symbol$|_symbol$", "", matching$program_id)
selected <- matching[match(paste0(prefixes, "_top50"), stem), ]
stopifnot(nrow(selected) == 7L, !anyNA(selected$program_id),
  all(selected$status == "scored_AddModuleScore"),
  all(selected$score_name %in% names(metadata)),
  all(selected$context[selected$program_class == "metagene"] == "All"))
selected$label <- labels
for (id in selected$program_id) {
  input <- read.delim(file.path(root, "inputs/projection/gene_sets", paste0(id, ".tsv")))
  queried <- mapping$query_gene[mapping$program_id == id]
  stopifnot(setequal(toupper(input$gene), toupper(queried)))
}
summaries <- list()
set_overview <- list()
for (i in seq_len(nrow(selected))) {
  values <- metadata[[selected$score_name[i]]]
  stopifnot(all(is.finite(values)))
  limit <- range(values)
  if (diff(limit) == 0) limit <- limit + c(-1, 1) * 0.01
  title <- paste0(labels[i], " | top50")
  pooled <- make_panel(values, title, limit, is_score = TRUE)
  split <- wrap_plots(lapply(c("X", "M"), function(condition)
    make_panel(values, title, limit, is_score = TRUE, condition = condition)),
    nrow = 1, guides = "collect")
  save_pair(pooled, set_dir, paste0(prefixes[i], "_top50_score_UMAP"), 89, 75)
  save_pair(split, set_dir, paste0(prefixes[i], "_top50_L_H_score_UMAP"), 155, 75)
  set_overview[[labels[i]]] <- pooled
  summaries[[i]] <- data |>
    mutate(score = values) |>
    group_by(cell_type, condition) |>
    summarise(n_cells = n(), mean_score = mean(score), .groups = "drop") |>
    mutate(gene_set = labels[i], program_id = selected$program_id[i])
}
save_pair(wrap_plots(set_overview, ncol = 3),
  set_dir, "00_seven_gene_sets_top50_overview", 175, 200)
means <- bind_rows(summaries)
pooled_means <- means |>
  group_by(cell_type, gene_set, program_id) |>
  summarise(mean_score = weighted.mean(mean_score, n_cells),
    n_cells = sum(n_cells), .groups = "drop")
group_order <- paper_celltype_order("mouse_secondary")
pooled_means$cell_type <- factor(pooled_means$cell_type, levels = rev(group_order[group_order %in% data$cell_type]))
pooled_means$gene_set <- factor(pooled_means$gene_set, levels = labels)
cap <- max(abs(pooled_means$mean_score))
heatmap <- ggplot(pooled_means, aes(gene_set, cell_type, fill = mean_score)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#4575B4", mid = "#F7F7F7", high = "#C44E52",
    limits = c(-cap, cap), name = "Mean module score") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 7) +
  theme(axis.text = element_text(size = 6, colour = "#222222"),
    axis.text.x = element_text(angle = 50, hjust = 1),
    legend.title = element_text(size = 6), legend.text = element_text(size = 6),
    plot.margin = margin(5, 8, 5, 5))
save_pair(heatmap, set_dir, "01_seven_gene_sets_top50_mean_score_heatmap", 165, 100)
write.csv(selected, file.path(table_dir, "top50_matching_summary.csv"), row.names = FALSE)
write.csv(mapping[mapping$program_id %in% selected$program_id, ],
  file.path(table_dir, "top50_gene_mapping.csv"), row.names = FALSE)
write.csv(means, file.path(table_dir, "top50_scores_by_celltype_condition.csv"), row.names = FALSE)
write.csv(pooled_means, file.path(table_dir, "top50_scores_by_celltype.csv"), row.names = FALSE)
writeLines(c("INTERNAL REVIEW ONLY. Exclude all outputs of this script from submission figures (author decision 2026-11-20).",
  paste0("Frozen scores: ", frozen),
  "Seven top50 sets; All-context metagenes; seeds are members.",
  "Frozen score-cell barcodes and hf_umap coordinates match the current secondary object.",
  "RNA normalization checked with paper_use_existing_data.",
  "Case-insensitive gene symbol matching from goat sets to mouse; orthology not inferred.",
  "Expression and score plots use the full range, shared between L/H for each feature.",
  "Point size 0.75; vector scatter; PDF plus 600 dpi PNG.",
  "Labels use current secondary annotation; group means recomputed from stored per-cell scores."),
  file.path(table_dir, "provenance.txt"))
