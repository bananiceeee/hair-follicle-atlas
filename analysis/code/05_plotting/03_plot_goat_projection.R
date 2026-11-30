source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
# Figure 2, goat skin. Reaggregate frozen cell scores using current annotations.
# Run with Rscript 04_plot_projection.R [project_root] [--summary-only].
args <- commandArgs(trailingOnly = TRUE)
paths <- setdiff(args, c("--summary-only", "--overlap-only", "--seed-only"))
project_root <- if (length(paths)) paths[1] else "D:/Desktop/water"
summary_only <- "--summary-only" %in% args
overlap_only <- "--overlap-only" %in% args
seed_only <- "--seed-only" %in% args

if (!overlap_only && !seed_only) {
required <- c("ggplot2", if (!summary_only) c("Seurat", "ggrastr", "patchwork"))
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
library(ggplot2)

result_dir <- file.path(
  project_root, "02.progress", "02.projection_to_scRNA_AddModuleScore_clean",
  "01.goat_skin"
)
# The adopted figures use frozen scores. A future explicit analysis rerun
# writes to a separate root; opt into it only after checking that run.
if (identical(getOption("aroh.projection_source", "frozen"), "three_seed_rerun")) {
  result_dir <- file.path(project_root, "AROH_thesis_archive/results/projection_three_seed/01.goat_skin")
  stopifnot(file.exists(file.path(result_dir, "rds", "goat_skin_with_AddModuleScore.rds")))
}
out_dir <- file.path(project_root, "AROH_thesis_archive", "figures", "Fig2")
main_dir <- file.path(out_dir, "main")
supp_dir <- file.path(out_dir, "supplement")
table_dir <- file.path(out_dir, "source_data")
dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

programs <- data.frame(
  prefix = c(
    "HighCHD_DEGup", "LowCHD_DEGdown",
    "CHDpos_WGCNAdarkgreen", "CHDneg_WGCNAmagenta",
    "ATP6V1B1_All", "GJA1_All", "GPRC5D_All"
  ),
  label = c(
    "High-CHD-up DEG", "Low-CHD-up DEG", "CHD-positive WGCNA", "CHD-negative WGCNA",
    "ATP6V1B1 metagene", "GJA1 metagene", "GPRC5D metagene"
  ),
  class = c(rep("DEG", 2), rep("WGCNA", 2), rep("metagene", 3))
)
program_display_labels <- stats::setNames(
  c("High-CHD-up\nDEG", "Low-CHD-up\nDEG",
    "CHD-positive\nWGCNA", "CHD-negative\nWGCNA",
    "ATP6V1B1\nmetagene", "GJA1\nmetagene", "GPRC5D\nmetagene"),
  programs$label
)
matching <- read.csv(file.path(result_dir, "results", "goat_skin_program_matching_summary.csv"))
selected <- do.call(rbind, lapply(c(50L, 100L), function(n) {
  ids <- paste0(programs$prefix, "_top", n)
  # The fixed sets have a suffix after topN. Metagene IDs end at topN.
  stem <- sub("_by_absMM_symbol$|_symbol$", "", matching$program_id)
  pos <- match(ids, stem)
  stopifnot(!anyNA(pos), !anyDuplicated(pos))
  rows <- matching[pos, ]
  stopifnot(
    all(rows$dataset == "goat_skin"),
    all(rows$top_n == n),
    all(rows$program_class == programs$class),
    all(rows$context[rows$program_class == "metagene"] == "All"),
    all(rows$status == "scored_AddModuleScore")
  )
  rows$prefix <- programs$prefix
  rows$label <- programs$label
  rows
}))

projection_input_rds <- file.path(result_dir, "rds", "goat_skin_with_AddModuleScore.rds")
projection_object <- readRDS(projection_input_rds)
annotation <- read.csv(file.path(project_root, "AROH_thesis_archive/inputs/manual_annotations/goat_skin_paper_final.csv"),
                       check.names = FALSE)
source(file.path(project_root, "AROH_thesis_archive/code/00_shared/goat_projection_group_summary.R"))
summary <- goat_projection_group_summary(attr(projection_object, "meta.data"), selected, annotation)
write.csv(summary, file.path(table_dir, "goat_celltype_program_scores_current.csv"), row.names = FALSE)
if (summary_only) rm(projection_object)

save_pair <- function(plot, stem, width, height) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  paper_ggsave(paste0(stem, ".pdf"), plot, width = width, height = height,
         units = "mm", device = grDevices::cairo_pdf, bg = "white")
  paper_ggsave(paste0(stem, ".png"), plot, width = width, height = height,
         units = "mm", dpi = 600, device = "png", bg = "white")
}

# The fill and printed number both represent the original group mean score.
group_order <- c(
  "Basal IFE", "Suprabasal IFE", "ORS",
  "TAC/Matrix-like", "IRS", "CX", "DS", "Endothelial", "Mast cells", "T-cell-like"
)
main <- selected[selected$top_n == 50, ]
z <- summary[summary$dataset == "goat_skin" & summary$group_col == "cell_type" &
               summary$program_id %in% main$program_id, ]
stopifnot(
  nrow(z) == nrow(main) * length(group_order),
  setequal(z$group, group_order),
  !anyDuplicated(z[c("group", "program_id")]),
  all(is.finite(z$mean_score))
)
z$program <- factor(main$label[match(z$program_id, main$program_id)], levels = main$label)
z$cell_type <- factor(z$group, levels = rev(group_order))
limit <- max(abs(z$mean_score))
stopifnot(limit > 0)
z$label_color <- ifelse(z$mean_score / limit < -0.80 | z$mean_score / limit > 0.72,
                        "white", "#202A38")
heatmap <- ggplot(z, aes(program, cell_type)) +
  geom_tile(aes(fill = mean_score), width = 0.90, height = 0.90,
            color = "#555555", linewidth = 0.28) +
  geom_text(aes(label = sprintf("%.3f", mean_score), color = label_color),
            size = 8.5 / ggplot2::.pt) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#35649A", mid = "#F8F8F6", high = "#A92E43",
    midpoint = 0, limits = c(-limit, limit), name = "Mean module score"
  ) +
  guides(fill = guide_colourbar(barwidth = grid::unit(5, "mm"),
                               barheight = grid::unit(26, "mm"))) +
  scale_x_discrete(expand = expansion(add = 0.5),
                   labels = function(x) unname(program_display_labels[x])) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  coord_fixed(ratio = 1) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 40, hjust = 1, size = 7.5, lineheight = 0.95),
        axis.text.y = element_text(size = 7.5),
        legend.title = element_text(size = 6), legend.text = element_text(size = 6))
save_pair(heatmap, file.path(main_dir,
                           "goat_skin_top50_celltype_mean_heatmap_final"), 160, 145)
write.csv(z, file.path(table_dir, "main_top50_mean_score_data.csv"), row.names = FALSE)
write.csv(selected, file.path(table_dir, "selected_14_programs_top50_top100.csv"), row.names = FALSE)

if (!summary_only) {
  seu <- paper_apply_annotation(projection_object, "goat")
  rm(projection_object)
  attr(seu, "aroh_input_rds") <- normalizePath(projection_input_rds, winslash = "/", mustWork = TRUE)
  meta <- seu[[]]
  coords <- as.data.frame(Seurat::Embeddings(seu, reduction = "umap")[, 1:2, drop = FALSE])
  names(coords) <- c("UMAP_1", "UMAP_2")
  stopifnot(
    all(rownames(coords) %in% rownames(meta)),
    all(selected$score_name %in% names(meta))
  )

  plot_umap <- function(scores, limits, title) {
    points <- coords
    points$score <- pmin(pmax(scores, limits[1]), limits[2])
    points <- points[order(points$score), , drop = FALSE]
    ggplot(points, aes(UMAP_1, UMAP_2, color = score)) +
      ggrastr::geom_point_rast(size = 0.22, alpha = 0.90, raster.dpi = 600) +
      scale_color_gradientn(
        colours = c("#E6E6E6", "#4575B4", "#FFFFBF", "#D73027"),
        limits = limits, name = "Module score"
      ) +
      guides(color = guide_colourbar(barwidth = grid::unit(5, "mm"),
                                     barheight = grid::unit(18, "mm"))) +
      coord_equal() +
      labs(title = title) +
      theme_void(base_size = 7) +
      theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
            legend.title = element_text(size = 6), legend.text = element_text(size = 6),
            legend.margin = margin(0, 0, 0, 0))
  }

  panels <- list()
  main_panels <- list()
  for (prefix in programs$prefix) {
    pair <- selected[selected$prefix == prefix, ]
    scores <- meta[rownames(coords), pair$score_name, drop = FALSE]
    # Share limits across the two sizes for the same program. Use the
    # outer envelope of their 1st and 99th percentiles for display only.
    quantiles <- vapply(scores, quantile, numeric(2), probs = c(0.01, 0.99), na.rm = TRUE)
    limits <- range(quantiles)
    if (diff(limits) == 0) limits <- range(unlist(scores), finite = TRUE)
    stopifnot(all(is.finite(limits)), diff(limits) > 0)

    for (i in seq_len(nrow(pair))) {
      row <- pair[i, ]
      display_title <- unname(program_display_labels[row$label])
      supplement_plot <- plot_umap(
        scores[[i]], limits, paste0(display_title, " | top", row$top_n)
      )
      panels[[length(panels) + 1L]] <- supplement_plot
      plot <- if (row$top_n == 50L) {
        supplement_plot + labs(title = display_title)
      } else {
        supplement_plot
      }
      if (row$top_n == 50L) main_panels[[length(main_panels) + 1L]] <- plot
      if (row$top_n == 50L || row$program_class == "metagene") {
        folder <- if (row$top_n == 50L) main_dir else supp_dir
        save_pair(plot, file.path(folder, paste0("UMAP_", row$program_id)), 57, 53)
      }
    }
  }
  paired <- patchwork::wrap_plots(panels, ncol = 2, byrow = TRUE)
  save_pair(paired, file.path(supp_dir, "goat_skin_top50_vs_top100_UMAP"), 170, 260)
  main_combined <- patchwork::wrap_plots(main_panels, ncol = 3, byrow = TRUE)
  save_pair(main_combined, file.path(supp_dir,
                                   "goat_skin_top50_seven_programs_UMAP"), 175, 159)
}
}

# ===== SECTION 08: Venn and UpSet. Run from this line to the end independently. =====
# Rscript 04_plot_projection.R D:/Desktop/water --overlap-only
# Venn compares unions of the three source classes. UpSet keeps all seven sets.
# Membership is based on actual goat-skin matched genes; all sets retain seeds.
if (!exists("seed_only", inherits = FALSE) || !seed_only) {
overlap_root <- "D:/Desktop/water"
if (exists("project_root", inherits = FALSE)) overlap_root <- project_root
overlap_packages <- c("ggplot2", "patchwork", "VennDiagram")
missing_overlap <- overlap_packages[
  !vapply(overlap_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_overlap)) {
  stop("Install overlap plotting packages: ", paste(missing_overlap, collapse = ", "))
}
library(ggplot2)

overlap_results <- file.path(
  overlap_root, "02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/results"
)
if (identical(getOption("aroh.projection_source", "frozen"), "three_seed_rerun")) {
  overlap_results <- file.path(overlap_root, "AROH_thesis_archive/results/projection_three_seed/01.goat_skin/results")
}
overlap_dir <- file.path(
  overlap_root, "AROH_thesis_archive/figures/Fig1/source_data"
)
dir.create(overlap_dir, recursive = TRUE, showWarnings = FALSE)
overlap_match <- read.csv(file.path(overlap_results, "goat_skin_program_matching_summary.csv"))
overlap_map <- read.csv(file.path(overlap_results, "goat_skin_gene_mapping_full.csv"))
overlap_prefixes <- c(
  "HighCHD_DEGup", "LowCHD_DEGdown", "CHDpos_WGCNAdarkgreen",
  "CHDneg_WGCNAmagenta", "ATP6V1B1_All", "GJA1_All", "GPRC5D_All"
)
overlap_labels <- c(
  "High-CHD-up DEG", "Low-CHD-up DEG", "CHD-positive WGCNA", "CHD-negative WGCNA",
  "ATP6V1B1 metagene", "GJA1 metagene", "GPRC5D metagene"
)

save_overlap <- function(plot, name, width, height) {
  figure_folder <- if (name == "UpSet_seven_programs_top50") {
    "main"
  } else {
    "supplement/07_set_overlap"
  }
  figure_output <- file.path(overlap_root, "AROH_thesis_archive/figures/Fig1",
                            figure_folder)
  dir.create(figure_output, recursive = TRUE, showWarnings = FALSE)
  paper_ggsave(file.path(figure_output, paste0(name, ".pdf")), plot,
                 width = width, height = height, units = "mm",
                 device = grDevices::cairo_pdf, bg = "white")
  paper_ggsave(file.path(figure_output, paste0(name, ".png")), plot,
                 width = width, height = height, units = "mm",
                 device = "png", dpi = 600, bg = "white")
}

for (overlap_top in c(50L, 100L)) {
  stems <- sub("_by_absMM_symbol$|_symbol$", "", overlap_match$program_id)
  positions <- match(paste0(overlap_prefixes, "_top", overlap_top), stems)
  stopifnot(!anyNA(positions), !anyDuplicated(positions))
  chosen <- overlap_match[positions, ]
  stopifnot(all(chosen$dataset == "goat_skin"), all(chosen$top_n == overlap_top))
  sets <- lapply(chosen$program_id, function(id) {
    rows <- overlap_map[
      overlap_map$dataset == "goat_skin" & overlap_map$program_id == id &
        overlap_map$match_type != "missing", ]
    unique(rows$matched_gene[!is.na(rows$matched_gene) & nzchar(rows$matched_gene)])
  })
  names(sets) <- overlap_labels
  stopifnot(lengths(sets) == chosen$n_genes_matched)
  # Export both actual mapped membership and the pre-matching input membership.
  members <- do.call(rbind, lapply(seq_along(sets), function(i) {
    data.frame(program = names(sets)[i], gene = sets[[i]], top_n = overlap_top)
  }))
  write.csv(members, file.path(overlap_dir, paste0("mapped_members_top", overlap_top, ".csv")),
            row.names = FALSE)
  original_members <- overlap_map[
    overlap_map$dataset == "goat_skin" & overlap_map$program_id %in% chosen$program_id,
    c("program_id", "query_gene", "matched_gene", "match_type")
  ]
  write.csv(original_members,
            file.path(overlap_dir, paste0("input_members_top", overlap_top, ".csv")),
            row.names = FALSE)

  class_sets <- list(
    "DEG-derived\nunion" = unique(unlist(sets[1:2], use.names = FALSE)),
    "WGCNA-derived\nunion" = unique(unlist(sets[3:4], use.names = FALSE)),
    "Selected metagenes\nunion" = unique(unlist(sets[5:7], use.names = FALSE))
  )
  venn <- VennDiagram::venn.diagram(
    x = class_sets, filename = NULL,
    fill = c("#537FAB", "#659A80", "#CB7779"), alpha = 0.38,
    col = c("#355C83", "#39745A", "#A24B52"), lwd = 0.7,
    cex = 7 / 12, cat.cex = 7 / 12, fontfamily = "sans",
    cat.fontfamily = "sans", margin = 0.12
  )
  save_overlap(grid::grobTree(children = do.call(grid::gList, venn)),
               paste0("Venn_three_source_unions_top", overlap_top), 85, 80)

  universe <- sort(unique(unlist(sets, use.names = FALSE)))
  membership <- vapply(sets, function(x) universe %in% x, logical(length(universe)))
  patterns <- apply(membership, 1, paste0, collapse = "")
  counts <- sort(table(patterns), decreasing = TRUE)
  combinations <- names(counts)
  matrix_data <- expand.grid(intersection = seq_along(counts), set = seq_along(sets))
  matrix_data$present <- mapply(function(i, j) {
    membership[match(combinations[i], patterns), j]
  }, matrix_data$intersection, matrix_data$set)
  matrix_data$set <- factor(matrix_data$set, levels = rev(seq_along(sets)),
    labels = rev(paste0(names(sets), " (", lengths(sets), ")")))
  bars <- data.frame(intersection = seq_along(counts), n = as.integer(counts))
  limits_x <- c(0.5, length(counts) + 0.5)
  bar_plot <- ggplot(bars, aes(intersection, n)) +
    geom_col(width = 0.68, fill = "#456B90") +
    geom_text(aes(label = n), vjust = -0.4, size = 7 / ggplot2::.pt) +
    scale_x_continuous(limits = limits_x, expand = expansion(mult = 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(x = NULL, y = "Intersection size") +
    theme_classic(base_size = 7) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank())
  matrix_plot <- ggplot(matrix_data, aes(intersection, set)) +
    geom_point(size = 1.5, color = "#E4E7EA") +
    geom_line(data = matrix_data[matrix_data$present, ],
              aes(group = intersection), linewidth = 0.4, color = "#333333") +
    geom_point(data = matrix_data[matrix_data$present, ], size = 1.7, color = "#333333") +
    scale_x_continuous(limits = limits_x, expand = expansion(mult = 0)) +
    labs(x = "Exclusive gene intersections", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(),
          axis.title.x = element_text(size = 7))
  upset <- patchwork::wrap_plots(bar_plot, matrix_plot, ncol = 1, heights = c(1.2, 1))
  save_overlap(upset, paste0("UpSet_seven_programs_top", overlap_top), 175, 95)
  intersection_table <- data.frame(
    intersection = seq_along(counts),
    sets = vapply(combinations, function(key) {
      paste(names(sets)[membership[match(key, patterns), ]], collapse = " & ")
    }, character(1)),
    n_genes = as.integer(counts),
    genes = vapply(combinations, function(key) {
      paste(universe[patterns == key], collapse = ";")
    }, character(1))
  )
  write.csv(intersection_table,
            file.path(overlap_dir, paste0("exclusive_intersections_top", overlap_top, ".csv")),
            row.names = FALSE)
}
}

# ===== SECTION 09: Single seed expression UMAPs. Run from here to the end. =====
# These use RNA data-layer expression, independently of metagene topN and scores.
# Rscript 04_plot_projection.R D:/Desktop/water --seed-only
draw_seed_umaps <- function(root = "D:/Desktop/water", object = NULL) {
  packages <- c("Seurat", "SeuratObject", "ggplot2", "ggrastr")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing seed-plot packages: ", paste(missing, collapse = ", "))
  if (is.null(object)) {
    seed_input_rds <- file.path(root,
      "02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/rds",
      "goat_skin_with_AddModuleScore.rds")
    if (identical(getOption("aroh.projection_source", "frozen"), "three_seed_rerun")) {
      seed_input_rds <- file.path(root, "AROH_thesis_archive/results/projection_three_seed/01.goat_skin/rds/goat_skin_with_AddModuleScore.rds")
    }
    object <- readRDS(seed_input_rds)
  }
  output <- file.path(root, "AROH_thesis_archive/figures/Fig2/main")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dirname(output), "source_data"), recursive = TRUE, showWarnings = FALSE)
  seeds <- c("ATP6V1B1", "GJA1", "GPRC5D")
  expression <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  embeddings <- Seurat::Embeddings(object, reduction = "umap")[, 1:2, drop = FALSE]
  stopifnot(
    all(seeds %in% rownames(expression)),
    all(rownames(embeddings) %in% colnames(expression))
  )
  audit <- list()
  for (gene in seeds) {
    values <- as.numeric(expression[gene, rownames(embeddings)])
    stopifnot(all(is.finite(values)), all(values >= 0))
    # Preserve the full expression range. Each gene has its own numerical scale.
    upper <- max(values)
    limits <- c(0, if (upper > 0) upper else 1)
    points <- data.frame(UMAP_1 = embeddings[, 1], UMAP_2 = embeddings[, 2],
                         expression = values)
    points <- points[order(points$expression), ]
    plot <- ggplot2::ggplot(points, ggplot2::aes(UMAP_1, UMAP_2, color = expression)) +
      ggrastr::geom_point_rast(size = 0.22, alpha = 0.90, raster.dpi = 600) +
      ggplot2::scale_color_gradientn(
        colours = c("#E6E6E6", "#4575B4", "#FFFFBF", "#D73027"),
        limits = limits, name = "Log-normalized\nexpression"
      ) +
      ggplot2::guides(color = ggplot2::guide_colourbar(
        barwidth = grid::unit(5, "mm"), barheight = grid::unit(18, "mm"))) +
      ggplot2::coord_equal() +
      ggplot2::labs(title = gene) +
      ggplot2::theme_void(base_size = 7) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 7, face = "bold", hjust = 0.5),
        legend.title = ggplot2::element_text(size = 6),
        legend.text = ggplot2::element_text(size = 6),
        legend.margin = ggplot2::margin(0, 0, 0, 0)
      )
    stem <- file.path(output, paste0("UMAP_seed_", gene, "_expression"))
    paper_ggsave(paste0(stem, ".pdf"), plot, width = 57, height = 53, units = "mm",
                   device = grDevices::cairo_pdf, bg = "white")
    paper_ggsave(paste0(stem, ".png"), plot, width = 57, height = 53, units = "mm",
                   device = "png", dpi = 600, bg = "white")
    audit[[gene]] <- data.frame(
      gene = gene, assay = "RNA", layer = "data", n_cells = length(values),
      pct_detected = 100 * mean(values > 0), expression_min = min(values),
      expression_max = upper, display_min = limits[1], display_max = limits[2])
  }
  write.csv(do.call(rbind, audit), file.path(dirname(output), "source_data", "seed_expression_plot_parameters.csv"),
            row.names = FALSE)
}
run_seed_plots <- (!exists("summary_only", inherits = FALSE) || !summary_only) &&
  (!exists("overlap_only", inherits = FALSE) || !overlap_only)
if (run_seed_plots) {
  seed_root <- if (exists("project_root", inherits = FALSE)) project_root else "D:/Desktop/water"
  expected_seed_input <- normalizePath(file.path(seed_root,
    "02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/rds",
    "goat_skin_with_AddModuleScore.rds"), winslash = "/", mustWork = TRUE)
  seed_object <- NULL
  if (exists("seu", inherits = FALSE) &&
      identical(attr(seu, "aroh_input_rds"), expected_seed_input)) seed_object <- seu
  draw_seed_umaps(seed_root, seed_object)
}

