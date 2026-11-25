# Figure 7 expression panels. Run this file from its first line.
# Reuses saved per-sample summaries and the frozen secondary-annotation counts.
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(dplyr)
})
root <- "D:/Desktop/water/AROH_thesis_archive"
output <- file.path(root, "figures/Fig7/main")
source_data <- file.path(root, "figures/Fig7/source_data")
dir.create(source_data, recursive = TRUE, showWarnings = FALSE)
genes <- c(Krt5 = "01", Il11ra1 = "04", Nr4a1 = "05")
colors <- c(L = "#0072B2", H = "#D55E00")
summary_file <- file.path(root,
  "figures/Fig5/source_data/gene_explore/04_gene_expression_summary_by_sample_lineage.csv")
samples <- read.csv(summary_file, check.names = FALSE)
samples <- samples[samples$gene %in% names(genes), ]
lineages <- unique(samples$lineage)
samples$lineage <- factor(samples$lineage, levels = lineages)
samples$condition <- factor(c(X = "L", M = "H")[samples$condition], levels = c("L", "H"))
samples$replicate <- factor(sub("^[XM]-?", "", samples$sample_id), levels = c("1", "2", "3"))
stopifnot(!anyNA(samples[c("condition", "lineage", "replicate", "avg_expression")]))
stopifnot(!anyDuplicated(samples[c("gene", "lineage", "sample_id")]))
write.csv(samples, file.path(source_data, "IF_three_genes_sample_mean_expression.csv"), row.names = FALSE)

# Match the existing RNA plotting convention: log1p(count / cell library size * 10000).
object <- readRDS("D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds")
metadata <- attr(object, "meta.data")
counts <- attr(attr(object, "assays")[["RNA"]], "counts")
stopifnot(inherits(counts, "dgCMatrix"), all(names(genes) %in% rownames(counts)))
metadata <- metadata[colnames(counts), , drop = FALSE]
expression <- log1p(sweep(as.matrix(counts[names(genes), , drop = FALSE]),
  2, Matrix::colSums(counts), "/") * 10000)
cells <- do.call(rbind, lapply(names(genes), function(gene) {
  data.frame(gene = gene, lineage = metadata$hf_subtype_label,
    condition = c(X = "L", M = "H")[as.character(metadata$condition)],
    sample_id = metadata$sample_id, expression = expression[gene, ])
}))
cells$lineage <- factor(cells$lineage, levels = lineages)
cells$condition <- factor(cells$condition, levels = c("L", "H"))
stopifnot(!anyNA(cells), all(is.finite(cells$expression)))
check <- cells |>
  group_by(gene, lineage, condition, sample_id) |>
  summarise(recomputed_mean = mean(expression), recomputed_n = n(), .groups = "drop") |>
  inner_join(samples, by = c("gene", "lineage", "condition", "sample_id"))
stopifnot(nrow(check) == nrow(samples),
  max(abs(check$recomputed_mean - check$avg_expression)) < 1e-6,
  all(check$recomputed_n == check$n_cells))
rm(object, counts, expression)
invisible(gc())

plot_theme <- theme_classic(base_family = "Arial", base_size = 7) +
  theme(axis.text = element_text(size = 6, colour = "#222222"),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1),
    axis.title = element_text(size = 7),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.3),
    plot.title = element_text(size = 8, face = "italic", hjust = 0.5),
    legend.position = "bottom", legend.title = element_text(size = 6),
    legend.text = element_text(size = 6),
    legend.key.width = grid::unit(3.5, "mm"),
    legend.key.height = grid::unit(3.5, "mm"),
    plot.margin = margin(5, 6, 5, 6))
save_pair <- function(plot, stem, height, width) {
  # Dimensions are supplied for each figure type.
  for (extension in c("pdf", "png")) {
    path <- file.path(output, paste0(stem, ".", extension))
    device <- if (extension == "pdf") grDevices::cairo_pdf else "png"
    ggsave(path, plot, width = width, height = height, units = "in",
      device = device, dpi = 600, bg = "white", limitsize = TRUE)
    message("Saved ", path)
  }
}
for (gene in names(genes)) {
  data <- samples[samples$gene == gene, ]
  mean_data <- data |>
    group_by(lineage, condition) |>
    summarise(avg_expression = mean(avg_expression), .groups = "drop")
  # A missing sample is omitted from the mean, never treated as zero.
  position <- position_dodge(width = 0.68)
  base <- ggplot(data, aes(lineage, avg_expression, colour = condition)) +
    scale_colour_manual(values = colors, drop = FALSE) +
    scale_shape_manual(values = c("1" = 16, "2" = 17, "3" = 15)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = gene, x = NULL, y = "Mean RNA log-normalized expression",
      colour = "Density", shape = "Mouse") +
    plot_theme +
    theme(axis.text = element_text(size = 7.5, colour = "#222222"),
      axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1),
      axis.title = element_text(size = 8),
      plot.title = element_text(size = 9, face = "italic", hjust = 0.5),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 7),
      axis.line = element_line(linewidth = 0.5),
      axis.ticks = element_line(linewidth = 0.45))
  points <- geom_point(aes(shape = replicate, group = condition),
    position = position, size = 2.1, alpha = 1)
  mean_lines <- geom_crossbar(data = mean_data,
    aes(ymin = avg_expression, ymax = avg_expression, group = condition),
    position = position, width = 0.5, linewidth = 0.55, show.legend = FALSE)
  bars <- geom_col(data = mean_data,
    aes(fill = condition, group = condition), position = position,
    width = 0.56, alpha = 0.4, linewidth = 0.45, show.legend = FALSE)
  stem <- paste0(genes[[gene]], "_", gene)
  save_pair(base + mean_lines + points,
    paste0(stem, "_sample_level_mean_expression"), height = 2.9, width = 13 * 2 / 3)
  save_pair(base + bars + points +
      scale_fill_manual(values = colors, guide = "none"),
    paste0(stem, "_sample_level_mean_expression_bar"), height = 2.9, width = 13 * 2 / 3)

  violin_data <- cells[cells$gene == gene, ]
  violin <- ggplot(violin_data,
      aes(lineage, expression, fill = condition,
        group = interaction(lineage, condition))) +
    geom_violin(position = position_dodge(width = 0.8),
      scale = "width", trim = TRUE, width = 0.76,
      colour = "#404040", linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(position = position_dodge(width = 0.8),
      width = 0.12, outlier.shape = NA, fill = "white",
      colour = "#333333", linewidth = 0.25, show.legend = FALSE) +
    scale_fill_manual(values = colors, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = gene, x = NULL, y = "RNA log-normalized expression", fill = "Density") +
    plot_theme
  save_pair(violin, paste0(stem, "_lineage_condition_violin"), height = 1.7, width = 6.5)
}
writeLines(c(
  "Genes: Krt5, Il11ra1, Nr4a1",
  paste0("Summary input: ", summary_file),
  "Sample panels: 8.666667 x 2.9 inches; two thirds original width, half original height.",
  "Violin panels: 6.5 x 1.7 inches; same width, half previous height.",
  "Dots represent mice. Means give equal weight to available mice within each cell type and condition.",
  "Bars replace the mean crossbars. No error bars or significance tests added.",
  "Violins include zero-expression cells; internal box shows median and quartiles.",
  "Saved counts reproduce existing sample means within 1e-6."
), file.path(source_data, "IF_three_genes_plot_parameters.txt"))
