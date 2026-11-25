# Existing CSVs only; called from the goat atlas plotting entry.
paper_plot_goat_qc_before_after <- function(project_dir, out_dir) {
  path <- file.path(project_dir, "results/qc/02_GSE182474_qc_meta_with_flags.csv")
  if (!file.exists(path)) stop("Missing pre-QC per-cell table: ", path)
  z <- read.csv(path, check.names = FALSE)
  stopifnot(all(c("qc_pass_paper_rule", "batch", "nCount_RNA", "nFeature_RNA", "percent.mt") %in% names(z)))
  pre <- z
  pre$stage <- "Before local QC"
  post <- z[as.logical(z$qc_pass_paper_rule), , drop = FALSE]
  post$stage <- "After local QC"
  mt_file <- file.path(project_dir, "results/qc/02_GSE182474_detected_mt_genes.csv")
  n_mt <- if (file.exists(mt_file)) nrow(read.csv(mt_file)) else NA_integer_
  same_cells <- setequal(pre$cell_id, post$cell_id)
  valid_mt <- !is.na(n_mt) && n_mt > 0
  metrics <- c("nCount_RNA", "nFeature_RNA", if (valid_mt) "percent.mt")
  p <- paper_qc_violin(rbind(pre, post), "batch", metrics,
    c("Before local QC", "After local QC"),
    c("Before local QC" = "#A7B5C4", "After local QC" = "#537FAB"))
  if (same_cells) p <- p + ggplot2::labs(caption = paste0("All ", format(nrow(pre), big.mark = ","), " input cells passed local QC."))
  paper_ggsave(file.path(out_dir, "03_QC_before_after_violin.pdf"), p,
    width = 168, height = 82, units = "mm", bg = "white")
  n <- aggregate(cell_id ~batch + stage, rbind(pre, post), length)
  names(n)[3] <- "n_cells"
  utils::write.csv(n, file.path(dirname(dirname(out_dir)), "source_data", "QC_before_after_cell_counts.csv"), row.names = FALSE)
  utils::write.csv(data.frame(n_before=nrow(pre), n_after=nrow(post),
    n_detected_mt_genes=n_mt, percent_mt_available=valid_mt, identical_before_after_cells=same_cells),
    file.path(dirname(dirname(out_dir)), "source_data", "QC_metric_availability.csv"), row.names=FALSE)
  if (!valid_mt) message("QC note: no detected mitochondrial genes; percent.mt=0 is a placeholder and is not plotted.")
  if (same_cells) message("QC note: all saved cells pass; the before and after distributions are identical.")
}

# Draw the same per-cell QC distributions for single-stage and paired panels.
paper_qc_violin <- function(data, sample_col, metrics, stages, colors) {
  metric_labels <- c(nFeature_RNA = "Detected genes", nCount_RNA = "UMIs",
                     percent.mt = "Mitochondrial UMIs (%)")
  long <- tidyr::pivot_longer(data, cols = tidyselect::all_of(metrics),
                            names_to = "metric", values_to = "value")
  long$metric <- factor(long$metric, levels = metrics, labels = metric_labels[metrics])
  long$stage <- factor(long$stage, levels = stages)
  long$sample <- long[[sample_col]]
  p <- ggplot2::ggplot(long, ggplot2::aes(sample, value, fill = stage)) +
    ggplot2::geom_violin(scale = "width", trim = TRUE, linewidth = 0.25,
      colour = "#334355", width = 0.83, na.rm = TRUE) +
    ggplot2::stat_summary(fun = median, geom = "point", size = 0.8,
                         colour = "#253447", na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 7) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#333333", linewidth = 0.35),
      strip.background = ggplot2::element_rect(fill = "#F1F3F5", colour = NA),
      strip.text = ggplot2::element_text(size = 7, face = "bold"),
      plot.margin = ggplot2::margin(5, 6, 5, 6))
  if (length(stages) == 1L) {
    p + ggplot2::facet_wrap(~metric, scales = "free_y", nrow = 1)
  } else {
    p + ggplot2::facet_grid(metric ~ stage, scales = "free_y")
  }
}

# Reconstruct the metrics at the original mouse-only, pre-threshold QC checkpoint.
# Read only filtered counts, raw feature names, and the saved species calls.
paper_mouse_pre_qc <- function(project_dir) {
  result_dir <- file.path(project_dir, "results")
  calls <- read.csv(file.path(result_dir, "01_species_calling_by_cell.csv"))
  expected <- read.csv(file.path(result_dir, "01_qc_distribution_before_filter.csv"))
  mt_symbols <- c("ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB",
                  "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6")
  feature_symbols <- function(dir) {
    f <- read.delim(file.path(dir, "features.tsv.gz"), header = FALSE)
    make.unique(f[[min(2L, ncol(f))]])
  }
  mouse <- function(genes) grepl("^(mm39|mm10)[-_]", genes, ignore.case = TRUE)
  clean <- function(genes) make.unique(gsub("_", "-",
    sub("^(mm39|mm10)[-_]", "", genes, ignore.case = TRUE), fixed = TRUE))
  do.call(rbind, lapply(expected$sample_id, function(sample) {
    raw <- file.path(project_dir, "data", sample, "raw_matrix")
    filtered <- file.path(project_dir, "data", sample, "filter_matrix")
    raw_names <- feature_symbols(raw)
    filtered_names <- feature_symbols(filtered)
    barcode <- read.delim(file.path(filtered, "barcodes.tsv.gz"), header = FALSE)[[1L]]
    keep <- calls$barcode[calls$sample_id == sample & calls$species_class == "mouse"]
    cell_idx <- match(keep, barcode)
    stopifnot(length(keep) > 0L, !anyNA(cell_idx), !anyDuplicated(cell_idx))
    mouse_rows <- which(mouse(filtered_names))
    genes <- clean(filtered_names[mouse_rows])
    common <- intersect(clean(raw_names[mouse(raw_names)]), genes)
    row_idx <- match(common, genes)
    mat <- Matrix::readMM(file.path(filtered, "matrix.mtx.gz"))
    mat <- methods::as(mat, "CsparseMatrix")[mouse_rows[row_idx], cell_idx, drop = FALSE]
    keep_genes <- Matrix::rowSums(mat > 0) >= 3
    mat <- mat[keep_genes, , drop = FALSE]
    mt <- toupper(common[keep_genes]) %in% mt_symbols
    n_count <- Matrix::colSums(mat)
    z <- data.frame(sample_id = sample, nCount_RNA = n_count,
      nFeature_RNA = Matrix::colSums(mat > 0),
      percent.mt = 100 * Matrix::colSums(mat[mt, , drop = FALSE]) / n_count)
    ref <- expected[match(sample, expected$sample_id), ]
    check <- c(nrow(z), median(z$nCount_RNA), median(z$nFeature_RNA), median(z$percent.mt))
    wanted <- unlist(ref[1, c("n_cells", "count_median", "feature_median", "mt_median")], use.names = FALSE)
    if (!isTRUE(all.equal(check, wanted, tolerance = 1e-6))) {
      stop("Reconstructed pre-QC distribution does not match saved QC summary: ", sample)
    }
    z
  }))
}
