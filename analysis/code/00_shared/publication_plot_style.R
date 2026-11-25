# Shared export styling for active publication plotting scripts.
# Data, coordinates, labels and statistical tests are supplied by each caller.
paper_prepare <- function(plot, filename) {
  if (inherits(plot, "gtable")) return(plot)
  if (inherits(plot, "patchwork")) {
    for (i in seq_len(length(plot))) {
      plot[[i]] <- paper_prepare(plot[[i]], filename)
    }
    return(plot)
  }
  if (!inherits(plot, "ggplot")) return(plot)
  if (grepl("UMAP|FeaturePlot|FeatureDimPlot", filename, ignore.case = TRUE)) {
    if (!requireNamespace("ggrastr", quietly = TRUE)) stop("Install ggrastr for 600 dpi point layers.")
    # Replace metadata variable names with readable legend titles.
    friendly <- c(hf_subtype_label = "Cell type", hf_lineage_final = "Cell type",
      hf_reference_like_final = "Cell type", final_celltype_label = "Cell type",
      cell_type = "Cell type", celltype_major_final = "Major cell type",
      celltype_sub_final = "Cell type", hf_source_label = "Primary cell type",
      seurat_clusters = "Cluster", hf_subcluster = "Cluster", sample_id = "Sample",
      condition = "Condition", lineage = "Cell type")
    for (aesthetic in c("colour", "fill")) {
      label <- plot$labels[[aesthetic]]
      if (is.character(label) && length(label) == 1L && label %in% names(friendly)) {
        args <- stats::setNames(list(unname(friendly[label])), aesthetic)
        plot <- plot + do.call(ggplot2::labs, args)
      }
    }
    for (aesthetic in c("colour", "fill")) {
      sc <- plot$scales$get_scales(aesthetic)
      if (!is.null(sc) && is.character(sc$name) && length(sc$name) == 1L && sc$name %in% names(friendly)) {
        sc$name <- unname(friendly[sc$name])
      }
    }
    # Most categorical UMAPs already omit the title; keep that convention.
    plot <- plot + ggplot2::theme(
      plot.title = ggplot2::element_text(size = 8, face = "bold", hjust = 0.5),
      legend.text = ggplot2::element_text(size = 6),
      legend.title = ggplot2::element_text(size = 6),
      plot.margin = ggplot2::margin(5, 5, 5, 5))
    for (i in seq_along(plot$layers)) {
      if (inherits(plot$layers[[i]]$geom, "GeomText") ||
          inherits(plot$layers[[i]]$geom, "GeomTextRepel") ||
          inherits(plot$layers[[i]]$geom, "GeomLabelRepel")) {
        plot$layers[[i]]$aes_params$size <- 7 / 2.845
      }
    }
    return(ggrastr::rasterise(plot, layers = "Point", dpi = 600))
  }
  if (!grepl("dotplot", filename, ignore.case = TRUE)) return(plot)
  use_custom_strip <- isTRUE(attr(plot, "paper_custom_strip"))
  old_scale <- plot$scales$get_scales("colour")
  legend_name <- if (!is.null(old_scale) && is.character(old_scale$name)) {
    old_scale$name
  } else {
    "Average expression"
  }
  limits <- if (!is.null(old_scale)) old_scale$limits else NULL
  if ("avg.exp.scaled" %in% names(plot$data)) {
    plot$mapping$colour <- ggplot2::aes(colour = avg.exp.scaled)$colour
    for (i in seq_along(plot$layers)) {
      if (inherits(plot$layers[[i]]$geom, "GeomPoint")) {
        plot$layers[[i]]$mapping$colour <- ggplot2::aes(colour = avg.exp.scaled)$colour
      }
    }
  }
  plot <- suppressMessages(plot +
    ggplot2::geom_tile(fill = "white", colour = "#E2E2E2", linewidth = 0.15) +
    ggplot2::scale_colour_gradientn(
      colours = c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4", "#E6F598",
                  "#FFFFBF", "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142"),
      limits = limits, oob = scales::squish, name = legend_name
    ) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#333333", linewidth = 0.35),
      panel.spacing.x = grid::unit(0, "pt"),
      strip.placement = "outside", strip.background = ggplot2::element_blank(),
      strip.text.x.bottom = ggplot2::element_text(size = 6, face = "bold",
                                                 margin = ggplot2::margin(t = 5)),
      axis.text.x = ggplot2::element_text(angle = 90, size = 7, hjust = 1, vjust = 0.5),
      axis.text.y = ggplot2::element_text(size = 7),
      legend.title = ggplot2::element_text(size = 6),
      legend.text = ggplot2::element_text(size = 6)
    ))
  # Draw the grid behind the existing points, preserving their size mappings.
  n <- length(plot$layers)
  plot$layers <- c(plot$layers[n], plot$layers[-n])
  if (inherits(plot$facet, "FacetGrid")) {
    # ggproto retains its parent expression. Bind it independently before
    # assigning the new facet, otherwise plot$facet resolves to itself.
    original_facet <- plot$facet
    original_params <- original_facet$params
    plot$facet <- ggplot2::ggproto(NULL, original_facet,
      params = utils::modifyList(original_params,
        list(switch = "x", labeller = if (use_custom_strip)
          original_params$labeller else ggplot2::label_wrap_gen(width = 12))))
  }
  output <- ggplot2::ggplotGrob(plot)
  strips <- output$layout[grepl("^strip-b", output$layout$name), , drop = FALSE]
  for (i in seq_len(nrow(strips))) {
    s <- strips[i, ]
    output <- gtable::gtable_add_grob(
      output, grid::segmentsGrob(
        x0 = grid::unit(1.5, "pt"), x1 = grid::unit(1, "npc") - grid::unit(1.5, "pt"),
        y0 = grid::unit(1, "npc"), y1 = grid::unit(1, "npc"),
        gp = grid::gpar(col = "#333333", lwd = 0.6)),
      t = s$t, l = s$l, r = s$r, name = paste0("marker-rule-", i))
  }
  output
}

.paper_save_state <- new.env(parent = emptyenv())
paper_umap_axis_layers <- function(xlim, ylim) {
  x0 <- xlim[1] + diff(xlim) * 0.075
  y0 <- ylim[1] + diff(ylim) * 0.06
  dx <- diff(xlim) * 0.12
  dy <- diff(ylim) * 0.12
  list(
    ggplot2::annotate("segment", x = x0, y = y0, xend = x0 + dx, yend = y0,
      linewidth = 0.35, arrow = grid::arrow(length = grid::unit(1.4, "mm"))),
    ggplot2::annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + dy,
      linewidth = 0.35, arrow = grid::arrow(length = grid::unit(1.4, "mm"))),
    ggplot2::annotate("text", x = x0 + dx / 2, y = y0 - dy * 0.18,
      label = "UMAP_1", size = 6 / 2.845),
    ggplot2::annotate("text", x = x0 - dx * 0.18, y = y0 + dy / 2,
      label = "UMAP_2", angle = 90, size = 6 / 2.845)
  )
}
# Validate the saved RNA layer against LogNormalize(counts, scale.factor=10000).
# Some frozen T2 objects store unlogged counts in their data slot. Normalize
# only in memory for expression plotting; never write the object or embeddings.
paper_use_existing_data <- function(object, assay = "RNA", ...) {
  data <- tryCatch(SeuratObject::LayerData(object, assay = assay, layer = "data"),
                   error = function(e) NULL)
  counts <- SeuratObject::LayerData(object, assay = assay, layer = "counts")
  if (!nrow(counts) || !ncol(counts)) stop("Missing counts layer for expression validation: ", assay)
  check_cols <- unique(round(seq(1, ncol(counts), length.out = min(8L, ncol(counts)))))
  totals <- Matrix::colSums(counts[, check_cols, drop = FALSE])
  expected <- log1p(t(t(as.matrix(counts[, check_cols, drop = FALSE])) /
                         pmax(totals, 1)) * 10000)
  valid <- !is.null(data) && identical(dim(data), dim(counts)) &&
    identical(rownames(data), rownames(counts)) && identical(colnames(data), colnames(counts))
  if (valid) valid <- isTRUE(max(abs(as.matrix(data[, check_cols, drop = FALSE]) - expected)) < 1e-6)
  if (!valid) {
    message("RNA data is not LogNormalize(counts, 10000); preparing expression in memory only.")
    object <- Seurat::NormalizeData(object, assay = assay,
      normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  }
  object
}

paper_ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  # Optional targeted export; calculations/labels remain identical.
  pattern <- getOption("aroh.export_pattern", NULL)
  if (!is.null(pattern) && !grepl(pattern, basename(filename), ignore.case = TRUE)) {
    return(invisible(filename))
  }
  args <- list(...)
  # Set the physical canvas before building the plot. A 7-pt label on a very
  # wide page becomes unreadable after Illustrator shrinks it into a main figure.
  if (grepl("UMAP|FeaturePlot|FeatureDimPlot", filename, ignore.case = TRUE) &&
      !is.null(args$width) && !is.null(args$height)) {
    units <- if (is.null(args$units)) "in" else args$units
    mm_per_unit <- switch(units, mm = 1, cm = 10, `in` = 25.4, NA_real_)
    if (is.finite(mm_per_unit) && args$width * mm_per_unit > 175) {
      ratio <- 175 / (args$width * mm_per_unit)
      args$width <- args$width * ratio
      args$height <- args$height * ratio
    }
  }
  extension <- tolower(tools::file_ext(filename))
  suffix <- getOption("aroh.plot_suffix", "")
  if (length(suffix) != 1L || is.na(suffix) || grepl("[/\\\\]", suffix)) {
    stop("aroh.plot_suffix must be a single filename suffix without path separators.")
  }
  stem <- paste0(tools::file_path_sans_ext(filename), suffix)
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  signature_args <- args[!names(args) %in% c("device", "dpi")]
  signature <- list(stem = stem, plot = plot, args = signature_args)
  # Existing functions often call ggsave once for PDF and again for PNG.
  # The first call exports both; the immediately repeated call can reuse them.
  if (exists("last", envir = .paper_save_state, inherits = FALSE) &&
      identical(.paper_save_state$last, signature) &&
      all(file.exists(paste0(stem, c(".pdf", ".png"))))) return(invisible(filename))
  original_plot <- plot
  message("Exporting ", basename(stem), " [PDF + PNG]")
  plot <- paper_prepare(plot, filename)
  if (extension %in% c("pdf", "png", "jpg", "jpeg")) {
    for (ext in c("pdf", "png")) {
      args$device <- if (ext == "pdf") grDevices::cairo_pdf else "png"
      args$dpi <- 600
      do.call(ggplot2::ggsave,
              c(list(filename = paste0(stem, ".", ext), plot = plot), args))
    }
  } else {
    do.call(ggplot2::ggsave, c(list(filename = filename, plot = plot), args))
  }
  .paper_save_state$last <- list(stem = stem, plot = original_plot, args = signature_args)
  invisible(filename)
}

# Draw the atlas IDs as white vector text with a thin black outline.
# Shift the outline in physical units so its width is consistent across panels.
paper_umap_id_layer <- function(centers) {
  outlined_text <- ggplot2::ggproto(NULL, ggplot2::GeomText,
    draw_panel = function(data, panel_params, coord, ...) {
      glyph <- ggplot2::GeomText$draw_panel(data, panel_params, coord, ...)
      if (!inherits(glyph, "text")) return(glyph)
      offsets <- seq(0, 7) * pi / 4
      outline <- lapply(seq_along(offsets), function(i) {
        angle <- offsets[i]
        edge <- glyph
        edge$name <- paste0(glyph$name, "-outline-", i)
        edge$x <- edge$x + grid::unit(0.18 * cos(angle), "mm")
        edge$y <- edge$y + grid::unit(0.18 * sin(angle), "mm")
        edge$gp$col <- "#111111"
        edge
      })
      grid::gTree(children = do.call(grid::gList, c(outline, list(glyph))))
    })
  ggplot2::layer(data = centers, mapping = ggplot2::aes(x, y, label = id),
    geom = outlined_text, stat = "identity", position = "identity",
    inherit.aes = FALSE, show.legend = FALSE,
    params = list(colour = "white", fontface = "bold", size = 7 / 2.845, na.rm = TRUE))
}

# Keep IDs, coordinates, colours and the legend identical in pooled and split views.
paper_atlas_umap <- function(object, group_by, colors, split_by = NULL,
                             reduction = "umap", point_size = 0.64,
                             number = TRUE, legend_title = "Cell type",
                             legend_labels = NULL) {
  xy <- Seurat::Embeddings(object, reduction = reduction)[, 1:2, drop = FALSE]
  meta <- object[[]][rownames(xy), , drop = FALSE]
  group <- as.character(meta[[group_by]])
  observed <- unique(group)
  types <- intersect(names(colors), observed)
  if (length(group) != nrow(xy) || anyNA(group) || !setequal(types, observed)) {
    stop("Missing UMAP groups or palette entries: ", group_by, " / ",
         paste(setdiff(observed, types), collapse = ", "))
  }
  d <- data.frame(x = xy[, 1], y = xy[, 2], group = factor(group, levels = types))
  labels <- if (is.null(legend_labels)) types else unname(legend_labels[types])
  numbers <- setNames(seq_along(types), types)
  if (number) labels <- paste0(numbers[types], ". ", labels)
  if (!is.null(split_by)) {
    d$panel <- factor(unname(c(X = "L", M = "H")[as.character(meta[[split_by]])]),
                      levels = c("L", "H"))
    if (anyNA(d$panel)) stop("Split UMAP requires raw condition codes X and M")
  }
  xlim <- grDevices::extendrange(d$x, f = 0.07)
  ylim <- grDevices::extendrange(d$y, f = 0.07)
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = point_size,
      shape = 16, alpha = 1, stroke = 0) +
    ggplot2::scale_colour_manual(values = colors, breaks = types, labels = labels,
      name = legend_title, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.7))) +
    ggplot2::coord_equal(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    paper_umap_axis_layers(xlim, ylim) +
    ggplot2::theme_void(base_size = 7) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold", size = 8),
      panel.spacing = grid::unit(4, "mm"), legend.key.height = grid::unit(4, "mm"))
  if (!is.null(split_by)) p <- p + ggplot2::facet_wrap(ggplot2::vars(panel), nrow = 1)
  if (number) {
    fields <- if (is.null(split_by)) "group" else c("group", "panel")
    centers <- stats::aggregate(d[c("x", "y")], d[fields], stats::median)
    centers$id <- numbers[as.character(centers$group)]
    p <- p + paper_umap_id_layer(centers)
  }
  p
}
