# One source for manuscript marker panels and cluster-to-label display overrides.
# This file never writes an RDS and never changes cluster membership/embeddings.
paper_goat_labels <- function(x) {
  x <- as.character(x)
  x[x == "KRT19+ ORS"] <- "KRT19+ ORS/CP"
  x[x == "KRT79+ ORS"] <- "KRT79+ ORS/CP"
  x
}

paper_marker_panels <- function(dataset) {
  switch(dataset,
    goat = list(
      "Suprabasal IFE" = c("KRT1", "KRT10", "KRTDAP"),
      "Basal IFE" = c("KRT5", "KRT14", "TP63", "COL17A1"),
      "CX" = c("KRT35", "KRT36", "HOXC13"),
      "TAC/Matrix-like" = c("TOP2A", "CENPF", "BIRC5"),
      "IRS" = c("GATA3", "KRT25", "KRT71", "TCHH"),
      "Endothelial" = c("PECAM1", "PLVAP"),
      "ORS" = c("IL11RA1", "BARX2", "SOX9", "KRT19", "KRT79", "KRT6A", "CST6", "WFDC18", "S100A8"),
      "DS" = c("ACTA2", "TAGLN", "COL1A1"),
      "Mast cells" = c("FCER1A", "CPA3"),
      "T-cell-like" = c("CD3D", "IL7R", "RGS1")),
    mouse_primary = list(
      "Suprabasal IFE" = c("KRT1", "KRT10", "KRTDAP"),
      "Basal IFE" = c("KRT5", "KRT14", "COL17A1"),
      "Cycling basal" = c("TOP2A", "CENPF"),
      "Terminal IFE" = c("FLG", "CNFN"),
      "IRS/CX" = c("GATA3", "KRT25", "KRT71"),
      "ORS" = c("SOX9", "KRT5", "LHX2", "IL11RA1", "BARX2"),
      "CP" = c("KRT6A", "KRT79"),
      "FIB" = c("COL1A1", "DCN", "PDGFRA"),
      "Immune" = c("PTPRC", "TYROBP", "LST1")),
    mouse_secondary = list(
      "ORS" = c("KRT5", "KRT14", "IL11RA1", "BARX2", "SERPINB2"),
      "HFSC" = c("SOX9", "CD34", "LHX2", "LGR5"),
      "CP" = c("KRT6A", "CST6", "WFDC18", "S100A8", "KRT16"),
      "uHF" = c("KRT79", "SOSTDC1"),
      "IRS" = c("GATA3", "KRT71", "TCHH"),
      "CX" = c("KRT35", "KRT36"),
      "SG" = c("ELOVL3", "MC5R")),
    stop("Unknown dataset: ", dataset))
}

paper_celltype_order <- function(dataset) {
  switch(dataset,
    goat = c("Suprabasal IFE", "Basal IFE", "CX", "TAC/Matrix-like", "IRS", "Endothelial",
             "KRT19+ ORS/CP", "KRT79+ ORS/CP", "DS", "Mast cells", "T-cell-like"),
    mouse_primary = c("Suprabasal IFE", "Basal IFE", "Cycling basal", "Terminal IFE",
                      "IRS/CX", "ORS", "ORS/HFSC_like", "Mixed", "uHF", "CP", "FIB", "Immune"),
    mouse_secondary = c("ORS B1", "ORS B2", "ORS SB/HFSC", "uCP", "mCP", "S100a8+CP",
                        "uHF", "IRS/CX", "unknow", "SG"))
}

paper_apply_annotation <- function(object, dataset) {
  if (dataset == "goat") {
    current <- object$cell_type
    tab <- read.csv("D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/goat_skin_paper_final.csv",
                    check.names = FALSE, stringsAsFactors = FALSE)
    if (anyDuplicated(tab$cluster)) stop("Duplicate cluster in goat publication annotation")
    index <- match(as.character(object$seurat_clusters), as.character(tab$cluster))
    if (anyNA(index)) stop("Goat publication annotation does not cover all clusters")
    labels <- tab[["Cell type"]][index]
    if (is.factor(current)) {
      levels_use <- unique(c(paper_goat_labels(levels(current)), labels))
      labels <- factor(labels, levels = levels_use)
    }
    object$cell_type <- labels
    return(object)
  }
  table_path <- "D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_whole_skin_paper_final.csv"
  tab <- read.csv(table_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (anyDuplicated(tab$cluster)) stop("Duplicate cluster in publication annotation table")
  if (dataset == "mouse_primary") {
    index <- match(as.character(object$seurat_clusters), as.character(tab$cluster))
    if (anyNA(index)) stop("Publication annotation table does not cover all primary clusters")
    for (nm in c("hf_reference_like_final", "celltype_major_final", "celltype_sub_final",
                 "celltype_fine_final", "final_celltype_label", "marker_support_final",
                 "annotation_confidence_final", "annotation_note_final")) {
      object[[nm]] <- tab[[nm]][index]
    }
  } else if (dataset == "mouse_secondary") {
    # Update primary origin labels only, not hf_subcluster/hf_subtype_label/lineage.
    if (!"hf_source_cluster" %in% colnames(object[[]])) {
      stop("Secondary object has no hf_source_cluster; cannot safely update source labels")
    }
    index <- match(as.character(object$hf_source_cluster), as.character(tab$cluster))
    if (anyNA(index)) stop("Unmatched primary source cluster in secondary object")
    object$hf_source_label <- tab$hf_reference_like_final[index]
    if ("hf_reference_like_final" %in% colnames(object[[]])) {
      object$hf_reference_like_final <- tab$hf_reference_like_final[index]
    }
  } else stop("Unknown dataset: ", dataset)
  object
}

# Same markers, matching, expression layer, sizes and colour scale for both views.
# Mean expression includes all cells (including zero); colours are gene-wise z scores.
paper_export_marker_views <- function(object, dataset, main_dir, main_stem, supplement_dir,
                                      data_dir, label_col, cluster_col) {
  object <- paper_use_existing_data(object, assay = "RNA")
  panel <- paper_marker_panels(dataset)
  genes <- rownames(object[["RNA"]])
  key <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
  marker <- do.call(rbind, lapply(seq_along(panel), function(i) {
    query <- unique(panel[[i]])
    data.frame(marker_group = names(panel)[i], marker_query = query,
               group_order = i, marker_order = seq_along(query),
               matched_gene = genes[match(key(query), key(genes))])
  }))
  marker$present <- !is.na(marker$matched_gene)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(marker, file.path(data_dir, paste0(main_stem, "_marker_presence.csv")), row.names = FALSE)
  marker <- marker[marker$present, ]
  marker <- marker[!duplicated(paste(marker$marker_group, marker$matched_gene)), ]
  if (!nrow(marker)) stop("No manuscript markers matched: ", dataset)
  observed <- unique(as.character(object[[label_col, drop = TRUE]]))
  if (anyNA(observed) || any(observed == "")) stop("Empty annotation labels: ", dataset)
  wanted <- paper_celltype_order(dataset)
  extra <- setdiff(observed, wanted)
  if (length(extra)) stop("Unlisted cell types: ", paste(extra, collapse = ", "))
  object[[label_col]] <- factor(as.character(object[[label_col, drop = TRUE]]), levels = wanted)
  cluster <- as.character(object[[cluster_col, drop = TRUE]])
  cluster_order <- as.character(sort(unique(as.integer(cluster))))
  if (anyNA(cluster_order)) stop("Cluster IDs must be numeric")
  object[[cluster_col]] <- factor(cluster, levels = cluster_order)
  mapping <- unique(data.frame(cluster = cluster,
                              cell_type = as.character(object[[label_col, drop = TRUE]])))
  if (anyDuplicated(mapping$cluster)) stop("A cluster has multiple adopted cell-type labels")
  mapping <- mapping[match(cluster_order, mapping$cluster), ]
  mapping$n_cells <- as.integer(table(factor(cluster, levels = cluster_order)))
  write.csv(mapping, file.path(data_dir, paste0(main_stem, "_cluster_annotation.csv")), row.names = FALSE)
  marker$key <- paste(marker$marker_group, marker$matched_gene, sep = "___")
  marker$marker_group <- factor(marker$marker_group, levels = names(panel))
  width_mm <- switch(dataset, goat = 175, mouse_primary = 170, mouse_secondary = 155)
  compact_headers <- c("Suprabasal IFE" = "Supra.\nIFE", "Basal IFE" = "Basal\nIFE",
    "Terminal IFE" = "Term.\nIFE", "TAC/Matrix-like" = "TAC/\nMatrix-like",
    "Cycling basal" = "Cycling\nbasal", "Endothelial" = "Endo.",
    "Mast cells" = "Mast\ncells", "T-cell-like" = "T-cell\n-like")
  short_header <- function(x) {
    use <- x %in% names(compact_headers)
    x[use] <- unname(compact_headers[x[use]])
    x
  }
  for (view in c("celltype", "cluster")) {
    grouping <- if (view == "celltype") label_col else cluster_col
    dot <- Seurat::DotPlot(object, features = unique(marker$matched_gene), assay = "RNA",
                          group.by = grouping, scale = TRUE, col.min = -2, col.max = 2)$data
    dot$matched_gene <- as.character(dot$features.plot)
    dot <- merge(dot, marker, by = "matched_gene", sort = FALSE)
    dot$key <- factor(dot$key, levels = marker$key)
    if (view == "celltype") {
      rows <- wanted[wanted %in% observed]
      dot$row_label <- as.character(dot$id)
    } else {
      rows <- paste0("c", mapping$cluster, " | ", mapping$cell_type)
      dot$row_label <- rows[match(as.character(dot$id), mapping$cluster)]
    }
    dot$row_label <- factor(dot$row_label, levels = rev(rows))
    p <- ggplot2::ggplot(dot, ggplot2::aes(key, row_label)) +
      ggplot2::geom_point(ggplot2::aes(size = pct.exp, colour = avg.exp.scaled)) +
      ggplot2::scale_size_area(max_size = 2.6, limits = c(0, 100),
                              breaks = c(0, 25, 50, 75, 100), name = "Percent expressed") +
      ggplot2::scale_colour_gradient2(low = "#4C78A8", mid = "white", high = "#C44E52",
        limits = c(-2, 2), oob = scales::squish, name = "Average expression\n(scaled by gene)") +
      ggplot2::scale_x_discrete(labels = function(x) sub("^.*___", "", x)) +
      ggplot2::facet_grid(cols = ggplot2::vars(marker_group), scales = "free_x",
        space = "free_x", switch = "x",
        labeller = ggplot2::labeller(marker_group = short_header)) +
      ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_classic(base_size = 7) +
      ggplot2::theme(plot.margin = ggplot2::margin(5, 6, 6, 6),
        legend.position = "bottom",
        legend.box = "horizontal") +
      ggplot2::guides(colour = ggplot2::guide_colourbar(direction = "horizontal",
        barwidth = grid::unit(24, "mm"), barheight = grid::unit(5, "mm")),
        size = ggplot2::guide_legend(nrow = 1))
    attr(p, "paper_custom_strip") <- TRUE
    stem <- if (view == "celltype") main_stem else paste0(main_stem, "_by_cluster")
    dest <- if (view == "celltype") main_dir else supplement_dir
    paper_ggsave(file.path(dest, paste0(stem, ".pdf")), p,
                 width = if (view == "celltype") width_mm else 175,
                 height = 48 + length(rows) * 3.6, units = "mm", bg = "white")
    write.csv(dot, file.path(data_dir, paste0(stem, "_data.csv")), row.names = FALSE)
  }
  invisible(panel)
}
