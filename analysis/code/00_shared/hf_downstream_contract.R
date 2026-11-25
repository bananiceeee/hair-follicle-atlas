# Current manual HF labels for Augur/CellChat; never writes the source Seurat RDS.
paper_hf_root <- "D:/Desktop/water/AROH_thesis_archive"
paper_hf_annotation <- file.path(paper_hf_root, "inputs/manual_annotations/T2_HF_secondary.csv")

paper_hf_prepare <- function(object) {
  tab <- read.csv(paper_hf_annotation, check.names = FALSE, stringsAsFactors = FALSE)
  columns <- c("hf_subcluster", "hf_subtype_label", "hf_subtype_final", "hf_lineage_final")
  if (!all(columns %in% names(tab))) stop("Current HF annotation CSV lacks required columns")
  if (!all(c("hf_subcluster", "sample_id", "condition") %in% names(object[[]]))) {
    stop("HF object lacks hf_subcluster/sample_id/condition")
  }
  tab$hf_subcluster <- trimws(as.character(tab$hf_subcluster))
  if (anyNA(tab$hf_subcluster) || any(!nzchar(tab$hf_subcluster)) || anyDuplicated(tab$hf_subcluster)) {
    stop("Missing/duplicate HF cluster in manual annotation")
  }
  labels <- rep(NA_character_, nrow(tab))
  for (column in c("hf_subtype_label", "hf_subtype_final", "hf_lineage_final")) {
    value <- trimws(as.character(tab[[column]]))
    take <- is.na(labels) & !is.na(value) & nzchar(value)
    labels[take] <- value[take]
  }
  if (anyNA(labels)) stop("Incomplete current HF labels; fill manual CSV first")
  index <- match(as.character(object$hf_subcluster), tab$hf_subcluster)
  if (anyNA(index)) stop("Current manual annotation does not cover all HF cells")
  current <- labels[index]
  if (!all(c("ORS B1", "ORS B2") %in% current) || "ORS B" %in% current) {
    stop("Current HF labels must contain separate ORS B1/B2, without merged ORS B")
  }
  sample_map <- c("M-1" = "M", "M-2" = "M", "M-3" = "M",
                  "X-1" = "X", "X-2" = "X", "X-3" = "X")
  expected <- unname(sample_map[as.character(object$sample_id)])
  condition <- as.character(object$condition)
  if (anyNA(expected) || anyNA(condition) || any(expected != condition)) {
    stop("Sample/condition mismatch: M=H/high density; X=L/low density")
  }
  order <- order(suppressWarnings(as.integer(tab$hf_subcluster)), tab$hf_subcluster)
  object$paper_hf_celltype <- factor(current, levels = unique(labels[order]))
  object$paper_condition <- unname(c(M = "H", X = "L")[condition])
  object
}

paper_hf_write_provenance <- function(output_dir, input_rds, status = "complete") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  tab <- data.frame(
    status = status, annotation_csv = paper_hf_annotation,
    annotation_md5 = unname(tools::md5sum(paper_hf_annotation)),
    input_rds = normalizePath(input_rds, winslash = "/", mustWork = TRUE),
    celltype_col = "paper_hf_celltype", raw_to_paper = "M=H;X=L",
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  write.csv(tab, file.path(output_dir, "current_annotation_provenance.csv"), row.names = FALSE)
}

paper_hf_require_current <- function(output_dir) {
  path <- file.path(output_dir, "current_annotation_provenance.csv")
  if (!file.exists(path)) stop("No current-annotation result: run the updated analysis script first: ", output_dir)
  stamp <- read.csv(path, stringsAsFactors = FALSE)
  if (nrow(stamp) != 1L || !identical(stamp$status, "complete") ||
      !identical(stamp$annotation_md5, unname(tools::md5sum(paper_hf_annotation)))) {
    stop("Analysis incomplete or annotation CSV changed; rerun analysis before plotting: ", output_dir)
  }
  invisible(stamp)
}
