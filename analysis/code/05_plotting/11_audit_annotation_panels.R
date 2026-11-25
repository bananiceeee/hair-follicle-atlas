# Read-only annotation audit. No clustering, DE fitting, or RDS writes.
Sys.setlocale("LC_CTYPE", "English_United States.utf8")
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
root <- "D:/Desktop/water"
archive <- file.path(root, "AROH_thesis_archive")
out <- file.path(archive, "results/annotation_review_2026-11-08")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
panel_specs <- list(
  c("goat", "annotation_full", "01_public_goat_skin/03b_custom_annotation_GSE182474.R", "custom_marker_list"),
  c("goat", "plot_full", "01_public_goat_skin/99_plot_GSE182474_public_scRNA_dotplot_group_separators.R", "marker_panel_full"),
  c("goat", "main", "01_public_goat_skin/99_plot_GSE182474_public_scRNA_dotplot_group_separators.R", "marker_panel_main"),
  c("mouse_primary", "annotation_full", "04_internal_mouse_T2/03_marker_annotation_T2_revised.R", "custom_marker_list"),
  c("mouse_primary", "main", "04_internal_mouse_T2/99_plot.R", "selected_marker_groups"),
  c("mouse_secondary", "parent_overview", "04_internal_mouse_T2/04b_recluster_HF_related_T2_fixed_res0.4.R", "primary_marker_groups"),
  c("mouse_secondary", "annotation_full", "04_internal_mouse_T2/04b_recluster_HF_related_T2_fixed_res0.4.R", "secondary_marker_groups"),
  c("mouse_secondary", "plot_full", "04_internal_mouse_T2/98_plot_2ed_HF_secondary_annotation_secondary_only.R", "secondary_marker_groups"),
  c("mouse_secondary", "main", "04_internal_mouse_T2/98_plot_2ed_HF_secondary_annotation_secondary_only.R", "main_marker_groups")
)
extract_assignment <- function(file, name) {
  exprs <- parse(file, encoding = "UTF-8")
  hits <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                   identical(x[[2]], as.name(name)), as.list(exprs))
  if (length(hits) != 1L) stop("Ambiguous assignment: ", name, " in ", file)
  eval(hits[[1]][[3]], envir = new.env(parent = baseenv()))
}
panels <- do.call(rbind, lapply(panel_specs, function(sp) {
  path <- file.path(archive, "code", sp[3])
  value <- extract_assignment(path, sp[4])
  do.call(rbind, lapply(seq_along(value), function(i) {
    if (!length(value[[i]])) return(NULL)
    data.frame(dataset = sp[1], role = sp[2], source_script = path,
      panel_variable = sp[4], marker_group = names(value)[i], group_order = i,
      marker_order = seq_along(value[[i]]), marker_query = value[[i]], stringsAsFactors = FALSE)
  }))
}))
write.csv(panels, file.path(out, "01_all_panel_definitions.csv"), row.names = FALSE)
datasets <- list(
  goat = list(rds = "01.data/public/SingleCell_Skin/rds/04_GSE182474_custom_annotated_final.rds",
    cluster = "seurat_clusters", label = "cell_type",
    metadata = c("seurat_clusters", "cell_type", "cell_subtype", "major_cell_type", "batch", "marker_support_final", "annotation_note_final")),
  mouse_primary = list(rds = "01.data/internal/t2_sc_data_ref_mm39/rds/04_T2_annotated_final.rds",
    cluster = "seurat_clusters", label = "hf_reference_like_final",
    metadata = c("seurat_clusters", "hf_reference_like_final", "celltype_major_final", "celltype_sub_final", "celltype_fine_final", "final_celltype_label", "sample_id", "condition")),
  mouse_secondary = list(rds = "01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds",
    cluster = "hf_subcluster", label = "hf_subtype_label",
    metadata = c("hf_subcluster", "hf_subtype_label", "hf_lineage_final", "hf_source_cluster", "hf_source_label", "sample_id", "condition"))
)
extra <- c("IL11RA1", "SFRP1", "SCRG1", "GNMT", "EDN2", "SOSTDC1", "WFDC18", "BARX2", "S100A8", "KRT79", "KRT75", "KRT6A", "GATA6", "ELOVL3", "MC5R", "FASN", "PPARG", "PLIN2", "SCGB2A2", "RGS5", "CSPG4", "PDGFRB", "CD34", "LGR5", "LY6D", "SERPINB2")
queries <- unique(toupper(c(panels$marker_query, extra)))
all_matches <- list()
for (dataset in names(datasets)) {
  spec <- datasets[[dataset]]
  message("Auditing ", dataset)
  s <- readRDS(file.path(root, spec$rds))
  meta <- s@meta.data
  stopifnot(all(c(spec$cluster, spec$label) %in% names(meta)))
  keep_meta <- intersect(spec$metadata, names(meta))
  snapshot <- cbind(cell_id = rownames(meta), meta[, keep_meta, drop = FALSE])
  write.csv(snapshot, file.path(out, paste0("02_", dataset, "_metadata_snapshot.csv")), row.names = FALSE)
  counts <- GetAssayData(s, assay = "RNA", layer = "counts")
  stopifnot(identical(colnames(counts), rownames(meta)))
  gene_key <- toupper(gsub("[^A-Za-z0-9]", "", rownames(counts)))
  pos <- match(gsub("[^A-Za-z0-9]", "", queries), gene_key)
  matches <- data.frame(dataset, marker_query = queries,
    matched_gene = rownames(counts)[pos], present = !is.na(pos))
  all_matches[[dataset]] <- matches
  present <- matches[matches$present, ]
  present <- present[!duplicated(present$matched_gene), ]
  mat <- counts[present$matched_gene, , drop = FALSE]
  linear <- mat %*% Diagonal(x = 10000 / pmax(Matrix::colSums(counts), 1))
  group_summary <- function(values, grouping) {
    grp <- factor(as.character(values))
    indicator <- sparseMatrix(i = seq_along(grp), j = as.integer(grp), x = 1,
                              dims = c(length(grp), nlevels(grp)))
    ns <- tabulate(as.integer(grp), nbins = nlevels(grp))
    avg <- as.matrix(linear %*% indicator %*% Diagonal(x = 1 / ns))
    pct <- as.matrix((mat > 0) %*% indicator %*% Diagonal(x = 100 / ns))
    data.frame(dataset, grouping, group = rep(levels(grp), each = nrow(mat)),
      n_cells = rep(ns, each = nrow(mat)), marker_query = rep(present$marker_query, nlevels(grp)),
      gene = rep(rownames(mat), nlevels(grp)), avg_linear_normalized = as.vector(avg),
      mean_log_of_mean = log1p(as.vector(avg)), pct_expressing = as.vector(pct))
  }
  for (g in unique(c(spec$cluster, spec$label))) {
    write.csv(group_summary(meta[[g]], g),
      file.path(out, paste0("03_", dataset, "_expression_by_", g, ".csv")), row.names = FALSE)
  }
  if ("sample_id" %in% names(meta)) {
    write.csv(group_summary(paste(meta[[spec$label]], meta$sample_id, sep = " | "), "label_sample"),
      file.path(out, paste0("03_", dataset, "_expression_by_label_sample.csv")), row.names = FALSE)
  }
  count <- aggregate(rep(1L, nrow(meta)),
    meta[, unique(c(spec$cluster, spec$label, intersect(c("hf_source_cluster", "hf_source_label", "sample_id", "batch"), names(meta)))), drop = FALSE], sum)
  names(count)[ncol(count)] <- "n_cells"
  write.csv(count, file.path(out, paste0("04_", dataset, "_cluster_label_counts.csv")), row.names = FALSE)
  rm(s, counts, mat, linear, meta); gc()
}
write.csv(do.call(rbind, all_matches), file.path(out, "05_marker_availability_all_datasets.csv"), row.names = FALSE)
message("ANNOTATION_AUDIT_COMPLETE: ", out)
