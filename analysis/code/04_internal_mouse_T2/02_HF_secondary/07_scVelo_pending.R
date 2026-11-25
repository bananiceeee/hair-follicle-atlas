#### T2毛囊上皮子集：导出scVelo重新匹配所需材料 ####
source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(tidyr)
})

input_rds <- file.path(rds_dir, "04c_T2_HF_related_annotated.rds")
output_dir <- file.path(result_dir, "06_scvelo_HF_export")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_rds)) {
  stop("未找到二次注释毛囊子集对象：", input_rds)
}

seu_hf <- readRDS(input_rds)

required_meta <- c(
  "sample_id", "condition", "replicate",
  "hf_subcluster", "hf_lineage_final",
  "hf_subtype_final", "hf_subtype_label",
  "hf_source_cluster", "hf_source_label"
)

missing_meta <- setdiff(required_meta, colnames(seu_hf@meta.data))
if (length(missing_meta) > 0) {
  stop("对象缺少metadata列：", paste(missing_meta, collapse = ", "))
}

if (!"hf_umap" %in% names(seu_hf@reductions)) {
  stop("对象中缺少hf_umap reduction。")
}

metadata_export <- seu_hf@meta.data |>
  tibble::rownames_to_column("seurat_cell_id") |>
  dplyr::mutate(
    dplyr::across(dplyr::everything(), as.character),
    velocity_annotation = as.character(hf_subtype_label)
  ) |>
  dplyr::select(
    seurat_cell_id,
    sample_id,
    condition,
    replicate,
    velocity_annotation,
    hf_subtype_label,
    hf_subtype_final,
    hf_lineage_final,
    hf_subcluster,
    hf_source_label,
    hf_source_cluster,
    dplyr::everything()
  )

if (any(is.na(metadata_export$velocity_annotation) |
        metadata_export$velocity_annotation == "")) {
  stop("velocity_annotation中存在空值。")
}

hf_umap <- Seurat::Embeddings(seu_hf, reduction = "hf_umap")
hf_umap <- hf_umap[metadata_export$seurat_cell_id, , drop = FALSE]

umap_export <- data.frame(
  seurat_cell_id = rownames(hf_umap),
  HFUMAP_1 = hf_umap[, 1],
  HFUMAP_2 = hf_umap[, 2],
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!identical(metadata_export$seurat_cell_id, umap_export$seurat_cell_id)) {
  stop("metadata与hf_umap细胞顺序不一致。")
}

annotation_by_sample <- metadata_export |>
  dplyr::count(
    velocity_annotation,
    sample_id,
    condition,
    replicate,
    name = "n_cells"
  ) |>
  dplyr::arrange(velocity_annotation, sample_id)

annotation_by_condition <- metadata_export |>
  dplyr::count(
    velocity_annotation,
    condition,
    name = "n_cells"
  ) |>
  tidyr::pivot_wider(
    names_from = condition,
    values_from = n_cells,
    values_fill = 0
  )

export_summary <- data.frame(
  item = c(
    "input_rds", "n_cells", "n_genes",
    "n_samples", "n_conditions",
    "n_velocity_annotations",
    "umap_reduction",
    "velocity_annotation_column"
  ),
  value = c(
    input_rds,
    ncol(seu_hf),
    nrow(seu_hf),
    dplyr::n_distinct(metadata_export$sample_id),
    dplyr::n_distinct(metadata_export$condition),
    dplyr::n_distinct(metadata_export$velocity_annotation),
    "hf_umap",
    "hf_subtype_label"
  ),
  stringsAsFactors = FALSE
)

write.table(
  metadata_export,
  file.path(output_dir, "T2_HF_scvelo_metadata.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  umap_export,
  file.path(output_dir, "T2_HF_scvelo_hf_umap.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  annotation_by_sample,
  file.path(output_dir, "T2_HF_scvelo_annotation_by_sample.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  annotation_by_condition,
  file.path(output_dir, "T2_HF_scvelo_annotation_by_condition.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

write.table(
  export_summary,
  file.path(output_dir, "T2_HF_scvelo_export_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

message("导出完成：", output_dir)
message("细胞数：", nrow(metadata_export))
message(
  "velocity_annotation：",
  paste(sort(unique(metadata_export$velocity_annotation)), collapse = ", ")
)
