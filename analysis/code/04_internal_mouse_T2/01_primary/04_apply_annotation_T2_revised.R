#### T2小鼠单细胞分析：应用人工注释 ####

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
})

#### 02.读取对象和人工注释表 ####
seu <- readRDS(
  file.path(rds_dir, "02_T2_integrated.rds")
)

annotation_file <- "D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_whole_skin_paper_final.csv"

if (!file.exists(annotation_file)) {
  stop("未找到人工注释表：", annotation_file)
}

annotation_table <- read.csv(
  annotation_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_cols <- c(
  "cluster",
  "celltype_major_final",
  "celltype_sub_final",
  "celltype_fine_final",
  "hf_reference_like_final",
  "marker_support_final",
  "annotation_confidence_final",
  "annotation_note_final"
)

missing_cols <- setdiff(required_cols, colnames(annotation_table))
if (length(missing_cols) > 0) {
  stop("注释表缺少列：", paste(missing_cols, collapse = ", "))
}

annotation_table$cluster <- trimws(as.character(annotation_table$cluster))
if (anyDuplicated(annotation_table$cluster) > 0) {
  stop("注释表中存在重复cluster。")
}

object_clusters <- as.character(
  sort(unique(as.integer(as.character(seu$seurat_clusters))))
)
missing_cluster_rows <- setdiff(object_clusters, annotation_table$cluster)
extra_cluster_rows <- setdiff(annotation_table$cluster, object_clusters)
if (length(missing_cluster_rows) > 0) {
  stop("注释表缺少以下cluster：", paste(missing_cluster_rows, collapse = ", "))
}
if (length(extra_cluster_rows) > 0) {
  stop("注释表包含对象中不存在的cluster：", paste(extra_cluster_rows, collapse = ", "))
}
if (any(is.na(annotation_table$celltype_major_final) |
        trimws(annotation_table$celltype_major_final) == "")) {
  stop("celltype_major_final仍有空值，请先完成人工注释。")
}

#### 03.将注释写回metadata ####
seu$cluster_id <- as.character(seu$seurat_clusters)

map_column <- function(column_name) {
  mapping <- stats::setNames(
    annotation_table[[column_name]],
    annotation_table$cluster
  )
  unname(mapping[seu$cluster_id])
}

for (nm in required_cols[-1]) {
  seu[[nm]] <- map_column(nm)
}

if (any(is.na(seu$celltype_major_final))) {
  stop("注释映射后仍有细胞缺少major cell type。")
}

seu$final_celltype_label <- dplyr::case_when(
  !is.na(seu$celltype_fine_final) & trimws(seu$celltype_fine_final) != "" ~ seu$celltype_fine_final,
  !is.na(seu$celltype_sub_final) & trimws(seu$celltype_sub_final) != "" ~ seu$celltype_sub_final,
  TRUE ~ seu$celltype_major_final
)

celltype_order <- annotation_table |>
  dplyr::mutate(
    final_celltype_label = dplyr::case_when(
      !is.na(celltype_fine_final) & trimws(celltype_fine_final) != "" ~ celltype_fine_final,
      !is.na(celltype_sub_final) & trimws(celltype_sub_final) != "" ~ celltype_sub_final,
      TRUE ~ celltype_major_final
    )
  ) |>
  dplyr::arrange(as.integer(cluster)) |>
  dplyr::pull(final_celltype_label) |>
  unique()

seu$final_celltype_label <- factor(
  seu$final_celltype_label,
  levels = celltype_order
)

#### 04.输出细胞数量统计 ####
write.csv(
  as.data.frame.matrix(
    table(
      seu$final_celltype_label,
      seu$sample_id
    )
  ),
  file.path(
    result_dir,
    "04_celltype_by_sample.csv"
  )
)

write.csv(
  as.data.frame.matrix(
    table(
      seu$final_celltype_label,
      seu$condition
    )
  ),
  file.path(
    result_dir,
    "04_celltype_by_condition.csv"
  )
)

write.csv(
  annotation_table |>
    dplyr::arrange(as.integer(cluster)),
  file.path(result_dir, "04_annotation_mapping_final.csv"),
  row.names = FALSE
)

#### 05.保存最终注释对象 ####
saveRDS(
  seu,
  file.path(
    rds_dir,
    "04_T2_annotated_final.rds"
  )
)

message(
  "最终注释对象已保存：",
  file.path(
    rds_dir,
    "04_T2_annotated_final.rds"
  )
)
