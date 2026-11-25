#### T2小鼠单细胞分析：应用毛囊相关细胞二次注释 ####
# 运行顺序：
# 04b_recluster_HF_related_T2.R
# → 人工填写 results/04b_HF_secondary_annotation/04b_HF_annotation_template.csv
# → 本脚本
#
# 目的：
# 将人工二次注释写入毛囊相关子集对象，并保存只包含二次注释细胞的最终RDS。

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
})

#### 02.路径 ####
input_rds <- file.path(
  rds_dir,
  "04b_T2_HF_related_reclustered.rds"
)

hf_result_dir <- file.path(
  result_dir,
  "04b_HF_secondary_annotation"
)

annotation_file <- file.path(
  hf_result_dir,
  "04b_HF_annotation_template.csv"
)

output_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

if (!file.exists(input_rds)) {
  stop("未找到毛囊相关子集重聚类对象：", input_rds)
}

if (!file.exists(annotation_file)) {
  stop("未找到二次注释模板：", annotation_file)
}

source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
seu_hf <- paper_apply_annotation(readRDS(input_rds), "mouse_secondary")

annotation_table <- read.csv(
  annotation_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

#### 03.检查注释表 ####
required_cols <- c(
  "hf_subcluster",
  "hf_lineage_final",
  "hf_subtype_final",
  "hf_subtype_label",
  "hf_marker_support_final",
  "hf_subannotation_confidence",
  "hf_subannotation_note"
)

missing_cols <- setdiff(required_cols, colnames(annotation_table))
if (length(missing_cols) > 0) {
  stop("二次注释表缺少列：", paste(missing_cols, collapse = ", "))
}

if (!"hf_subcluster" %in% colnames(seu_hf@meta.data)) {
  stop("毛囊相关子集对象中缺少hf_subcluster列。")
}

annotation_table$hf_subcluster <- trimws(as.character(annotation_table$hf_subcluster))
if (anyDuplicated(annotation_table$hf_subcluster) > 0) {
  stop("二次注释表中存在重复hf_subcluster。")
}

object_subclusters <- sort(unique(as.character(seu_hf$hf_subcluster)))
missing_rows <- setdiff(object_subclusters, annotation_table$hf_subcluster)
extra_rows <- setdiff(annotation_table$hf_subcluster, object_subclusters)

if (length(missing_rows) > 0) {
  stop("二次注释表缺少以下hf_subcluster：", paste(missing_rows, collapse = ", "))
}

if (length(extra_rows) > 0) {
  warning(
    "二次注释表包含对象中不存在的hf_subcluster，将忽略：",
    paste(extra_rows, collapse = ", ")
  )
  annotation_table <- annotation_table[
    annotation_table$hf_subcluster %in% object_subclusters,
    ,
    drop = FALSE
  ]
}

annotation_table <- annotation_table |>
  dplyr::mutate(
    hf_lineage_final = trimws(as.character(hf_lineage_final)),
    hf_subtype_final = trimws(as.character(hf_subtype_final)),
    hf_subtype_label = trimws(as.character(hf_subtype_label)),
    hf_marker_support_final = trimws(as.character(hf_marker_support_final)),
    hf_subannotation_confidence = trimws(as.character(hf_subannotation_confidence)),
    hf_subannotation_note = trimws(as.character(hf_subannotation_note)),
    hf_subtype_label = dplyr::case_when(
      !is.na(hf_subtype_label) & hf_subtype_label != "" ~ hf_subtype_label,
      !is.na(hf_subtype_final) & hf_subtype_final != "" ~ hf_subtype_final,
      !is.na(hf_lineage_final) & hf_lineage_final != "" ~ hf_lineage_final,
      TRUE ~ paste0("HF_subcluster_", hf_subcluster)
    )
  )

if (any(is.na(annotation_table$hf_subtype_label) | annotation_table$hf_subtype_label == "")) {
  stop("二次注释后仍存在空hf_subtype_label。")
}

#### 04.写入metadata ####
seu_hf$hf_subcluster <- as.character(seu_hf$hf_subcluster)

map_column <- function(column_name) {
  mapping <- stats::setNames(
    annotation_table[[column_name]],
    annotation_table$hf_subcluster
  )
  unname(mapping[seu_hf$hf_subcluster])
}

for (nm in required_cols[-1]) {
  seu_hf[[nm]] <- map_column(nm)
}

hf_subtype_order <- annotation_table |>
  dplyr::arrange(as.integer(hf_subcluster)) |>
  dplyr::pull(hf_subtype_label) |>
  unique()

seu_hf$hf_subtype_label <- factor(
  as.character(seu_hf$hf_subtype_label),
  levels = hf_subtype_order
)

hf_lineage_order <- annotation_table$hf_lineage_final[
  !is.na(annotation_table$hf_lineage_final) &
    annotation_table$hf_lineage_final != ""
] |>
  unique()

if (length(hf_lineage_order) > 0) {
  seu_hf$hf_lineage_final <- factor(
    as.character(seu_hf$hf_lineage_final),
    levels = hf_lineage_order
  )
}

Seurat::Idents(seu_hf) <- "hf_subtype_label"

#### 05.输出统计 ####
write.csv(
  annotation_table |>
    dplyr::arrange(as.integer(hf_subcluster)),
  file.path(hf_result_dir, "04c_HF_subannotation_mapping_final.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame.matrix(
    table(seu_hf$hf_subtype_label, seu_hf$sample_id)
  ),
  file.path(hf_result_dir, "04c_HF_subtype_by_sample.csv")
)

write.csv(
  as.data.frame.matrix(
    table(seu_hf$hf_subtype_label, seu_hf$condition)
  ),
  file.path(hf_result_dir, "04c_HF_subtype_by_condition.csv")
)

write.csv(
  seu_hf@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::count(
      hf_subcluster,
      hf_subtype_label,
      hf_source_cluster,
      hf_source_label,
      sample_id,
      condition,
      name = "n_cells"
    ),
  file.path(hf_result_dir, "04c_HF_subtype_source_sample_long.csv"),
  row.names = FALSE
)

#### 06.保存最终二次注释对象 ####
saveRDS(
  seu_hf,
  output_rds
)

message("04c完成：", output_rds)
message("该RDS只包含二次注释细胞，不包含全体细胞。")
