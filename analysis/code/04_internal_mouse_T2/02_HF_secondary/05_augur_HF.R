#### T2小鼠单细胞分析：毛囊二次注释亚群Augur与候选基因探索 ####

# 输入：04c_T2_HF_related_annotated.rds
# 分组列：hf_subtype_label
# 目的：在毛囊相关细胞内部，评估哪些二次亚群最能区分X/M，并展示候选基因表达。

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/hf_downstream_contract.R")
# New results stay in the archive; frozen original results are preserved.
result_dir <- file.path(paper_hf_root, "results/mouse_T2/analysis")
diagnostic_plot_dir <- file.path(paper_hf_root, "figures/Fig5/supplement/07_analysis_diagnostics")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Augur)
})

#### 02.读取毛囊二次注释对象 ####
input_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

if (!file.exists(input_rds)) {
  stop("未找到毛囊二次注释对象：", input_rds)
}

seu_hf <- paper_hf_prepare(readRDS(input_rds))

celltype_col <- "paper_hf_celltype"
group_col <- "condition"
sample_col <- "sample_id"

essential_meta <- c(sample_col, group_col, celltype_col)
missing_meta <- setdiff(essential_meta, colnames(seu_hf@meta.data))
if (length(missing_meta) > 0) {
  stop("毛囊二次注释对象缺少metadata列：", paste(missing_meta, collapse = ", "))
}

if (!"RNA" %in% Seurat::Assays(seu_hf)) {
  stop("对象中不存在RNA assay。")
}

if (any(is.na(seu_hf@meta.data[[celltype_col]]) | trimws(as.character(seu_hf@meta.data[[celltype_col]])) == "")) {
  stop(celltype_col, "中存在NA或空值，请先完成04c二次注释。")
}

if (any(grepl("^chx1[-_]", rownames(seu_hf), ignore.case = TRUE))) {
  stop("对象中仍存在山羊chx1前缀基因。")
}

#### 03.Augur参数 ####
groups_keep <- c("M", "X")
min_cells_per_group <- 20
min_cells_total <- 50
min_samples_per_group <- 2

augur_result_dir <- file.path(
  result_dir,
  "06b_augur_HF_subtypes_current_annotation"
)

dir.create(augur_result_dir, recursive = TRUE, showWarnings = FALSE)
paper_hf_write_provenance(augur_result_dir, input_rds, "running")
write.csv(seu_hf[[]], file.path(augur_result_dir, "metadata_used.csv"), row.names = TRUE)

#### 04.筛选可进入Augur的二次亚群 ####
celltype_sample_table <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(
    .data[[celltype_col]],
    .data[[group_col]],
    .data[[sample_col]],
    name = "n_cells"
  ) |>
  dplyr::rename(
    celltype = dplyr::all_of(celltype_col),
    condition = dplyr::all_of(group_col),
    sample_id = dplyr::all_of(sample_col)
  )

write.csv(
  celltype_sample_table,
  file.path(augur_result_dir, "06b_augur_HF_celltype_by_sample.csv"),
  row.names = FALSE
)

celltype_check <- celltype_sample_table |>
  dplyr::group_by(celltype, condition) |>
  dplyr::summarise(
    n_cells_group = sum(n_cells),
    n_samples_group = sum(n_cells > 0),
    .groups = "drop"
  ) |>
  tidyr::complete(
    celltype,
    condition = groups_keep,
    fill = list(n_cells_group = 0, n_samples_group = 0)
  ) |>
  dplyr::group_by(celltype) |>
  dplyr::summarise(
    n_total = sum(n_cells_group),
    min_n_per_group = min(n_cells_group),
    min_samples_per_group_observed = min(n_samples_group),
    keep = n_total >= min_cells_total &
      min_n_per_group >= min_cells_per_group &
      min_samples_per_group_observed >= min_samples_per_group,
    .groups = "drop"
  )

write.csv(
  celltype_check,
  file.path(augur_result_dir, "06b_augur_HF_celltype_filter_check.csv"),
  row.names = FALSE
)

celltypes_keep <- celltype_check$celltype[celltype_check$keep]
if (length(celltypes_keep) == 0) {
  stop("没有毛囊二次注释亚群满足Augur进入标准。")
}

cells_keep <- rownames(seu_hf@meta.data)[
  seu_hf@meta.data[[group_col]] %in% groups_keep &
    as.character(seu_hf@meta.data[[celltype_col]]) %in% celltypes_keep
]

seu_augur <- subset(seu_hf, cells = cells_keep)
seu_augur$augur_label <- factor(
  as.character(seu_augur@meta.data[[group_col]]),
  levels = groups_keep
)
seu_augur$augur_cell_type <- as.character(
  seu_augur@meta.data[[celltype_col]]
)

Seurat::DefaultAssay(seu_augur) <- "RNA"

if (
  length(
    SeuratObject::Layers(seu_augur[["RNA"]])
  ) > 2
) {
  seu_augur[["RNA"]] <- SeuratObject::JoinLayers(
    seu_augur[["RNA"]]
  )
}

set.seed(123)

augur_result <- Augur::calculate_auc(
  seu_augur,
  label_col = "augur_label",
  cell_type_col = "augur_cell_type",
  n_subsamples = 50,
  subsample_size = 20,
  n_threads = 1
)

saveRDS(
  augur_result,
  file.path(augur_result_dir, "06b_T2_HF_augur_result.rds")
)

write.csv(
  augur_result$AUC,
  file.path(augur_result_dir, "06b_augur_HF_auc.csv"),
  row.names = FALSE
)

# Cell-level AUC ranks condition separability; this is not paired-mouse inference.
# B1/B2 ranking must come from the new result, never be assumed in advance.
paper_hf_write_provenance(augur_result_dir, input_rds, "complete")
writeLines(capture.output(sessionInfo()), file.path(augur_result_dir, "sessionInfo.txt"))

#### 05.可选旧候选探索（默认关闭，正式绘图使用05_plotting入口） ####
if (isTRUE(getOption("aroh.augur_candidate_diagnostics", FALSE))) {
gene_queries <- c("ATP6V1B1", "GJA1", "GPRC5D")

canonical_gene <- function(x) {
  toupper(gsub("[^A-Za-z0-9]", "", x))
}

match_gene_to_object <- function(gene, object_genes) {
  object_key <- canonical_gene(object_genes)
  gene_key <- canonical_gene(gene)
  hit <- object_genes[object_key == gene_key]
  if (length(hit) > 0) hit[1] else NA_character_
}

object_genes <- rownames(seu_hf[["RNA"]])

candidate_match <- data.frame(
  query_gene = gene_queries,
  matched_gene = vapply(
    gene_queries,
    match_gene_to_object,
    object_genes = object_genes,
    FUN.VALUE = character(1)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    present = !is.na(matched_gene) & matched_gene %in% object_genes
  )

write.csv(
  candidate_match,
  file.path(result_dir, "06b_candidate_gene_match_table_HF.csv"),
  row.names = FALSE
)

candidate_features <- candidate_match |>
  dplyr::filter(present) |>
  dplyr::pull(matched_gene) |>
  unique()

if (length(candidate_features) > 0) {
  candidate_dot_data <- Seurat::DotPlot(
    object = seu_hf,
    features = candidate_features,
    group.by = celltype_col,
    assay = "RNA",
    scale = TRUE,
    dot.scale = 7
  )$data
  
  write.csv(
    candidate_dot_data,
    file.path(result_dir, "06b_candidate_gene_DotPlot_data_HF.csv"),
    row.names = FALSE
  )
  
  p_candidate <- Seurat::DotPlot(
    object = seu_hf,
    features = candidate_features,
    group.by = celltype_col,
    assay = "RNA",
    scale = TRUE,
    dot.scale = 7
  ) +
    Seurat::RotatedAxis() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = NULL,
      y = NULL,
      color = "Average expression",
      size = "Percent expressed"
    ) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank()
    )
  
  save_png(
    p_candidate,
    file.path(diagnostic_plot_dir, "06b_candidate_gene_DotPlot_HF.png"),
    width = max(10, length(candidate_features) * 0.45 + 3),
    height = 6
  )
}

}
message("06b完成：", augur_result_dir)
