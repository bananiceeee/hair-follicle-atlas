source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
# 2026-11-08: group by the adopted primary labels; historical fine-label results require recomputation.
#### T2小鼠单细胞分析：Augur与候选基因探索 ####

# source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Augur)
})

#### 02.读取最终注释对象并检查 ####
seu <- readRDS(
  file.path(rds_dir, "04_T2_annotated_final.rds")
)
seu <- paper_apply_annotation(seu, "mouse_primary")

required_meta <- c("sample_id", "condition", "hf_reference_like_final")
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop("最终注释对象缺少metadata列：", paste(missing_meta, collapse = ", "))
}
if (any(is.na(seu$hf_reference_like_final))) {
  stop("hf_reference_like_final中仍存在NA。")
}
if (any(grepl("^chx1[-_]", rownames(seu), ignore.case = TRUE))) {
  stop("最终注释对象中仍存在山羊chx1前缀基因。")
}

#### 03.Augur分析参数与运行 ####
# Augur用于细胞类型优先级排序，不替代基于生物学重复的pseudobulk差异分析。
# 为减少单一样本主导，进入Augur的细胞类型需同时满足：
# M和X均存在、每组至少覆盖2个重复、每组至少20个细胞、总细胞数至少50。

group_col <- "condition"
sample_col <- "sample_id"
celltype_col <- "hf_reference_like_final"
groups_keep <- c("M", "X")
min_cells_per_group <- 20
min_cells_total <- 50
min_samples_per_group <- 2

celltype_sample_table <- seu@meta.data |>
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
  file.path(result_dir, "05_augur_celltype_by_sample.csv"),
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
  file.path(result_dir, "05_augur_celltype_filter_check.csv"),
  row.names = FALSE
)

celltypes_keep <- celltype_check$celltype[celltype_check$keep]
if (length(celltypes_keep) == 0) {
  stop("没有细胞类型满足Augur进入标准。")
}

cells_keep <- rownames(seu@meta.data)[
  seu@meta.data[[group_col]] %in% groups_keep &
    as.character(seu@meta.data[[celltype_col]]) %in% celltypes_keep
]

seu_augur <- subset(seu, cells = cells_keep)
seu_augur$augur_label <- factor(
  seu_augur@meta.data[[group_col]],
  levels = groups_keep
)
seu_augur$augur_cell_type <- as.character(
  seu_augur@meta.data[[celltype_col]]
)

Seurat::DefaultAssay(seu_augur) <- "RNA"

if (
  length(
    SeuratObject::Layers(
      seu_augur[["RNA"]]
    )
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
  file.path(rds_dir, "05_T2_augur_result.rds")
)
write.csv(
  augur_result$AUC,
  file.path(result_dir, "05_augur_auc.csv"),
  row.names = FALSE
)

#### 04.候选基因探索 ####
gene_queries <- c("ATP6V1B1", "GJA1", "GPRC5D")

canonical_gene <- function(x) {
  toupper(
    gsub(
      "-",
      "",
      sub("^[A-Za-z0-9]+[-_]", "", x)
    )
  )
}

object_gene_keys <- canonical_gene(
  rownames(seu)
)

matched_gene_table <- dplyr::bind_rows(
  lapply(
    gene_queries,
    function(gene) {
      hit <- rownames(seu)[
        object_gene_keys == canonical_gene(gene)
      ]

      data.frame(
        query_gene = gene,
        matched_gene = if (
          length(hit) > 0
        ) hit[1] else NA_character_,
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  matched_gene_table,
  file.path(
    result_dir,
    "05_candidate_gene_match_table.csv"
  ),
  row.names = FALSE
)

features_use <- unique(
  stats::na.omit(matched_gene_table$matched_gene)
)

if (length(features_use) > 0) {
  Seurat::DefaultAssay(seu) <- "RNA"
  seu <- Seurat::NormalizeData(
    seu,
    verbose = FALSE
  )

  expression_data <- Seurat::FetchData(
    seu,
    vars = c(
      features_use,
      "sample_id",
      "condition",
      "hf_reference_like_final"
    ),
    layer = "data"
  ) |>
    tibble::rownames_to_column("cell_id") |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(features_use),
      names_to = "gene",
      values_to = "expression"
    ) |>
    dplyr::group_by(
      gene,
      sample_id,
      condition,
      hf_reference_like_final
    ) |>
    dplyr::summarise(
      mean_expression = mean(expression),
      pct_expressing = mean(expression > 0) * 100,
      n_cells = dplyr::n(),
      .groups = "drop"
    )

  write.csv(
    expression_data,
    file.path(
      result_dir,
      "05_candidate_gene_expression_summary.csv"
    ),
    row.names = FALSE
  )
}

#### 05.输出候选基因pseudobulk原始计数 ####
if (length(features_use) > 0) {
  raw_counts <- SeuratObject::LayerData(
    seu,
    assay = "RNA",
    layer = "counts"
  )[features_use, , drop = FALSE]

  pb_groups <- interaction(
    seu$sample_id,
    seu$hf_reference_like_final,
    drop = TRUE,
    lex.order = TRUE
  )

  pseudobulk_list <- lapply(
    split(colnames(seu), pb_groups),
    function(cells) Matrix::rowSums(raw_counts[, cells, drop = FALSE])
  )

  pseudobulk_matrix <- do.call(cbind, pseudobulk_list)

  write.csv(
    as.data.frame(pseudobulk_matrix) |>
      tibble::rownames_to_column("gene"),
    file.path(result_dir, "05_candidate_gene_pseudobulk_counts.csv"),
    row.names = FALSE
  )
}

message("Augur与候选基因探索完成。")
