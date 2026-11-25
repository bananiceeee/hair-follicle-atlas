source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
# 2026-11-08: group by the adopted primary labels; historical fine-label results require recomputation.
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### T2小鼠单细胞分析：按细胞亚群进行pseudobulk DESeq2差异表达分析 ####

# 运行顺序：
# 03_marker_annotation_T2.R
# → 人工完成注释
# → 04_apply_annotation_T2.R
# → 本脚本
#
# 本脚本将同一细胞亚群、同一样本内所有细胞的RNA原始UMI相加，
# 形成“基因 × 生物学样本”的pseudobulk矩阵。
#
# M-1与X-1、M-2与X-2、M-3与X-3按同一生物学重复配对，
# 因此DESeq2模型使用：
# design = ~ replicate + condition
#
# 结果方向统一定义为X vs M：
# log2FoldChange > 0：X组表达高于M组；
# log2FoldChange < 0：M组表达高于X组。

# source(
#   file.path(
#     "scripts",
#     "00_setup_T2.R"
#   )
# )

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

#### 02.读取最终注释对象 ####
input_rds <- file.path(
  rds_dir,
  "04_T2_annotated_final.rds"
)

if (!file.exists(input_rds)) {
  stop(
    "未找到最终注释对象：",
    input_rds
  )
}

seu <- readRDS(input_rds)

required_meta <- c(
  "sample_id",
  "condition",
  "replicate",
  "hf_reference_like_final" 
)
seu <- paper_apply_annotation(seu, "mouse_primary")

missing_meta <- setdiff(
  required_meta,
  colnames(seu@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "最终注释对象缺少metadata列：",
    paste(missing_meta, collapse = ", ")
  )
}

if (!"RNA" %in% Seurat::Assays(seu)) {
  stop("最终注释对象中不存在RNA assay。")
}

if (
  any(
    is.na(seu$hf_reference_like_final) |
      trimws(
        as.character(
          seu$hf_reference_like_final
        )
      ) == ""
  )
) {
  stop(
    "hf_reference_like_final中存在NA或空值，请先完成细胞注释。"
  )
}

if (
  any(
    grepl(
      "^chx1[-_]",
      rownames(seu),
      ignore.case = TRUE
    )
  )
) {
  stop(
    "对象中仍存在山羊chx1前缀基因；本分析应只使用小鼠表达矩阵。"
  )
}

#### 03.分析参数 ####
sample_order <- c(
  "M-1", "M-2", "M-3",
  "X-1", "X-2", "X-3"
)

condition_levels <- c(
  "M",
  "X"
)

replicate_levels <- c(
  "1",
  "2",
  "3"
)

# 每个细胞亚群在每个样本中至少包含的细胞数。
# 默认20个细胞；低于该阈值的亚群不进入正式DESeq2分析。
min_cells_per_sample <- 10

# 一个基因至少在多少个pseudobulk样本中达到最低计数。
min_count_per_gene <- 10
min_samples_with_count <- 3

# DEG判定阈值。
padj_threshold <- 0.05
abs_log2fc_threshold <- 0.5

# 是否输出每个细胞亚群的诊断图。
save_diagnostic_plots <- TRUE

#### 04.核对样本与配对信息 ####
sample_meta <- seu@meta.data |>
  tibble::rownames_to_column(
    "cell_id"
  ) |>
  dplyr::transmute(
    cell_id = cell_id,
    sample_id = as.character(sample_id),
    condition = as.character(condition),
    replicate = as.character(replicate),
    hf_reference_like_final = as.character(
      hf_reference_like_final
    )
  )

observed_samples <- sort(
  unique(
    sample_meta$sample_id
  )
)

if (!setequal(observed_samples, sample_order)) {
  stop(
    "对象中的样本名称与预期不一致。实际样本：",
    paste(observed_samples, collapse = ", ")
  )
}

sample_design <- sample_meta |>
  dplyr::distinct(
    sample_id,
    condition,
    replicate
  )

if (
  anyDuplicated(
    sample_design$sample_id
  ) > 0
) {
  stop(
    "同一个sample_id对应多个condition或replicate，请检查metadata。"
  )
}

sample_design <- sample_design |>
  dplyr::mutate(
    sample_id = factor(
      sample_id,
      levels = sample_order
    ),
    condition = factor(
      condition,
      levels = condition_levels
    ),
    replicate = factor(
      replicate,
      levels = replicate_levels
    )
  ) |>
  dplyr::arrange(sample_id)

expected_design <- data.frame(
  sample_id = factor(
    sample_order,
    levels = sample_order
  ),
  condition = factor(
    c(
      "M", "M", "M",
      "X", "X", "X"
    ),
    levels = condition_levels
  ),
  replicate = factor(
    c(
      "1", "2", "3",
      "1", "2", "3"
    ),
    levels = replicate_levels
  )
)

if (
  !identical(
    as.character(sample_design$condition),
    as.character(expected_design$condition)
  ) ||
    !identical(
      as.character(sample_design$replicate),
      as.character(expected_design$replicate)
    )
) {
  stop(
    "样本配对关系与预期不一致。应为M-1/X-1、M-2/X-2、M-3/X-3配对。"
  )
}

write.csv(
  sample_design,
  file.path(
    result_dir,
    "05_pseudobulk_sample_design.csv"
  ),
  row.names = FALSE
)

#### 05.统计各细胞亚群在每个样本中的细胞数 ####
cell_count_table <- sample_meta |>
  dplyr::count(
    hf_reference_like_final,
    sample_id,
    condition,
    replicate,
    name = "n_cells"
  ) |>
  tidyr::complete(
    hf_reference_like_final,
    sample_id = sample_order,
    fill = list(
      n_cells = 0
    )
  ) |>
  dplyr::left_join(
    sample_design |>
      dplyr::mutate(
        sample_id = as.character(
          sample_id
        )
      ),
    by = "sample_id",
    suffix = c("", ".design")
  ) |>
  dplyr::mutate(
    condition = dplyr::coalesce(
      condition,
      as.character(
        condition.design
      )
    ),
    replicate = dplyr::coalesce(
      replicate,
      as.character(
        replicate.design
      )
    )
  ) |>
  dplyr::select(
    hf_reference_like_final,
    sample_id,
    condition,
    replicate,
    n_cells
  ) |>
  dplyr::arrange(
    hf_reference_like_final,
    factor(
      sample_id,
      levels = sample_order
    )
  )

write.csv(
  cell_count_table,
  file.path(
    result_dir,
    "05_pseudobulk_cell_counts_by_sample.csv"
  ),
  row.names = FALSE
)

celltype_eligibility <- cell_count_table |>
  dplyr::group_by(
    hf_reference_like_final
  ) |>
  dplyr::summarise(
    n_cells_total = sum(n_cells),
    min_cells_any_sample = min(n_cells),
    n_samples_passing = sum(
      n_cells >= min_cells_per_sample
    ),
    all_six_samples_pass = all(
      n_cells >= min_cells_per_sample
    ),
    eligible = all_six_samples_pass,
    exclusion_reason = dplyr::case_when(
      all_six_samples_pass ~ "included",
      any(n_cells == 0) ~
        "at least one paired sample has zero cells",
      TRUE ~
        paste0(
          "at least one sample has fewer than ",
          min_cells_per_sample,
          " cells"
        )
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(eligible),
    hf_reference_like_final
  )

write.csv(
  celltype_eligibility,
  file.path(
    result_dir,
    "05_pseudobulk_celltype_eligibility.csv"
  ),
  row.names = FALSE
)

celltypes_run <- celltype_eligibility |>
  dplyr::filter(eligible) |>
  dplyr::pull(
    hf_reference_like_final
  )

if (length(celltypes_run) == 0) {
  stop(
    "没有细胞亚群满足六个样本均至少",
    min_cells_per_sample,
    "个细胞的进入标准。"
  )
}

message(
  "进入pseudobulk DESeq2分析的细胞亚群数：",
  length(celltypes_run)
)

#### 06.建立输出目录 ####
pseudobulk_root <- file.path(
  result_dir,
  "05_pseudobulk_DESeq2"
)

diagnostic_root <- file.path(
  diagnostic_plot_dir,
  "05_pseudobulk_DESeq2"
)

dir.create(
  pseudobulk_root,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  diagnostic_root,
  recursive = TRUE,
  showWarnings = FALSE
)

safe_filename <- function(x) {
  x <- gsub(
    "[^A-Za-z0-9._-]+",
    "_",
    x
  )

  x <- gsub(
    "_+",
    "_",
    x
  )

  x <- gsub(
    "^_|_$",
    "",
    x
  )

  ifelse(
    nchar(x) == 0,
    "celltype",
    x
  )
}

#### 07.辅助函数 ####
get_rna_counts <- function(object) {
  counts <- SeuratObject::LayerData(
    object,
    assay = "RNA",
    layer = "counts"
  )

  methods::as(
    counts,
    "dgCMatrix"
  )
}

aggregate_celltype_counts <- function(
    object,
    celltype_name
) {
  cells_use <- rownames(
    object@meta.data
  )[
    as.character(
      object$hf_reference_like_final
    ) == celltype_name
  ]

  object_sub <- subset(
    object,
    cells = cells_use
  )

  object_sub$sample_id <- factor(
    as.character(
      object_sub$sample_id
    ),
    levels = sample_order
  )

  aggregate_result <- Seurat::AggregateExpression(
    object_sub,
    assays = "RNA",
    group.by = "sample_id",
    return.seurat = FALSE,
    verbose = FALSE
  )

  pb_counts <- aggregate_result$RNA

  pb_counts <- pb_counts[
    ,
    sample_order,
    drop = FALSE
  ]

  pb_counts <- round(
    as.matrix(
      pb_counts
    )
  )

  storage.mode(pb_counts) <- "integer"

  pb_counts
}

add_pair_consistency <- function(
    result_table,
    normalized_counts
) {
  pair_differences <- data.frame(
    gene = rownames(normalized_counts),
    pair1_log2diff = log2(
      normalized_counts[, "X-1"] + 1
    ) - log2(
      normalized_counts[, "M-1"] + 1
    ),
    pair2_log2diff = log2(
      normalized_counts[, "X-2"] + 1
    ) - log2(
      normalized_counts[, "M-2"] + 1
    ),
    pair3_log2diff = log2(
      normalized_counts[, "X-3"] + 1
    ) - log2(
      normalized_counts[, "M-3"] + 1
    ),
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      n_pairs_X_higher = rowSums(
        dplyr::across(
          dplyr::starts_with(
            "pair"
          ),
          ~ .x > 0
        )
      ),
      n_pairs_M_higher = rowSums(
        dplyr::across(
          dplyr::starts_with(
            "pair"
          ),
          ~ .x < 0
        )
      ),
      pair_direction_consistent = dplyr::case_when(
        n_pairs_X_higher == 3 ~
          "X_higher_in_3_pairs",
        n_pairs_M_higher == 3 ~
          "M_higher_in_3_pairs",
        TRUE ~
          "not_consistent_in_3_pairs"
      )
    )

  dplyr::left_join(
    result_table,
    pair_differences,
    by = "gene"
  )
}

save_pca_plot <- function(
    dds,
    celltype_name,
    output_file
) {
  vst_object <- DESeq2::vst(
    dds,
    blind = FALSE
  )

  pca_data <- DESeq2::plotPCA(
    vst_object,
    intgroup = c(
      "condition",
      "replicate"
    ),
    returnData = TRUE
  )

  percent_var <- round(
    100 * attr(
      pca_data,
      "percentVar"
    )
  )

  p <- ggplot2::ggplot(
    pca_data,
    ggplot2::aes(
      x = PC1,
      y = PC2,
      color = condition,
      label = name
    )
  ) +
    ggplot2::geom_point(
      size = 3
    ) +
    ggplot2::geom_text(
      vjust = -0.8,
      size = 3
    ) +
    ggplot2::labs(
      title = celltype_name,
      x = paste0(
        "PC1: ",
        percent_var[1],
        "% variance"
      ),
      y = paste0(
        "PC2: ",
        percent_var[2],
        "% variance"
      ),
      color = "Condition"
    ) +
    ggplot2::theme_classic()

  paper_ggsave(
    output_file,
    p,
    width = 6,
    height = 5,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

save_ma_plot <- function(
    result_object,
    celltype_name,
    output_file
) {
  grDevices::png(
    filename = output_file,
    width = 1800,
    height = 1500,
    res = 250,
    bg = "white"
  )

  DESeq2::plotMA(
    result_object,
    alpha = padj_threshold,
    main = celltype_name,
    ylim = c(-5, 5)
  )

  grDevices::dev.off()
}

save_volcano_plot <- function(
    result_table,
    celltype_name,
    output_file
) {
  plot_data <- result_table |>
    dplyr::mutate(
      minus_log10_padj = -log10(
        pmax(
          padj,
          .Machine$double.xmin
        )
      ),
      plot_class = dplyr::case_when(
        significant &
          direction == "X_up" ~
          "X_up",
        significant &
          direction == "M_up" ~
          "M_up",
        TRUE ~
          "Not_significant"
      )
    )

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = log2FoldChange_shrunken,
      y = minus_log10_padj,
      color = plot_class
    )
  ) +
    ggplot2::geom_point(
      alpha = 0.65,
      size = 1.2
    ) +
    ggplot2::geom_vline(
      xintercept = c(
        -abs_log2fc_threshold,
        abs_log2fc_threshold
      ),
      linetype = 2
    ) +
    ggplot2::geom_hline(
      yintercept = -log10(
        padj_threshold
      ),
      linetype = 2
    ) +
    ggplot2::labs(
      title = paste0(
        celltype_name,
        ": X vs M"
      ),
      x = "Shrunken log2 fold change",
      y = "-log10 adjusted P value",
      color = NULL
    ) +
    ggplot2::theme_classic()

  paper_ggsave(
    output_file,
    p,
    width = 6.5,
    height = 5.5,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

#### 08.逐细胞亚群运行pseudobulk DESeq2 ####
all_result_list <- list()
summary_list <- list()

for (celltype_name in celltypes_run) {
  message(
    "开始分析：",
    celltype_name
  )

  celltype_safe <- safe_filename(
    celltype_name
  )

  celltype_dir <- file.path(
    pseudobulk_root,
    celltype_safe
  )

  celltype_plot_dir <- file.path(
    diagnostic_root,
    celltype_safe
  )

  dir.create(
    celltype_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dir.create(
    celltype_plot_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  pb_counts <- aggregate_celltype_counts(
    object = seu,
    celltype_name = celltype_name
  )

  if (
    !identical(
      colnames(pb_counts),
      sample_order
    )
  ) {
    stop(
      celltype_name,
      "：pseudobulk矩阵列顺序与预期样本顺序不一致。"
    )
  }

  write.csv(
    as.data.frame(pb_counts) |>
      tibble::rownames_to_column(
        "gene"
      ),
    file.path(
      celltype_dir,
      "01_pseudobulk_raw_counts.csv"
    ),
    row.names = FALSE
  )

  col_data <- data.frame(
    row.names = sample_order,
    sample_id = factor(
      sample_order,
      levels = sample_order
    ),
    condition = factor(
      c(
        "M", "M", "M",
        "X", "X", "X"
      ),
      levels = condition_levels
    ),
    replicate = factor(
      c(
        "1", "2", "3",
        "1", "2", "3"
      ),
      levels = replicate_levels
    )
  )

  write.csv(
    tibble::rownames_to_column(
      col_data,
      "sample"
    ),
    file.path(
      celltype_dir,
      "02_sample_metadata.csv"
    ),
    row.names = FALSE
  )

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData = col_data,
    design = ~ replicate + condition
  )

  keep_gene <- rowSums(
    DESeq2::counts(dds) >=
      min_count_per_gene
  ) >= min_samples_with_count

  dds <- dds[
    keep_gene,
  ]

  if (nrow(dds) == 0) {
    warning(
      celltype_name,
      "：基因过滤后没有基因，跳过。"
    )

    next
  }

  dds <- DESeq2::DESeq(
    dds,
    quiet = TRUE
  )

  result_raw <- DESeq2::results(
    dds,
    contrast = c(
      "condition",
      "X",
      "M"
    ),
    alpha = padj_threshold
  )

  coefficient_name <- grep(
    "^condition_X_vs_M$",
    DESeq2::resultsNames(dds),
    value = TRUE
  )

  if (length(coefficient_name) != 1) {
    stop(
      celltype_name,
      "：未能唯一识别condition_X_vs_M系数。resultsNames：",
      paste(
        DESeq2::resultsNames(dds),
        collapse = ", "
      )
    )
  }

  result_shrunken <- DESeq2::lfcShrink(
    dds,
    coef = coefficient_name,
    type = "normal"
  )

  result_table <- as.data.frame(
    result_raw
  ) |>
    tibble::rownames_to_column(
      "gene"
    ) |>
    dplyr::rename(
      log2FoldChange_raw =
        log2FoldChange,
      lfcSE_raw = lfcSE,
      stat_raw = stat,
      pvalue_raw = pvalue,
      padj_raw = padj
    ) |>
    dplyr::left_join(
      as.data.frame(
        result_shrunken
      ) |>
        tibble::rownames_to_column(
          "gene"
        ) |>
        dplyr::select(
          gene,
          log2FoldChange_shrunken =
            log2FoldChange,
          lfcSE_shrunken =
            lfcSE
        ),
      by = "gene"
    ) |>
    dplyr::mutate(
      celltype = celltype_name,
      comparison = "X_vs_M",
      padj = padj_raw,
      significant = (
        !is.na(padj_raw) &
          padj_raw < padj_threshold &
          abs(
            log2FoldChange_shrunken
          ) >= abs_log2fc_threshold
      ),
      direction = dplyr::case_when(
        significant &
          log2FoldChange_shrunken > 0 ~
          "X_up",
        significant &
          log2FoldChange_shrunken < 0 ~
          "M_up",
        TRUE ~
          "Not_significant"
      )
    )

  normalized_counts <- DESeq2::counts(
    dds,
    normalized = TRUE
  )

  result_table <- add_pair_consistency(
    result_table = result_table,
    normalized_counts = normalized_counts
  ) |>
    dplyr::arrange(
      dplyr::desc(significant),
      padj,
      dplyr::desc(
        abs(
          log2FoldChange_shrunken
        )
      )
    )

  write.csv(
    result_table,
    file.path(
      celltype_dir,
      "03_DESeq2_results_X_vs_M.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    as.data.frame(
      normalized_counts
    ) |>
      tibble::rownames_to_column(
        "gene"
      ),
    file.path(
      celltype_dir,
      "04_DESeq2_normalized_counts.csv"
    ),
    row.names = FALSE
  )

  saveRDS(
    dds,
    file.path(
      celltype_dir,
      "05_DESeq2_dds.rds"
    )
  )

  if (isTRUE(save_diagnostic_plots)) {
    save_pca_plot(
      dds = dds,
      celltype_name = celltype_name,
      output_file = file.path(
        celltype_plot_dir,
        "01_pseudobulk_PCA.png"
      )
    )

    save_ma_plot(
      result_object = result_raw,
      celltype_name = celltype_name,
      output_file = file.path(
        celltype_plot_dir,
        "02_MA_plot.png"
      )
    )

    save_volcano_plot(
      result_table = result_table,
      celltype_name = celltype_name,
      output_file = file.path(
        celltype_plot_dir,
        "03_volcano_X_vs_M.png"
      )
    )
  }

  all_result_list[[
    celltype_name
  ]] <- result_table

  cell_count_sub <- cell_count_table |>
    dplyr::filter(
      hf_reference_like_final ==
        celltype_name
    )

  summary_list[[
    celltype_name
  ]] <- data.frame(
    celltype = celltype_name,
    n_genes_tested = nrow(result_table),
    n_DEG_total = sum(
      result_table$significant,
      na.rm = TRUE
    ),
    n_X_up = sum(
      result_table$direction ==
        "X_up",
      na.rm = TRUE
    ),
    n_M_up = sum(
      result_table$direction ==
        "M_up",
      na.rm = TRUE
    ),
    min_cells_per_sample = min(
      cell_count_sub$n_cells
    ),
    total_cells = sum(
      cell_count_sub$n_cells
    ),
    stringsAsFactors = FALSE
  )
}

#### 09.合并所有细胞亚群结果 ####
if (length(all_result_list) == 0) {
  stop(
    "所有细胞亚群均未成功完成DESeq2分析。"
  )
}

all_results <- dplyr::bind_rows(
  all_result_list
)

all_significant <- all_results |>
  dplyr::filter(significant)

deg_summary <- dplyr::bind_rows(
  summary_list
) |>
  dplyr::arrange(
    dplyr::desc(n_DEG_total),
    celltype
  )

write.csv(
  all_results,
  file.path(
    result_dir,
    "05_pseudobulk_DESeq2_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  all_significant,
  file.path(
    result_dir,
    "05_pseudobulk_DESeq2_significant_DEGs.csv"
  ),
  row.names = FALSE
)

write.csv(
  deg_summary,
  file.path(
    result_dir,
    "05_pseudobulk_DESeq2_summary.csv"
  ),
  row.names = FALSE
)

saveRDS(
  all_result_list,
  file.path(
    rds_dir,
    "05_T2_pseudobulk_DESeq2_results.rds"
  )
)

#### 10.记录分析参数 ####
analysis_parameters <- data.frame(
  parameter = c(
    "comparison",
    "design",
    "min_cells_per_sample",
    "min_count_per_gene",
    "min_samples_with_count",
    "padj_threshold",
    "abs_log2fc_threshold",
    "lfc_shrinkage"
  ),
  value = c(
    "X_vs_M",
    "~ replicate + condition",
    min_cells_per_sample,
    min_count_per_gene,
    min_samples_with_count,
    padj_threshold,
    abs_log2fc_threshold,
    "DESeq2 normal"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  analysis_parameters,
  file.path(
    result_dir,
    "05_pseudobulk_DESeq2_parameters.csv"
  ),
  row.names = FALSE
)

message(
  "pseudobulk DESeq2分析完成。正式纳入细胞亚群数：",
  nrow(deg_summary),
  "；全部结果：",
  file.path(
    result_dir,
    "05_pseudobulk_DESeq2_all_results.csv"
  )
)
