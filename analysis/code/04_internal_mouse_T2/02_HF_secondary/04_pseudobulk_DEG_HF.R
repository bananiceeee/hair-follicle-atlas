source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### T2小鼠单细胞分析：毛囊二次注释亚群pseudobulk DESeq2差异表达分析 ####

# 输入：04c_T2_HF_related_annotated.rds
# 分组列：hf_subtype_label
# 方向：M vs X
# log2FoldChange > 0：M组表达高于X组；
# log2FoldChange < 0：X组表达高于M组。
#
# DESeq2对比定义：
# contrast = c("condition", "M", "X")
# 即log2FoldChange = log2(M / X)。

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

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

#### 02.读取毛囊二次注释对象 ####
input_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

if (!file.exists(input_rds)) {
  stop("未找到毛囊二次注释对象：", input_rds)
}

seu_hf <- readRDS(input_rds)

celltype_col <- "hf_lineage_final"

required_meta <- c(
  "sample_id",
  "condition",
  "replicate",
  celltype_col
)

missing_meta <- setdiff(required_meta, colnames(seu_hf@meta.data))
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
  stop("对象中仍存在山羊chx1前缀基因；T2下游分析应只使用小鼠表达矩阵。")
}

#### 03.参数 ####
sample_order <- c(
  "M-1", "M-2", "M-3",
  "X-1", "X-2", "X-3"
)

condition_levels <- c("M", "X")
replicate_levels <- c("1", "2", "3")

min_cells_per_sample <- 10
min_count_per_gene <- 10
min_samples_with_count <- 3

padj_threshold <- 0.05
abs_log2fc_threshold <- 0.5

# 固定差异方向：M vs X。
contrast_numerator <- "M"
contrast_denominator <- "X"
contrast_label <- paste0(
  contrast_numerator,
  "_vs_",
  contrast_denominator
)

pseudobulk_root <- file.path(
  result_dir,
  "05b_pseudobulk_DESeq2_HF_subtypes"
)

diagnostic_root <- file.path(
  diagnostic_plot_dir,
  "05b_pseudobulk_DESeq2_HF_subtypes"
)

dir.create(pseudobulk_root, recursive = TRUE, showWarnings = FALSE)
dir.create(diagnostic_root, recursive = TRUE, showWarnings = FALSE)

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "celltype", x)
}

save_pca_plot <- function(dds, celltype_name, output_file) {
  vst_object <- DESeq2::vst(
    dds,
    blind = FALSE
  )

  pca_data <- DESeq2::plotPCA(
    vst_object,
    intgroup = c("condition", "replicate"),
    returnData = TRUE
  )

  percent_var <- round(
    100 * attr(pca_data, "percentVar")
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
    ggplot2::geom_point(size = 3) +
    ggplot2::geom_text(
      vjust = -0.8,
      size = 3
    ) +
    ggplot2::labs(
      title = celltype_name,
      x = paste0("PC1: ", percent_var[1], "% variance"),
      y = paste0("PC2: ", percent_var[2], "% variance"),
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

save_volcano_plot <- function(result_table, celltype_name, output_file) {
  plot_data <- result_table |>
    dplyr::mutate(
      minus_log10_padj = -log10(
        pmax(padj, .Machine$double.xmin)
      ),
      plot_class = dplyr::case_when(
        direction == "M_up" ~ "M_up",
        direction == "X_up" ~ "X_up",
        TRUE ~ "Not_significant"
      )
    )

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = log2FoldChange,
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
      yintercept = -log10(padj_threshold),
      linetype = 2
    ) +
    ggplot2::labs(
      title = paste0(celltype_name, ": ", contrast_label),
      x = "log2 fold change",
      y = "-log10 adjusted P value",
      color = NULL
    ) +
    ggplot2::scale_color_manual(
      values = c(M_up = "#D94C3D", X_up = "#355C9A", Not_significant = "#AAAAAA")
    ) +
    ggplot2::theme_bw(base_size = 7) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", linewidth = 0.4)
    )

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

#### 04.核对样本配对设计 ####
sample_meta <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::transmute(
    cell_id = cell_id,
    sample_id = as.character(sample_id),
    condition = as.character(condition),
    replicate = as.character(replicate),
    celltype = as.character(.data[[celltype_col]])
  )

observed_samples <- sort(unique(sample_meta$sample_id))
if (!setequal(observed_samples, sample_order)) {
  stop("对象中的样本名称与预期不一致。实际样本：", paste(observed_samples, collapse = ", "))
}

sample_design <- sample_meta |>
  dplyr::distinct(sample_id, condition, replicate) |>
  dplyr::mutate(
    sample_id = factor(sample_id, levels = sample_order),
    condition = factor(condition, levels = condition_levels),
    replicate = factor(replicate, levels = replicate_levels)
  ) |>
  dplyr::arrange(sample_id)

expected_design <- data.frame(
  sample_id = factor(sample_order, levels = sample_order),
  condition = factor(c("M", "M", "M", "X", "X", "X"), levels = condition_levels),
  replicate = factor(c("1", "2", "3", "1", "2", "3"), levels = replicate_levels)
)

if (!identical(as.character(sample_design$condition), as.character(expected_design$condition)) ||
    !identical(as.character(sample_design$replicate), as.character(expected_design$replicate))) {
  stop("样本配对关系与预期不一致。应为M-1/X-1、M-2/X-2、M-3/X-3配对。")
}

write.csv(
  sample_design,
  file.path(pseudobulk_root, "05b_pseudobulk_HF_sample_design.csv"),
  row.names = FALSE
)

#### 05.细胞数准入检查 ####
cell_count_table <- sample_meta |>
  dplyr::count(
    celltype,
    sample_id,
    condition,
    replicate,
    name = "n_cells"
  ) |>
  tidyr::complete(
    celltype,
    sample_id = sample_order,
    fill = list(n_cells = 0)
  ) |>
  dplyr::left_join(
    sample_design |>
      dplyr::mutate(sample_id = as.character(sample_id)),
    by = "sample_id",
    suffix = c("", ".design")
  ) |>
  dplyr::mutate(
    condition = dplyr::coalesce(condition, as.character(condition.design)),
    replicate = dplyr::coalesce(replicate, as.character(replicate.design))
  ) |>
  dplyr::select(celltype, sample_id, condition, replicate, n_cells) |>
  dplyr::arrange(celltype, factor(sample_id, levels = sample_order))

write.csv(
  cell_count_table,
  file.path(pseudobulk_root, "05b_pseudobulk_HF_cell_counts_by_sample.csv"),
  row.names = FALSE
)

celltype_eligibility <- cell_count_table |>
  dplyr::group_by(celltype) |>
  dplyr::summarise(
    n_cells_total = sum(n_cells),
    min_cells_any_sample = min(n_cells),
    n_samples_passing = sum(n_cells >= min_cells_per_sample),
    all_six_samples_pass = all(n_cells >= min_cells_per_sample),
    eligible = all_six_samples_pass,
    exclusion_reason = dplyr::case_when(
      all_six_samples_pass ~ "included",
      any(n_cells == 0) ~ "at least one paired sample has zero cells",
      TRUE ~ paste0("at least one sample has fewer than ", min_cells_per_sample, " cells")
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(dplyr::desc(eligible), celltype)

write.csv(
  celltype_eligibility,
  file.path(pseudobulk_root, "05b_pseudobulk_HF_celltype_eligibility.csv"),
  row.names = FALSE
)

celltypes_run <- celltype_eligibility |>
  dplyr::filter(eligible) |>
  dplyr::pull(celltype)

if (length(celltypes_run) == 0) {
  stop("没有毛囊二次注释亚群满足六个样本均至少", min_cells_per_sample, "个细胞的进入标准。")
}

message("进入05b pseudobulk DESeq2分析的毛囊二次亚群数：", length(celltypes_run))
cat(celltypes_run, sep = "\n")

#### 06.辅助函数 ####
get_rna_counts <- function(object) {
  if (!"RNA" %in% Seurat::Assays(object)) {
    stop("对象中不存在RNA assay。")
  }
  
  rna_assay <- object[["RNA"]]
  
  # 只有Assay5且存在多个counts layer时才进行JoinLayers。
  if (inherits(rna_assay, "Assay5")) {
    rna_layers <- SeuratObject::Layers(
      object,
      assay = "RNA",
      search = NA
    )
    
    count_layers <- grep(
      "^counts",
      rna_layers,
      value = TRUE
    )
    
    if (
      length(count_layers) > 1 &&
      "JoinLayers" %in% getNamespaceExports("SeuratObject")
    ) {
      object <- SeuratObject::JoinLayers(
        object,
        assay = "RNA"
      )
    }
  }
  
  # Assay和Assay5均统一使用LayerData读取counts。
  counts <- SeuratObject::LayerData(
    object = object,
    assay = "RNA",
    layer = "counts"
  )
  
  if (nrow(counts) == 0 || ncol(counts) == 0) {
    stop("RNA counts矩阵为空。")
  }
  
  counts <- methods::as(
    counts,
    "dgCMatrix"
  )
  
  if (
    length(counts@x) > 0 &&
    any(counts@x < 0)
  ) {
    stop("RNA counts中检测到负值，不能用于DESeq2。")
  }
  
  counts
}



aggregate_counts_by_sample <- function(object, cells_use) {
  counts <- get_rna_counts(object)
  cells_use <- intersect(cells_use, colnames(counts))
  
  if (length(cells_use) == 0) {
    stop("没有可用于聚合的细胞。")
  }
  
  meta_use <- object@meta.data[cells_use, , drop = FALSE] |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::mutate(
      sample_id = factor(as.character(sample_id), levels = sample_order)
    ) |>
    dplyr::arrange(sample_id)
  
  counts_sub <- counts[, meta_use$cell_id, drop = FALSE]
  design_mat <- Matrix::sparse.model.matrix(
    ~ 0 + sample_id,
    data = meta_use
  )
  colnames(design_mat) <- sub("^sample_id", "", colnames(design_mat))
  
  pb_counts <- counts_sub %*% design_mat

  missing_pb_samples <- setdiff(
    sample_order,
    colnames(pb_counts)
  )

  if (length(missing_pb_samples) > 0) {
    stop(
      "pseudobulk聚合后缺少样本：",
      paste(missing_pb_samples, collapse = ", ")
    )
  }

  pb_counts <- pb_counts[, sample_order, drop = FALSE]
  pb_counts <- round(as.matrix(pb_counts))

  if (any(pb_counts < 0)) {
    stop("pseudobulk计数矩阵中出现负值。")
  }

  storage.mode(pb_counts) <- "integer"
  pb_counts
}

run_deseq2_one_celltype <- function(celltype_name) {
  message("DESeq2：", celltype_name)
  
  cells_use <- rownames(seu_hf@meta.data)[
    as.character(seu_hf@meta.data[[celltype_col]]) == celltype_name
  ]
  
  pb_counts <- aggregate_counts_by_sample(seu_hf, cells_use)
  
  keep_genes <- rowSums(pb_counts >= min_count_per_gene) >= min_samples_with_count
  pb_counts <- pb_counts[keep_genes, , drop = FALSE]
  
  if (nrow(pb_counts) < 2) {
    warning(celltype_name, "：过滤后基因数少于2，跳过。")
    return(NULL)
  }
  
  coldata <- sample_design |>
    dplyr::mutate(
      sample_id = as.character(sample_id),
      condition = factor(
        as.character(condition),
        levels = condition_levels
      ),
      replicate = factor(as.character(replicate), levels = replicate_levels)
    ) |>
    as.data.frame()
  
  rownames(coldata) <- coldata$sample_id
  coldata <- coldata[colnames(pb_counts), , drop = FALSE]
  
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData = coldata,
    design = ~ replicate + condition
  )
  
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- DESeq2::results(
    dds,
    contrast = c("condition", contrast_numerator, contrast_denominator),
    alpha = padj_threshold
  )
  
  res_df <- as.data.frame(res) |>
    tibble::rownames_to_column("gene") |>
    dplyr::mutate(
      celltype = celltype_name,
      contrast = contrast_label,
      lfc_definition = "log2(M/X)",
      direction = dplyr::case_when(
        is.na(padj) ~ "NA",
        padj < padj_threshold &
          log2FoldChange >= abs_log2fc_threshold ~ "M_up",
        padj < padj_threshold &
          log2FoldChange <= -abs_log2fc_threshold ~ "X_up",
        TRUE ~ "not_significant"
      )
    ) |>
    dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange)))
  
  norm_counts <- DESeq2::counts(dds, normalized = TRUE) |>
    as.data.frame() |>
    tibble::rownames_to_column("gene")
  
  out_prefix <- safe_filename(celltype_name)
  
  write.csv(
    pb_counts,
    file.path(pseudobulk_root, paste0(out_prefix, "_pseudobulk_counts.csv"))
  )
  
  write.csv(
    norm_counts,
    file.path(pseudobulk_root, paste0(out_prefix, "_normalized_counts.csv")),
    row.names = FALSE
  )
  
  write.csv(
    res_df,
    file.path(pseudobulk_root, paste0(out_prefix, "_DESeq2_", contrast_label, ".csv")),
    row.names = FALSE
  )
  
  summary_df <- res_df |>
    dplyr::count(direction, name = "n_genes") |>
    dplyr::mutate(celltype = celltype_name)
  
  write.csv(
    summary_df,
    file.path(pseudobulk_root, paste0(out_prefix, "_DEG_summary.csv")),
    row.names = FALSE
  )

  save_pca_plot(
    dds = dds,
    celltype_name = celltype_name,
    output_file = file.path(
      diagnostic_root,
      paste0(out_prefix, "_PCA.png")
    )
  )

  save_volcano_plot(
    result_table = res_df,
    celltype_name = celltype_name,
    output_file = file.path(
      diagnostic_root,
      paste0(out_prefix, "_volcano_", contrast_label, ".png")
    )
  )
  
  png(
    file.path(diagnostic_root, paste0(out_prefix, "_MA_plot.png")),
    width = 1800,
    height = 1400,
    res = 300
  )
  DESeq2::plotMA(
    res,
    main = paste0(
      celltype_name,
      ": ",
      contrast_label
    ),
    ylim = c(-5, 5)
  )
  dev.off()
  
  res_df
}

#### 07.运行所有合格亚群 ####
all_results <- lapply(
  celltypes_run,
  run_deseq2_one_celltype
)

all_results <- all_results[!vapply(all_results, is.null, logical(1))]

if (length(all_results) > 0) {
  combined_results <- dplyr::bind_rows(all_results)
  
  write.csv(
    combined_results,
    file.path(pseudobulk_root, paste0("05b_pseudobulk_HF_all_DESeq2_results_", contrast_label, ".csv")),
    row.names = FALSE
  )
  
  combined_deg <- combined_results |>
    dplyr::filter(direction %in% c("M_up", "X_up"))
  
  write.csv(
    combined_deg,
    file.path(pseudobulk_root, paste0("05b_pseudobulk_HF_significant_DEGs_", contrast_label, ".csv")),
    row.names = FALSE
  )
  
  deg_summary <- combined_results |>
    dplyr::count(celltype, direction, name = "n_genes")
  
  write.csv(
    deg_summary,
    file.path(pseudobulk_root, paste0("05b_pseudobulk_HF_DEG_summary_", contrast_label, ".csv")),
    row.names = FALSE
  )
}

message(
  "05b完成：",
  pseudobulk_root,
  "；差异方向为 ",
  contrast_label,
  "，log2FoldChange = log2(M/X)。"
)


# ===== SECTION 08: Compact volcano plots from saved CSV =====
source("D:/Desktop/water/AROH_thesis_archive/code/05_plotting/07_plot_HF_DEG.R")
