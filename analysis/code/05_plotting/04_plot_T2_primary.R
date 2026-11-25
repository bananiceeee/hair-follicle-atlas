source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### T2小鼠单细胞统一绘图脚本 ####

#### 01.全局参数 ####
project_dir <- "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39"
seurat_rds <- file.path(
  project_dir,
  "rds",
  "04_T2_annotated_final.rds"
)

result_dir <- file.path(
  project_dir,
  "results"
)

plot_root <- "D:/Desktop/water/AROH_thesis_archive/figures/Fig4"

dir.create(file.path(plot_root, "source_data"), recursive = TRUE, showWarnings = FALSE)

plot_dirs <- list(
  qc = file.path(plot_root, "supplement/03_QC"),
  umap = file.path(plot_root, "main"),
  by_sample = file.path(plot_root, "supplement"),
  marker = file.path(plot_root, "main"),
  full_marker = file.path(plot_root, "supplement/05_full_marker_panels"),
  composition = file.path(plot_root, "main"),
  candidate = file.path(plot_root, "supplement/06_candidate_expression")
)

invisible(
  lapply(
    plot_dirs,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

#### 02.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(scales)
})

has_scp <- requireNamespace(
  "SCP",
  quietly = TRUE
)

#### 03.读取对象 ####
if (!file.exists(seurat_rds)) {
  stop("未找到最终注释对象：", seurat_rds)
}

# Default to the specified T2 RDS, even if another dataset is named seu.
# For repeated edits in this session, explicitly set:
# options(aroh.reuse_T2_primary = TRUE)
reuse_T2_primary <- isTRUE(getOption("aroh.reuse_T2_primary", FALSE))
if (!reuse_T2_primary) {
  seu <- readRDS(seurat_rds)
  attr(seu, "aroh_input_rds") <- normalizePath(seurat_rds, winslash = "/", mustWork = TRUE)
} else {
  expected_input <- normalizePath(seurat_rds, winslash = "/", mustWork = TRUE)
  if (!exists("seu", inherits = FALSE) ||
      !inherits(seu, "Seurat") ||
      !identical(attr(seu, "aroh_input_rds"), expected_input)) {
    stop("当前seu不是本脚本加载的T2对象。请设置options(aroh.reuse_T2_primary = FALSE)后重新运行。")
  }
}

required_meta <- c(
  "sample_id", "condition", "seurat_clusters",
  "celltype_major_final", "final_celltype_label"
)
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop("T2对象缺少metadata列：", paste(missing_meta, collapse = ", "),
       "；输入文件：", seurat_rds)
}
if (!"umap" %in% names(seu@reductions)) {
  stop("最终注释对象中未检测到umap降维结果。")
}

seu$condition <- factor(as.character(seu$condition), levels = c("M", "X"))
seu$sample_id <- factor(
  as.character(seu$sample_id),
  levels = c("M-1", "M-2", "M-3", "X-1", "X-2", "X-3")
)

# Publication metadata reconciliation is applied only in memory. The original
# RDS contains obsolete major/fine fields (e.g. epithelial c1/c2 called
# mesenchymal, fibroblast c13 called melanocyte). Preserve the already adopted
# hf_reference_like_final names and cluster membership; never write this RDS.
seu <- paper_apply_annotation(seu, "mouse_primary")
message("已应用论文注释表：c5=uHF，c12=CP；仅更新内存显示字段，不写回原RDS。")
seu <- paper_use_existing_data(seu, assay = "RNA")

#### 04.绘图与保存函数 ####
# 最终文章图保存PDF和600 dpi PNG；
# QC也成对保存PDF和PNG。

save_plot_pair <- function(
    plot_object,
    out_dir,
    filename,
    width = 8,
    height = 6
) {
  paper_ggsave(
    file.path(out_dir, paste0(filename, ".pdf")),
    plot_object,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )

  paper_ggsave(
    file.path(out_dir, paste0(filename, ".png")),
    plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

save_qc_png <- function(
    plot_object,
    out_dir,
    filename,
    width = 8,
    height = 6
) {
  paper_ggsave(
    file.path(out_dir, paste0(filename, ".png")),
    plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

theme_T2 <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.key = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(
        fill = "white",
        color = NA
      )
    )
}

add_count_label <- function(
    object,
    group_by
) {
  group_value <- as.character(
    object@meta.data[[group_by]]
  )
  count_table <- table(
    group_value,
    useNA = "no"
  )

  count_label <- paste0(
    group_value,
    " (",
    unname(count_table[group_value]),
    ")"
  )

  original_levels <- if (
    is.factor(object@meta.data[[group_by]])
  ) {
    levels(object@meta.data[[group_by]])
  } else {
    unique(group_value)
  }

  label_levels <- paste0(
    original_levels,
    " (",
    unname(count_table[original_levels]),
    ")"
  )

  new_col <- paste0(
    group_by,
    "_with_n"
  )

  object[[new_col]] <- factor(
    count_label,
    levels = label_levels
  )

  list(
    object = object,
    group_by = new_col
  )
}

plot_umap <- function(
    object,
    group_by,
    label = TRUE,
    title = NULL,
    colors = NULL,
    legend_count = TRUE
) {
  object_plot <- object
  group_plot <- group_by

  if (legend_count) {
    count_result <- add_count_label(
      object_plot,
      group_by
    )
    object_plot <- count_result$object
    group_plot <- count_result$group_by
  }

  if (!is.null(colors) && legend_count) {
    raw <- as.character(object@meta.data[[group_by]])
    decorated <- as.character(object_plot@meta.data[[group_plot]])
    lookup <- unique(data.frame(raw, decorated))
    if (anyNA(colors[lookup$raw])) stop("Incomplete palette for ", group_by)
    colors <- stats::setNames(unname(colors[lookup$raw]), lookup$decorated)
  }
  if (has_scp) {
    p <- tryCatch(
      SCP::CellDimPlot(
        srt = object_plot,
        group.by = group_plot,
        reduction = "umap",
        label = label,
        pt.size = 0.45, raster = FALSE,
        theme_use = "theme_blank"
      ),
      error = function(e) NULL
    )
  } else {
    p <- NULL
  }

  if (is.null(p)) {
    p <- Seurat::DimPlot(
      object_plot,
      reduction = "umap",
      group.by = group_plot,
      label = label,
      repel = TRUE,
      raster = FALSE, pt.size = 0.45
    ) +
      ggplot2::theme_void()
  }

  if (!is.null(colors)) {
    p <- p +
      ggplot2::scale_color_manual(
        values = colors,
        drop = FALSE
      )
  }

  p +
    ggplot2::ggtitle(title) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      legend.title = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(
        fill = "white",
        color = NA
      )
    )
}

#### 05.最终对象QC图和逐细胞QC前后对照 ####
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/qc_before_after.R")
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
sample_labels <- c("X-1" = "L1", "X-2" = "L2", "X-3" = "L3",
                   "M-1" = "H1", "M-2" = "H2", "M-3" = "H3")
qc_final <- seu[[]][, c("sample_id", qc_features), drop = FALSE]
qc_final$stage <- "Final retained cells"
qc_palette <- c("Before QC" = "#A7B5C4", "Final retained cells" = "#537FAB")
sample_for_qc <- function(ids) factor(unname(sample_labels[as.character(ids)]),
                                      levels = unname(sample_labels))
qc_final$sample_id <- sample_for_qc(qc_final$sample_id)
paper_ggsave(file.path(plot_dirs$qc, "01_final_QC_violin.pdf"),
  paper_qc_violin(qc_final, "sample_id", qc_features, "Final retained cells", qc_palette),
  width = 165, height = 56, units = "mm", bg = "white")
qc_before <- paper_mouse_pre_qc(project_dir)
qc_before$sample_id <- sample_for_qc(qc_before$sample_id)
qc_before$stage <- "Before QC"
paper_ggsave(file.path(plot_dirs$qc, "02_QC_before_vs_final_violin.pdf"),
  paper_qc_violin(rbind(qc_before, qc_final), "sample_id", qc_features,
    c("Before QC", "Final retained cells"), qc_palette),
  width = 165, height = 106, units = "mm", bg = "white")

#### 06.UMAP图 ####
hf_atlas_colors <- c(
  "Suprabasal IFE" = "#A6CEE3", "Immune" = "#1F78B4",
  "Basal IFE" = "#B2DF8A", "ORS" = "#33A02C",
  "Terminal IFE" = "#FDBF6F", "ORS/HFSC_like" = "#E31A1C",
  "uHF" = "#FF7F00", "CP" = "#9C6BB5",
  "Cycling basal" = "#FB9A99", "FIB" = "#B15928",
  "Mixed" = "#CAB2D6", "IRS/CX" = "#FFFF99"
)
condition_levels <- c("M", "X")
condition_colors <- c(
  M = "#D55E00",
  X = "#0072B2"
)

umap_specs <- list(
  list(
    group_by = "seurat_clusters",
    label = TRUE,
    filename = "01_UMAP_cluster",
    title = "T2 clusters",
    colors = NULL
  ),
  list(
    group_by = "sample_id",
    label = FALSE,
    filename = "02_UMAP_sample",
    title = "T2 samples",
    colors = NULL
  ),
  list(
    group_by = "condition",
    label = FALSE,
    filename = "03_UMAP_condition",
    title = "Hair-density sites",
    colors = condition_colors
  ),
  list(
    group_by = "celltype_major_final",
    label = TRUE,
    filename = "04_UMAP_major_celltype",
    title = "Major cell type",
    colors = NULL
  ),
  list(
    group_by = "celltype_sub_final",
    label = TRUE,
    filename = "05_UMAP_cell_subtype",
    title = "Cell subtype",
    colors = NULL
  ),
  list(
    group_by = "hf_reference_like_final",
    label = TRUE,
    filename = "06_UMAP_hf_reference_like_final",
    title = "Cell type",
    colors = hf_atlas_colors
  )
)

for (spec in umap_specs) {
  if (
    spec$group_by %in%
      colnames(seu@meta.data)
  ) {
    if (spec$group_by == "hf_reference_like_final") {
      # Use the same named palette order (and thus IDs) as the split panel C.
      p <- paper_atlas_umap(seu, spec$group_by, hf_atlas_colors, point_size = 0.64)
      save_plot_pair(p, plot_dirs$umap, spec$filename,
                     width = 145 / 25.4, height = 113 / 25.4)
      next
    }
    if (spec$group_by == "condition") {
      p <- paper_atlas_umap(seu, "condition", condition_colors[c("X", "M")],
        number = FALSE, legend_title = "Density", legend_labels = c(X = "L", M = "H"))
      save_plot_pair(p, plot_dirs$umap, spec$filename,
                     width = 138 / 25.4, height = 112 / 25.4)
      next
    }
    p <- plot_umap(
      object = seu,
      group_by = spec$group_by,
      label = spec$label,
      title = spec$title,
      colors = spec$colors,
      legend_count = TRUE
    )

    save_plot_pair(
      p,
      if (spec$group_by == "sample_id") plot_dirs$by_sample else plot_dirs$umap,
      spec$filename,
      width = 7,
      height = 5.5
    )
  }
}

#### 06b. Primary cell types by hair-density condition ####
p_split <- paper_atlas_umap(seu, "hf_reference_like_final", hf_atlas_colors,
                            split_by = "condition")
save_plot_pair(p_split, plot_dirs$umap, "07_UMAP_hf_reference_like_final_M_X",
               width = 175 / 25.4, height = 94 / 25.4)

if (isTRUE(getOption("aroh.full_marker_panels", FALSE))) {
#### 07.Custom marker DotPlot ####
marker_match_file <- file.path(
  result_dir,
  "03_custom_marker_match_table.csv"
)

if (file.exists(marker_match_file)) {
  
  marker_match <- read.csv(
    marker_match_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) |>
    dplyr::mutate(
      marker_group = trimws(
        as.character(marker_group)
      ),
      matched_gene = trimws(
        as.character(matched_gene)
      ),
      # Re-resolve original queries instead of trusting historical match tables
      # that incorrectly mapped both KRTAP11-1 and KRTAP3-1 to Krtap17-1.
      matched_gene = rownames(seu[["SCT"]])[
        match(toupper(gsub("[^A-Za-z0-9]", "", marker_query)),
              toupper(gsub("[^A-Za-z0-9]", "", rownames(seu[["SCT"]]))))
      ],
      marker_order = dplyr::row_number()
    ) |>
    dplyr::filter(
      !is.na(marker_group),
      marker_group != "",
      !is.na(matched_gene),
      matched_gene != "",
      matched_gene %in% rownames(seu[["SCT"]])
    ) |>
    dplyr::arrange(marker_order) |>
    dplyr::distinct(
      marker_group,
      matched_gene,
      .keep_all = TRUE
    )
  
  marker_group_list <- split(
    marker_match,
    marker_match$marker_group
  )
  
  for (
    marker_group_name in names(marker_group_list)
  ) {
    
    marker_sub <- marker_group_list[[marker_group_name]]
    
    features_use <- unique(
      marker_sub$matched_gene
    )
    
    if (length(features_use) == 0) {
      warning(
        marker_group_name,
        "：没有有效marker，跳过。"
      )
      next
    }
    
    p_marker <- Seurat::DotPlot(
      object = seu,
      features = features_use,
      assay = "SCT",
      group.by = "seurat_clusters"
    ) +
      ggplot2::labs(
        title = marker_group_name,
        x = NULL,
        y = "Cluster",
        color = "Average Expression",
        size = "Percent Expressed"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          hjust = 0.5,
          face = "bold"
        ),
        axis.text.x = ggplot2::element_text(
          angle = 45,
          hjust = 1
        )
      )
    
    marker_file_name <- gsub(
      "[^A-Za-z0-9._-]+",
      "_",
      marker_group_name
    )
    
    save_plot_pair(
      p_marker,
      plot_dirs$full_marker,
      paste0(
        "marker_DotPlot_",
        marker_file_name
      ),
      width = max(
        7,
        length(features_use) * 0.55 + 3
      ),
      height = 8
    )
  }
}



}

#### 08.正文marker与原始cluster核对图（共享panel） ####
selected_marker_groups <- paper_marker_panels("mouse_primary")
selected_celltype_order <- paper_celltype_order("mouse_primary")
paper_export_marker_views(seu, "mouse_primary", plot_dirs$marker,
  "03_selected_celltype_marker_DotPlot", file.path(plot_root, "supplement/04_annotation_markers"),
  file.path(plot_root, "source_data"), "hf_reference_like_final", "seurat_clusters")

#### 09.细胞组成分析 ####
# 使用hf_reference_like_final作为细胞亚群列；
# 颜色与hf_reference_like_final UMAP保持一致；
# 细胞类型顺序与精选DotPlot保持一致；
# 输出：
# 1) X/M分组细胞数柱状图
# 2) X/M分组细胞比例甜甜圈图
# 3) X-1/X-2/X-3/M-1/M-2/M-3细胞数柱状图
# 4) X-1/X-2/X-3/M-1/M-2/M-3细胞比例甜甜圈图

composition_celltype_col <- "hf_reference_like_final"

if (!composition_celltype_col %in% colnames(seu@meta.data)) {
  stop(
    "对象metadata中缺少细胞类型列：",
    composition_celltype_col
  )
}

composition_celltype_order <- paper_celltype_order("mouse_primary")

composition_celltype_values <- as.character(
  seu@meta.data[[composition_celltype_col]]
)

composition_celltype_order <- composition_celltype_order[
  composition_celltype_order %in%
    unique(composition_celltype_values)
]

composition_extra_celltypes <- setdiff(
  unique(composition_celltype_values),
  c(composition_celltype_order, NA, "")
)

composition_celltype_order <- c(
  composition_celltype_order,
  composition_extra_celltypes
)

composition_colors <- c(
  "Suprabasal IFE" = "#A6CEE3",
  "Basal IFE" = "#B2DF8A",
  "Terminal IFE" = "#FDBF6F",
  "TAC/Matrix" = "#FB9A99",
  "IRS/CX" = "#FFFF99",
  "ORS" = "#33A02C",
  "Krt79+ ORS" = "#FF7F00",
  "ORS/HFSC_like" = "#E31A1C",
  "Melanocyte" = "#6A3D9A",
  "uHF" = "#FF7F00", "CP" = "#9C6BB5",
  "Cycling basal" = "#FB9A99", "FIB" = "#B15928",
  "Mixed" = "#CAB2D6",
  "Immune" = "#1F78B4"
)

composition_colors <- composition_colors[
  names(composition_colors) %in%
    composition_celltype_order
]

composition_missing_colors <- setdiff(
  composition_celltype_order,
  names(composition_colors)
)

if (length(composition_missing_colors) > 0) {
  composition_extra_colors <- stats::setNames(
    grDevices::gray.colors(
      n = length(composition_missing_colors),
      start = 0.35,
      end = 0.75
    ),
    composition_missing_colors
  )
  
  composition_colors <- c(
    composition_colors,
    composition_extra_colors
  )
}

seu@meta.data[[composition_celltype_col]] <- factor(
  composition_celltype_values,
  levels = composition_celltype_order
)

composition_condition_order <- c(
  "X",
  "M"
)

composition_sample_order <- c(
  "X-1",
  "X-2",
  "X-3",
  "M-1",
  "M-2",
  "M-3"
)

#### 09.1 按X/M分组统计 ####
composition_condition_df <- seu@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::filter(
    !is.na(.data[[composition_celltype_col]]),
    .data[[composition_celltype_col]] != "",
    !is.na(condition),
    condition != ""
  ) |>
  dplyr::mutate(
    condition = factor(
      as.character(condition),
      levels = composition_condition_order
    ),
    celltype = factor(
      as.character(.data[[composition_celltype_col]]),
      levels = composition_celltype_order
    )
  ) |>
  dplyr::count(
    condition,
    celltype,
    name = "n_cells"
  ) |>
  tidyr::complete(
    condition,
    celltype,
    fill = list(
      n_cells = 0
    )
  ) |>
  dplyr::group_by(condition) |>
  dplyr::mutate(
    total_cells = sum(n_cells),
    proportion = dplyr::if_else(
      total_cells > 0,
      n_cells / total_cells,
      0
    ),
    percent_label = paste0(
      celltype,
      " (",
      sprintf("%.2f", proportion * 100),
      "%)"
    )
  ) |>
  dplyr::ungroup()

write.csv(
  composition_condition_df,
  file.path(
    file.path(plot_root, "source_data"),
    "06_cell_composition_by_condition.csv"
  ),
  row.names = FALSE
)

#### 09.2 X/M分组细胞数柱状图 ####
p_condition_bar <- ggplot2::ggplot(
  composition_condition_df,
  ggplot2::aes(
    x = celltype,
    y = n_cells,
    fill = celltype
  )
) +
  ggplot2::geom_col(
    width = 0.72
  ) +
  ggplot2::facet_wrap(
    ~condition,
    nrow = 1,
    labeller = ggplot2::as_labeller(c(X = "L", M = "H"))
  ) +
  ggplot2::scale_fill_manual(
    values = composition_colors,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0, 0.08)
    )
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Cell number",
    fill = "Cell type"
  ) +
  theme_T2(
    base_size = 11
  ) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 12
    ),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "right"
  )

save_plot_pair(
  p_condition_bar,
  plot_dirs$composition,
  "01_condition_cell_number_bar",
  width = 7,
  height = 3
)

#### 09.3 X/M分组细胞比例甜甜圈图 ####
p_condition_donut <- ggplot2::ggplot(
  composition_condition_df,
  ggplot2::aes(
    x = 2,
    y = proportion,
    fill = celltype
  )
) +
  ggplot2::geom_col(
    width = 1,
    color = "white",
    linewidth = 0.35
  ) +
  ggplot2::coord_polar(
    theta = "y"
  ) +
  ggplot2::xlim(
    0.5,
    2.5
  ) +
  ggplot2::facet_wrap(
    ~condition,
    nrow = 1,
    labeller = ggplot2::as_labeller(c(X = "L", M = "H"))
  ) +
  ggplot2::scale_fill_manual(
    values = composition_colors,
    drop = FALSE
  ) +
  ggplot2::labs(
    x = NULL,
    y = NULL,
    fill = "Cell type"
  ) +
  ggplot2::theme_void(
    base_size = 11
  ) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold"
    ),
    plot.background = ggplot2::element_rect(
      fill = "white",
      color = NA
    )
  )

save_plot_pair(
  p_condition_donut,
  plot_dirs$composition,
  "02_condition_cell_proportion_donut",
  width = 9,
  height = 4.8
)

#### 09.4 按X-1/X-2/X-3/M-1/M-2/M-3统计 ####
sample_condition_map <- seu@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::mutate(
    sample_id = as.character(sample_id),
    condition = as.character(condition)
  ) |>
  dplyr::filter(
    !is.na(sample_id),
    sample_id != "",
    !is.na(condition),
    condition != ""
  ) |>
  dplyr::distinct(
    sample_id,
    condition
  )

composition_sample_df <- seu@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::filter(
    !is.na(.data[[composition_celltype_col]]),
    .data[[composition_celltype_col]] != "",
    !is.na(sample_id),
    sample_id != ""
  ) |>
  dplyr::mutate(
    sample_id = factor(
      as.character(sample_id),
      levels = composition_sample_order
    ),
    celltype = factor(
      as.character(.data[[composition_celltype_col]]),
      levels = composition_celltype_order
    )
  ) |>
  dplyr::count(
    sample_id,
    celltype,
    name = "n_cells"
  ) |>
  tidyr::complete(
    sample_id,
    celltype,
    fill = list(
      n_cells = 0
    )
  ) |>
  dplyr::left_join(
    sample_condition_map |>
      dplyr::mutate(
        sample_id = factor(
          sample_id,
          levels = composition_sample_order
        ),
        condition = factor(
          condition,
          levels = composition_condition_order
        )
      ),
    by = "sample_id"
  ) |>
  dplyr::mutate(
    sample_id = factor(
      as.character(sample_id),
      levels = composition_sample_order
    ),
    condition = factor(
      as.character(condition),
      levels = composition_condition_order
    ),
    celltype = factor(
      as.character(celltype),
      levels = composition_celltype_order
    )
  ) |>
  dplyr::group_by(sample_id) |>
  dplyr::mutate(
    total_cells = sum(n_cells),
    proportion = dplyr::if_else(
      total_cells > 0,
      n_cells / total_cells,
      0
    ),
    percent_label = paste0(
      celltype,
      " (",
      sprintf("%.2f", proportion * 100),
      "%)"
    )
  ) |>
  dplyr::ungroup()

write.csv(
  composition_sample_df,
  file.path(
    file.path(plot_root, "source_data"),
    "06_cell_composition_by_sample.csv"
  ),
  row.names = FALSE
)

#### 09.5 X-1/X-2/X-3/M-1/M-2/M-3细胞数柱状图 ####
p_sample_bar <- ggplot2::ggplot(
  composition_sample_df,
  ggplot2::aes(
    x = celltype,
    y = n_cells,
    fill = celltype
  )
) +
  ggplot2::geom_col(
    width = 0.72
  ) +
  ggplot2::facet_wrap(
    ~sample_id,
    nrow = 2,
    labeller = ggplot2::as_labeller(sample_labels)
  ) +
  ggplot2::scale_fill_manual(
    values = composition_colors,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0, 0.08)
    )
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Cell number",
    fill = "Cell type"
  ) +
  theme_T2(
    base_size = 10
  ) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 11
    ),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 8
    ),
    legend.position = "right"
  )

save_plot_pair(
  p_sample_bar,
  plot_dirs$by_sample,
  "03_sample_cell_number_bar",
  width = 14,
  height = 8
)

#### 09.6 X-1/X-2/X-3/M-1/M-2/M-3细胞比例甜甜圈图 ####
p_sample_donut <- ggplot2::ggplot(
  composition_sample_df,
  ggplot2::aes(
    x = 2,
    y = proportion,
    fill = celltype
  )
) +
  ggplot2::geom_col(
    width = 1,
    color = "white",
    linewidth = 0.3
  ) +
  ggplot2::coord_polar(
    theta = "y"
  ) +
  ggplot2::xlim(
    0.5,
    2.5
  ) +
  ggplot2::facet_wrap(
    ~sample_id,
    nrow = 2,
    labeller = ggplot2::as_labeller(sample_labels)
  ) +
  ggplot2::scale_fill_manual(
    values = composition_colors,
    drop = FALSE
  ) +
  ggplot2::labs(
    x = NULL,
    y = NULL,
    fill = "Cell type"
  ) +
  ggplot2::theme_void(
    base_size = 10
  ) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold"
    ),
    plot.background = ggplot2::element_rect(
      fill = "white",
      color = NA
    )
  )

save_plot_pair(
  p_sample_donut,
  plot_dirs$by_sample,
  "04_sample_cell_proportion_donut",
  width = 11,
  height = 7.5
)


#### 10.候选基因DotPlot ####
candidate_match_file <- file.path(
  result_dir,
  "05_candidate_gene_match_table.csv"
)

if (file.exists(candidate_match_file)) {
  candidate_match <- read.csv(
    candidate_match_file,
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(
      !is.na(matched_gene),
      matched_gene != "",
      toupper(matched_gene) %in% c("ATP6V1B1", "GJA1", "GPRC5D")
    )

  if (nrow(candidate_match) > 0) {
    Seurat::DefaultAssay(seu) <- "RNA"
    seu <- paper_use_existing_data(
      seu,
      verbose = FALSE
    )

    p_candidate <- Seurat::DotPlot(
      seu,
      features = candidate_match$matched_gene,
      group.by = "hf_reference_like_final",
      assay = "RNA"
    ) +
      Seurat::RotatedAxis() +
      ggplot2::theme_bw() +
      ggplot2::theme(
        axis.title = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank()
      )

    save_plot_pair(
      p_candidate,
      plot_dirs$candidate,
      "01_candidate_gene_DotPlot",
      width = 13,
      height = 7
    )
  }
}

#### 11.候选基因按实验组分面DotPlot ####
if (
  file.exists(candidate_match_file) &&
    exists("candidate_match") &&
    nrow(candidate_match) > 0
) {
  candidate_features <- unique(candidate_match$matched_gene)
  seu$celltype_condition <- interaction(
    seu$final_celltype_label,
    seu$condition,
    sep = " | ",
    drop = TRUE
  )

  p_candidate_group <- Seurat::DotPlot(
    seu,
    features = candidate_features,
    group.by = "celltype_condition",
    assay = "RNA"
  ) +
    Seurat::RotatedAxis() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::labs(
      color = "Average expression",
      size = "Percent expressed"
    )

  save_plot_pair(
    p_candidate_group,
    plot_dirs$candidate,
    "02_candidate_gene_DotPlot_by_condition",
    width = 13,
    height = max(8, length(unique(seu$celltype_condition)) * 0.28)
  )
}

qc_retention_file <- file.path(result_dir, "01_qc_summary.csv")
if (file.exists(qc_retention_file)) {
  qc_retention <- read.csv(qc_retention_file)
  retention_long <- tidyr::pivot_longer(qc_retention, cols = c(n_before_qc, n_after_qc),
                                       names_to = "stage", values_to = "cells")
  p_retention <- ggplot(retention_long, aes(sample_id, cells, fill = stage)) +
    geom_col(position = "dodge", width = 0.7) +
    scale_x_discrete(labels = sample_labels) +
    scale_fill_manual(values = c(n_before_qc = "#BBBBBB", n_after_qc = "#355C9A"),
      labels = c(n_before_qc = "Before QC", n_after_qc = "After QC (pre-doublet removal)")) +
    labs(x = NULL, y = "Cells", fill = NULL) + theme_classic(base_size = 7) +
    theme(legend.position = "bottom")
  paper_ggsave(file.path(plot_dirs$qc, "03_QC_cell_retention_before_after.pdf"), p_retention,
    width = 125, height = 65, units = "mm", bg = "white")
}
message("T2统一绘图完成：", plot_root)
