source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### 98_plot_2ed：毛囊相关细胞二次注释正式绘图 ####
# 输入对象：
# rds/04c_T2_HF_related_annotated.rds
#
# 输出目录：
# D:/Desktop/water/AROH_thesis_archive/figures/Fig5/main
#
# 本脚本当前只负责04b整体HF UMAP和04c二次注释正式绘图。
# 04d亚群7/8三级细分相关代码暂时保留，但默认关闭。
# 一级注释绘图：同目录04_plot_T2_primary.R。

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(scales)
  library(grid)
})

has_scp <- requireNamespace("SCP", quietly = TRUE)

#### 02.路径与读取对象 ####
hf_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

if (!file.exists(hf_rds)) {
  stop("未找到毛囊二次注释对象：", hf_rds)
}

# 三级注释绘图总开关。
# 当前暂不使用亚群7/8内部三级注释，因此设为FALSE。
# 后续需要恢复时，可改为TRUE，并同时将hf_rds切换为：
# "04d_T2_HF_related_tertiary_annotated.rds"
enable_tertiary_annotation_plots <- FALSE

seu_hf <- paper_apply_annotation(readRDS(hf_rds), "mouse_secondary")

hf_plot_root <- "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/main"

hf_plot_dirs <- list(
  umap = hf_plot_root,
  umap_support = file.path(dirname(hf_plot_root), "supplement/09_annotation_UMAP"),
  marker = hf_plot_root,
  full_marker = "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/supplement/05_full_marker_panels",
  composition = hf_plot_root,
  sample_composition = file.path(dirname(hf_plot_root), "supplement/11_sample_composition"),
  candidate = hf_plot_root,
  # 暂时保留三级注释输出目录；仅在enable_tertiary_annotation_plots = TRUE时使用。
  tertiary = "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/supplement/06_tertiary_pending"
)

invisible(
  lapply(
    hf_plot_dirs,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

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

theme_T2 <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

#### 03.检查metadata ####
required_meta <- c(
  "sample_id",
  "condition",
  "replicate",
  "hf_source_label",
  "hf_subcluster",
  "hf_subtype_label"
)

missing_meta <- setdiff(required_meta, colnames(seu_hf@meta.data))
if (length(missing_meta) > 0) {
  stop("毛囊二次注释对象缺少metadata列：", paste(missing_meta, collapse = ", "))
}

umap_reduction <- if ("hf_umap" %in% names(seu_hf@reductions)) {
  "hf_umap"
} else if ("umap" %in% names(seu_hf@reductions)) {
  "umap"
} else {
  stop("毛囊二次注释对象中未检测到hf_umap或umap。")
}

seu_hf$condition <- factor(as.character(seu_hf$condition), levels = c("M", "X"))
seu_hf$sample_id <- factor(
  as.character(seu_hf$sample_id),
  levels = c("M-1", "M-2", "M-3", "X-1", "X-2", "X-3")
)

#### 04.颜色定义 ####
hf_subtype_levels <- if (is.factor(seu_hf$hf_subtype_label)) {
  levels(seu_hf$hf_subtype_label)
} else {
  unique(as.character(seu_hf$hf_subtype_label))
}

hf_subtype_levels <- hf_subtype_levels[
  hf_subtype_levels %in% unique(as.character(seu_hf$hf_subtype_label))
]

seu_hf$hf_subtype_label <- factor(
  as.character(seu_hf$hf_subtype_label),
  levels = hf_subtype_levels
)

# Shared named colours: the Python velocity plots read this same table.
hf_palette_file <- "D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_HF_celltype_colors.csv"
if (!file.exists(hf_palette_file)) {
  source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/export_HF_celltype_palette.R")
}
hf_palette <- read.csv(hf_palette_file, stringsAsFactors = FALSE)
if (anyDuplicated(hf_palette$cell_type)) stop("Duplicate cell types in the shared HF palette")
hf_palette_index <- match(hf_subtype_levels, hf_palette$cell_type)
if (anyNA(hf_palette_index)) stop("Shared HF palette does not cover all annotation labels")
hf_subtype_colors <- stats::setNames(hf_palette$color[hf_palette_index], hf_subtype_levels)

# 当前正式绘图只使用二次注释标签。
# 为尽量少改动后续代码，将active_label统一指向hf_subtype_label。
active_label_col <- "hf_subtype_label"
active_label_levels <- hf_subtype_levels
active_label_colors <- hf_subtype_colors

# 以下三级注释颜色设置暂时保留，但默认不运行。
if (enable_tertiary_annotation_plots) {
  if (!"hf_final_label" %in% colnames(seu_hf@meta.data)) {
    stop(
      "enable_tertiary_annotation_plots = TRUE，但对象缺少hf_final_label。"
    )
  }

  hf_final_levels <- if (is.factor(seu_hf$hf_final_label)) {
    levels(seu_hf$hf_final_label)
  } else {
    unique(as.character(seu_hf$hf_final_label))
  }

  hf_final_levels <- hf_final_levels[
    hf_final_levels %in% unique(as.character(seu_hf$hf_final_label))
  ]

  seu_hf$hf_final_label <- factor(
    as.character(seu_hf$hf_final_label),
    levels = hf_final_levels
  )

  hf_final_colors <- stats::setNames(
    grDevices::hcl.colors(
      n = length(hf_final_levels),
      palette = "Dark 3"
    ),
    hf_final_levels
  )
}

source_label_levels <- if (is.factor(seu_hf$hf_source_label)) {
  levels(seu_hf$hf_source_label)
} else {
  unique(as.character(seu_hf$hf_source_label))
}

source_label_colors <- stats::setNames(
  grDevices::hcl.colors(
    n = length(source_label_levels),
    palette = "Set 3"
  ),
  source_label_levels
)

condition_colors <- c(
  M = "#D55E00",
  X = "#0072B2"
)

#### 05.HF二次注释UMAP ####
plot_umap_hf <- function(
    object,
    group_by,
    filename,
    title = NULL,
    colors = NULL,
    label = TRUE,
    reduction = umap_reduction,
    out_dir = hf_plot_dirs$umap,
    width = 150 / 25.4,
    height = 120 / 25.4
) {
  if (has_scp) {
    p <- tryCatch(
      SCP::CellDimPlot(
        srt = object,
        group.by = group_by,
        reduction = reduction,
        label = label,
        pt.size = 0.35, raster = FALSE,
        theme_use = "theme_blank"
      ),
      error = function(e) NULL
    )
  } else {
    p <- NULL
  }

  if (is.null(p)) {
    p <- Seurat::DimPlot(
      object,
      reduction = reduction,
      group.by = group_by,
      label = label,
      repel = TRUE,
      raster = FALSE, pt.size = 0.35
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

  p <- p +
    ggplot2::ggtitle(title) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.title = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )

  save_plot_pair(
    p,
    out_dir,
    filename,
    width = width,
    height = height
  )

  invisible(p)
}

plot_umap_hf(
  seu_hf,
  group_by = "hf_subcluster",
  filename = "01_HF_subcluster_UMAP",
  out_dir = hf_plot_dirs$umap_support,
  title = "HF subclusters",
  colors = NULL,
  label = TRUE
)

plot_umap_hf(
  seu_hf,
  group_by = "hf_source_label",
  filename = "02_HF_source_label_UMAP",
  out_dir = hf_plot_dirs$umap_support,
  title = "HF source labels",
  colors = source_label_colors,
  label = TRUE
)

p_subtype <- paper_atlas_umap(seu_hf, "hf_subtype_label", hf_subtype_colors,
                              reduction = umap_reduction)
save_plot_pair(p_subtype, hf_plot_dirs$umap, "03_HF_subtype_UMAP",
               width = 142 / 25.4, height = 106 / 25.4)

# 三级最终标签整体UMAP暂时保留，默认关闭。
if (enable_tertiary_annotation_plots) {
  plot_umap_hf(
    seu_hf,
    group_by = "hf_final_label",
    filename = "04_HF_final_label_UMAP",
    title = "HF final labels",
    colors = hf_final_colors,
    label = TRUE
  )
}

p_condition_umap <- paper_atlas_umap(seu_hf, "condition", condition_colors[c("X", "M")],
  reduction = umap_reduction, number = FALSE, legend_title = "Density",
  legend_labels = c(X = "L", M = "H"))
save_plot_pair(p_condition_umap, hf_plot_dirs$umap, "04_HF_condition_UMAP",
               width = 138 / 25.4, height = 106 / 25.4)

#### 06.亚群7/8三级注释局部UMAP ####
# 局部UMAP只用于展示父亚群内部结构；整体图仍使用04b的hf_umap坐标。
# 当前默认关闭；代码完整保留，后续可通过开关恢复。
if (enable_tertiary_annotation_plots) {
  for (parent_cluster in c("7", "8")) {
    local_rds <- file.path(
      rds_dir,
      paste0("04d_T2_HF_subcluster", parent_cluster, "_tertiary_annotated.rds")
    )

    if (!file.exists(local_rds)) {
      warning("未找到三级注释局部对象，跳过亚群", parent_cluster, "局部UMAP：", local_rds)
      next
    }

    local_object <- readRDS(local_rds)
    local_reduction <- paste0("hf", parent_cluster, "_tertiary_umap")

    required_local_meta <- c(
      "sample_id",
      "condition",
      "hf_tertiary_cluster",
      "hf_tertiary_label"
    )

    missing_local_meta <- setdiff(
      required_local_meta,
      colnames(local_object@meta.data)
    )

    if (length(missing_local_meta) > 0) {
      warning(
        "亚群", parent_cluster,
        "局部对象缺少metadata：",
        paste(missing_local_meta, collapse = ", ")
      )
      next
    }

    if (!local_reduction %in% names(local_object@reductions)) {
      warning("亚群", parent_cluster, "局部对象缺少reduction：", local_reduction)
      next
    }

    local_label_levels <- if (is.factor(local_object$hf_tertiary_label)) {
      levels(local_object$hf_tertiary_label)
    } else {
      unique(as.character(local_object$hf_tertiary_label))
    }

    local_label_levels <- local_label_levels[
      local_label_levels %in% unique(as.character(local_object$hf_tertiary_label))
    ]

    local_object$hf_tertiary_label <- factor(
      as.character(local_object$hf_tertiary_label),
      levels = local_label_levels
    )

    local_label_colors <- stats::setNames(
      grDevices::hcl.colors(
        n = length(local_label_levels),
        palette = "Dark 3"
      ),
      local_label_levels
    )

    plot_umap_hf(
      local_object,
      group_by = "hf_tertiary_cluster",
      filename = paste0(
        "01_HF_subcluster", parent_cluster,
        "_tertiary_cluster_UMAP"
      ),
      title = paste0("HF subcluster ", parent_cluster, ": tertiary clusters"),
      colors = NULL,
      label = TRUE,
      reduction = local_reduction,
      out_dir = hf_plot_dirs$tertiary,
      width = 7,
      height = 5.5
    )

    plot_umap_hf(
      local_object,
      group_by = "hf_tertiary_label",
      filename = paste0(
        "02_HF_subcluster", parent_cluster,
        "_tertiary_label_UMAP"
      ),
      title = paste0("HF subcluster ", parent_cluster, ": tertiary labels"),
      colors = local_label_colors,
      label = TRUE,
      reduction = local_reduction,
      out_dir = hf_plot_dirs$tertiary,
      width = 7,
      height = 5.5
    )

    plot_umap_hf(
      local_object,
      group_by = "sample_id",
      filename = paste0(
        "03_HF_subcluster", parent_cluster,
        "_sample_UMAP"
      ),
      title = paste0("HF subcluster ", parent_cluster, ": samples"),
      colors = NULL,
      label = FALSE,
      reduction = local_reduction,
      out_dir = hf_plot_dirs$tertiary,
      width = 7,
      height = 5.5
    )
  }

}

#### 07.marker匹配与DotPlot函数 ####
canonical_gene <- function(x) {
  toupper(gsub("[^A-Za-z0-9]", "", x))
}

match_marker_to_object <- function(marker, object_genes) {
  object_key <- canonical_gene(object_genes)
  marker_key <- canonical_gene(marker)
  hit <- object_genes[object_key == marker_key]
  if (length(hit) > 0) hit[1] else NA_character_
}

make_marker_match_df <- function(marker_groups, object_genes) {
  dplyr::bind_rows(
    lapply(
      names(marker_groups),
      function(group_name) {
        genes <- marker_groups[[group_name]]
        if (length(genes) == 0) return(data.frame())
        data.frame(
          marker_group = group_name,
          marker_query = genes,
          matched_gene = vapply(
            genes,
            match_marker_to_object,
            object_genes = object_genes,
            FUN.VALUE = character(1)
          ),
          gene_order = seq_along(genes),
          stringsAsFactors = FALSE
        )
      }
    )
  ) |>
    dplyr::mutate(
      present = !is.na(matched_gene) & matched_gene %in% object_genes
    )
}

plot_grouped_dotplot <- function(
    object,
    marker_groups,
    group_by,
    assay = "RNA",
    out_dir,
    filename,
    width = 12,
    height = 5.5
) {
  object_genes <- rownames(object[[assay]])
  marker_match <- make_marker_match_df(marker_groups, object_genes)

  write.csv(
    marker_match,
    file.path(out_dir, paste0(filename, "_marker_match.csv")),
    row.names = FALSE
  )

  marker_df <- marker_match |>
    dplyr::filter(present) |>
    dplyr::mutate(
      marker_group = factor(marker_group, levels = names(marker_groups))
    ) |>
    dplyr::arrange(marker_group, gene_order)

  if (nrow(marker_df) == 0) {
    warning(filename, "：没有匹配到可绘制marker。")
    return(invisible(NULL))
  }

  group_order <- names(marker_groups)
  group_order <- group_order[
    group_order %in% as.character(unique(marker_df$marker_group))
  ]

  features_use <- unique(marker_df$matched_gene)

  dot_data <- Seurat::DotPlot(
    object = object,
    features = features_use,
    assay = assay,
    group.by = group_by,
    scale = TRUE,
    dot.scale = 7
  )$data |>
    dplyr::mutate(
      matched_gene = as.character(features.plot),
      celltype = as.character(id)
    ) |>
    dplyr::left_join(
      marker_df |>
        dplyr::select(marker_group, marker_query, matched_gene, gene_order),
      by = "matched_gene"
    ) |>
    dplyr::mutate(
      marker_group = factor(as.character(marker_group), levels = group_order),
      gene_group_key = paste(marker_group, matched_gene, sep = "___")
    )

  celltype_levels <- if (is.factor(object@meta.data[[group_by]])) {
    levels(object@meta.data[[group_by]])
  } else {
    unique(as.character(object@meta.data[[group_by]]))
  }
  celltype_levels <- celltype_levels[
    celltype_levels %in% unique(dot_data$celltype)
  ]

  dot_data <- dot_data |>
    dplyr::mutate(
      celltype = factor(celltype, levels = rev(celltype_levels))
    )

  gene_group_levels <- marker_df |>
    dplyr::mutate(
      marker_group = factor(as.character(marker_group), levels = group_order),
      gene_group_key = paste(marker_group, matched_gene, sep = "___")
    ) |>
    dplyr::arrange(marker_group, gene_order) |>
    dplyr::pull(gene_group_key)

  dot_data$gene_group_key <- factor(
    dot_data$gene_group_key,
    levels = gene_group_levels
  )

  p <- ggplot2::ggplot(
    dot_data,
    ggplot2::aes(x = gene_group_key, y = celltype)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(size = pct.exp, color = avg.exp.scaled)
    ) +
    ggplot2::scale_size(
      range = c(0, 6),
      breaks = c(0, 25, 50, 75, 100),
      limits = c(0, 100),
      name = "Percent expressed"
    ) +
    ggplot2::scale_color_gradient2(
      low = "#4C78A8",
      mid = "#F7F7F7",
      high = "#C44E52",
      midpoint = 0,
      limits = c(-2, 2),
      oob = scales::squish,
      name = "Average expression"
    ) +
    ggplot2::scale_x_discrete(
      labels = function(x) sub("^.*___", "", x)
    ) +
    ggplot2::facet_grid(
      cols = ggplot2::vars(marker_group),
      scales = "free_x",
      space = "free_x"
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(linewidth = 0.22, color = "grey90"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "grey72", fill = NA, linewidth = 0.35),
      strip.background = ggplot2::element_rect(fill = "grey96", color = "grey72", linewidth = 0.35),
      strip.text = ggplot2::element_text(face = "bold", size = 9),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
      axis.text.y = ggplot2::element_text(size = 10),
      panel.spacing.x = grid::unit(0.12, "lines"),
      legend.position = "right"
    )

  save_plot_pair(
    p,
    out_dir,
    filename,
    width = width,
    height = height
  )

  write.csv(
    dot_data,
    file.path(out_dir, paste0(filename, "_data.csv")),
    row.names = FALSE
  )

  invisible(p)
}

Seurat::DefaultAssay(seu_hf) <- "RNA"
seu_hf <- tryCatch(
  paper_use_existing_data(seu_hf, assay = "RNA", verbose = FALSE),
  error = function(e) stop("RNA expression preparation failed: ", conditionMessage(e))
)

if (isTRUE(getOption("aroh.full_marker_panels", FALSE))) {
#### 08.一次注释代表性marker总览DotPlot ####
primary_marker_groups <- list(
  "CP" = c("KRT6A", "KRT79"),
  "ORS" = c("SOX9", "KRT5", "LHX2", "IL11RA1", "BARX2"),
  "IRS/CX" = c("GATA3", "KRT25", "KRT71"),
  "Mixed/basal-activated" = c("KRT5", "KRT14", "KRT17", "KRT79", "BARX2")
)

plot_grouped_dotplot(
  object = seu_hf,
  marker_groups = primary_marker_groups,
  group_by = "hf_subtype_label",
  assay = "RNA",
  out_dir = hf_plot_dirs$full_marker,
  filename = "01_HF_secondary_primary_marker_DotPlot",
  width = 12,
  height = max(5, length(hf_subtype_levels) * 0.35 + 2)
)

#### 09.二次细分marker DotPlot：每个panel单独输出 ####
secondary_marker_groups <- list(
  "Inner_layer_cluster" = c("MSX2"),
  "Suprabasal_outer_layer" = c("BARX2", "KRT5", "KRT14", "PTHLH"),
  "Basal_outer_layer" = c("IL11RA1", "SFRP1"),
  "ORS_1ST" = c("SOX9", "LHX2"),
  "ORS_B1" = c("IL11RA1", "SFRP1", "SCRG1", "GNMT"),
  "ORS_B2" = c("IL11RA1", "SFRP1", "EDN2", "TAGLN"),
  "LPC" = c("IL11RA1", "TAGLN", "LGR5", "FGF5", "PORCN"),
  "ORS_SB" = c("BARX2", "KRT5", "KRT14", "PTHLH"),
  "mCP" = c("BARX2", "KRT5", "KRT14", "KRT6A", "WFDC18"),
  "uCP" = c("BARX2", "KRT5", "KRT14", "KRT6A", "APOE", "CST6", "KRT79"),
  "GL_Matrix_TAC" = c("MT2", "DCN", "ID3", "LEF1", "HMGB2", "CCNB1", "UBE2C"),
  "IRS" = c("KRT71", "KRT27", "KRT72", "KRT73", "PRSS53", "TCHH", "FBP1", "CRYBA4"),
  "CX" = c("KRT35", "RNASET2B", "DAPL1", "SELENBP1", "HSPB1", "TAGLN3", "KRT36", "KRT31"),
  "ME" = c("ALDH1A3", "RGCC", "CSTA1", "FABP4", "KRT75", "KITL", "FOXQ1", "TNNI1")
)

# 8.1 总览图，方便快速查看全套细分panel。
plot_grouped_dotplot(
  object = seu_hf,
  marker_groups = secondary_marker_groups,
  group_by = "hf_subtype_label",
  assay = "RNA",
  out_dir = hf_plot_dirs$full_marker,
  filename = "02_HF_secondary_marker_overview_DotPlot",
  width = 18,
  height = max(5, length(hf_subtype_levels) * 0.35 + 2)
)

# 8.2 每个细分panel单独输出。
for (panel_name in names(secondary_marker_groups)) {
  one_group <- secondary_marker_groups[panel_name]
  safe_panel_name <- gsub("[^A-Za-z0-9._-]+", "_", panel_name)

  plot_grouped_dotplot(
    object = seu_hf,
    marker_groups = one_group,
    group_by = "hf_subtype_label",
    assay = "RNA",
    out_dir = hf_plot_dirs$full_marker,
    filename = paste0("03_HF_secondary_detail_marker_DotPlot_", safe_panel_name),
    width = max(6, length(one_group[[1]]) * 0.45 + 3),
    height = max(5, length(hf_subtype_levels) * 0.35 + 2)
  )
}


}

#### 09b.正文与cluster附图：统一panel及实际出版尺寸 ####
main_marker_groups <- paper_marker_panels("mouse_secondary")
main_subtype_order <- paper_celltype_order("mouse_secondary")
paper_export_marker_views(seu_hf, "mouse_secondary", hf_plot_dirs$marker,
  "04_HF_secondary_annotation_main_marker_DotPlot",
  "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/supplement/04_annotation_markers",
  "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/source_data",
  "hf_subtype_label", "hf_subcluster")

#### 10.HF二次注释细胞组成 ####
composition_condition_order <- c("X", "M")
density_labeller <- ggplot2::as_labeller(c(X = "L", M = "H"))
sample_labeller <- ggplot2::as_labeller(c("X-1" = "L1", "X-2" = "L2", "X-3" = "L3",
                                         "M-1" = "H1", "M-2" = "H2", "M-3" = "H3"))
composition_sample_order <- c("X-1", "X-2", "X-3", "M-1", "M-2", "M-3")

composition_df_condition <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::mutate(
    condition = factor(as.character(condition), levels = composition_condition_order),
    celltype = factor(as.character(hf_subtype_label), levels = hf_subtype_levels)
  ) |>
  dplyr::count(condition, celltype, name = "n_cells") |>
  tidyr::complete(condition, celltype, fill = list(n_cells = 0)) |>
  dplyr::group_by(condition) |>
  dplyr::mutate(
    total_cells = sum(n_cells),
    proportion = dplyr::if_else(total_cells > 0, n_cells / total_cells, 0)
  ) |>
  dplyr::ungroup()

write.csv(
  composition_df_condition,
  file.path(dirname(hf_plot_root), "source_data", "01_HF_secondary_composition_by_condition.csv"),
  row.names = FALSE
)

p_condition_bar <- ggplot2::ggplot(
  composition_df_condition,
  ggplot2::aes(x = celltype, y = n_cells, fill = celltype)
) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::facet_wrap(~condition, nrow = 1, labeller = density_labeller) +
  ggplot2::scale_fill_manual(values = hf_subtype_colors, drop = FALSE) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
  ggplot2::labs(x = NULL, y = "Cell number", fill = "Cell type") +
  theme_T2(base_size = 7) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold", size = 8),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
    legend.position = "none"
  )

save_plot_pair(
  p_condition_bar,
  hf_plot_dirs$composition,
  "02_HF_secondary_condition_cell_number_bar",
  width = 166 / 25.4,
  height = 76 / 25.4
)

p_condition_donut <- ggplot2::ggplot(
  composition_df_condition,
  ggplot2::aes(x = 2, y = proportion, fill = celltype)
) +
  ggplot2::geom_col(width = 1, color = "white", linewidth = 0.35) +
  ggplot2::coord_polar(theta = "y") +
  ggplot2::xlim(0.5, 2.5) +
  ggplot2::facet_wrap(~condition, nrow = 1, labeller = density_labeller) +
  ggplot2::scale_fill_manual(values = hf_subtype_colors, drop = FALSE) +
  ggplot2::labs(x = NULL, y = NULL, fill = "Cell type") +
  ggplot2::theme_void(base_size = 7) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold", size = 6),
    legend.position = "none",
    legend.title = ggplot2::element_text(face = "bold"),
    plot.background = ggplot2::element_rect(fill = "white", color = NA)
  )

save_plot_pair(
  p_condition_donut,
  hf_plot_dirs$composition,
  "03_HF_secondary_condition_cell_proportion_donut",
  width = 150 / 25.4,
  height = 70 / 25.4
)

composition_df_sample <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::mutate(
    sample_id = factor(as.character(sample_id), levels = composition_sample_order),
    condition = factor(as.character(condition), levels = composition_condition_order),
    celltype = factor(as.character(hf_subtype_label), levels = hf_subtype_levels)
  ) |>
  dplyr::count(sample_id, condition, celltype, name = "n_cells") |>
  tidyr::complete(sample_id, celltype, fill = list(n_cells = 0)) |>
  dplyr::group_by(sample_id) |>
  tidyr::fill(condition, .direction = "downup") |>
  dplyr::mutate(
    total_cells = sum(n_cells),
    proportion = dplyr::if_else(total_cells > 0, n_cells / total_cells, 0)
  ) |>
  dplyr::ungroup()

write.csv(
  composition_df_sample,
  file.path(dirname(hf_plot_root), "source_data", "04_HF_secondary_composition_by_sample.csv"),
  row.names = FALSE
)

p_sample_bar <- ggplot2::ggplot(
  composition_df_sample,
  ggplot2::aes(x = celltype, y = n_cells, fill = celltype)
) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::facet_wrap(~sample_id, nrow = 2, labeller = sample_labeller) +
  ggplot2::scale_fill_manual(values = hf_subtype_colors, drop = FALSE) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
  ggplot2::labs(x = NULL, y = "Cell number", fill = "Cell type") +
  theme_T2(base_size = 7) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold", size = 8),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
    legend.position = "none"
  )

save_plot_pair(
  p_sample_bar,
  hf_plot_dirs$sample_composition,
  "05_HF_secondary_sample_cell_number_bar",
  width = 175 / 25.4,
  height = 121 / 25.4
)

p_sample_donut <- ggplot2::ggplot(
  composition_df_sample,
  ggplot2::aes(x = 2, y = proportion, fill = celltype)
) +
  ggplot2::geom_col(width = 1, color = "white", linewidth = 0.3) +
  ggplot2::coord_polar(theta = "y") +
  ggplot2::xlim(0.5, 2.5) +
  ggplot2::facet_wrap(~sample_id, nrow = 2, labeller = sample_labeller) +
  ggplot2::scale_fill_manual(values = hf_subtype_colors, drop = FALSE) +
  ggplot2::labs(x = NULL, y = NULL, fill = "Cell type") +
  ggplot2::theme_void(base_size = 7) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold", size = 6),
    legend.position = "none",
    legend.title = ggplot2::element_text(face = "bold"),
    plot.background = ggplot2::element_rect(fill = "white", color = NA)
  )

save_plot_pair(
  p_sample_donut,
  hf_plot_dirs$sample_composition,
  "06_HF_secondary_sample_cell_proportion_donut",
  width = 174 / 25.4,
  height = 106 / 25.4
)

message("98_plot_2ed完成：当前仅输出04c二次注释相关图；亚群7/8三级注释绘图代码已保留但关闭：", hf_plot_root)
