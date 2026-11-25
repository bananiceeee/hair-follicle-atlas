source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
# Additional before/after QC plots read existing per-cell QC CSVs only.
#### GSE182474山羊皮肤公共单细胞统一绘图脚本 ####

#### 01.全局参数 ####
project_dir <- "D:/Desktop/water/01.data/public/SingleCell_Skin"

seurat_rds <- file.path(
  project_dir,
  "rds",
  "04_GSE182474_custom_annotated_final.rds"
)

monocle_graph_rds <- file.path(
  project_dir,
  "rds",
  "09_GSE182474_epithelial_monocle3_graph_filtered.rds"
)

monocle_final_rds <- file.path(
  project_dir,
  "rds",
  "11_GSE182474_epithelial_monocle3_final_filtered.rds"
)

# Monocle3三类轨迹可视化参数。
# 06脚本只读取11号最终RDS及05脚本已输出的CSV，不重新运行轨迹推断或graph_test。
trajectory_partitions_use <- c("1", "2", "3")
technical_partitions <- c("4")

# 动态热图：优先读取18_graph_test_significant_genes_filtered.csv，
# 按q_value升序、Moran's I降序选取前N个基因。
dynamic_heatmap_top_n <- 60
dynamic_heatmap_n_bins <- 40

# 动态趋势图候选基因；不存在于对象中的基因会自动剔除。
dynamic_plot_features <- c(
  "KRT14", "SOX9", "MKI67", "GATA3",
  "KRT71", "KRT31", "DSG4", "KRT10"
)

# 为避免趋势图点数过多，每个基因最多抽取这些细胞用于散点展示；
# 平滑曲线仍基于全部可用细胞拟合。
dynamic_plot_max_points <- 4000

trajectory_result_dir <- file.path(
  project_dir,
  "results",
  "monocle3_epithelial"
)

plot_root <- file.path(
  "D:/Desktop/water/AROH_thesis_archive/figures",
  "Fig1"
)

plot_dirs <- list(
  qc = file.path(plot_root, "supplement/03_QC"),
  umap = file.path(plot_root, "main"),
  marker = file.path(plot_root, "main"),
  tables = file.path(plot_root, "source_data"),
  composition = file.path(plot_root, "supplement/06_composition"),
  monocle = file.path(plot_root, "supplement/09_trajectory_pending")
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
  library(monocle3)
  library(SummarizedExperiment)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(RColorBrewer)
  library(igraph)
})

has_scp <- requireNamespace("SCP", quietly = TRUE)

#### 03.读取对象 ####
if (!file.exists(seurat_rds)) {
  stop("未找到最终注释Seurat对象：", seurat_rds)
}

seu <- paper_apply_annotation(readRDS(seurat_rds), "goat")
DefaultAssay(seu) <- "RNA"

required_seurat_meta <- c(
  "major_cell_type",
  "cell_subtype",
  "cell_type"
)

missing_seurat_meta <- setdiff(
  required_seurat_meta,
  colnames(seu@meta.data)
)

if (length(missing_seurat_meta) > 0) {
  stop(
    "04号最终注释Seurat对象缺少新版metadata列：",
    paste(missing_seurat_meta, collapse = ", "),
    "\n请先运行新版04b脚本重新生成04_GSE182474_custom_annotated_final.rds。"
  )
}

monocle_input_rds <- if (file.exists(monocle_final_rds)) {
  monocle_final_rds
} else if (file.exists(monocle_graph_rds)) {
  monocle_graph_rds
} else {
  NA_character_
}

cds <- NULL

if (!is.na(monocle_input_rds)) {
  cds <- NULL # Trajectory is deferred; retain archived results.
}

#### 04.定义绘图与保存函数 ####
save_plot_pair <- function(
    plot_object,
    out_dir,
    filename,
    width = 8,
    height = 6
) {
  if (!is.finite(width) || width <= 0 || !is.finite(height) || height <= 0) {
    stop("保存尺寸必须是有限正数：", filename)
  }
  if (grepl("^0[1-4]_UMAP_", filename)) {
    out_dir <- file.path(plot_root, "supplement/04_atlas")
  } else if (grepl("marker_UMAP", filename)) {
    out_dir <- file.path(plot_root, "supplement/05_marker_expression")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # 600 dpi point-layer rasterization is handled once by paper_ggsave.
  # 提前构建图形，便于在具体文件名前暴露数据范围/分面错误。
  if (!inherits(plot_object, "gtable")) {
    tryCatch(
      ggplot2::ggplot_build(plot_object),
      error = function(e) {
        stop("图形构建失败 [", filename, "]：", conditionMessage(e))
      }
    )
  }

  paper_ggsave(
    filename = file.path(out_dir, paste0(filename, ".pdf")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white"
  )

  paper_ggsave(
    filename = file.path(out_dir, paste0(filename, ".png")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

# 保存ComplexHeatmap/grid类对象；DynamicHeatmap不能稳定地直接交给ggsave。
save_grid_pair <- function(
    plot_object,
    out_dir,
    filename,
    width = 8,
    height = 6,
    dpi = 600
) {
  grDevices::pdf(
    file.path(out_dir, paste0(filename, ".pdf")),
    width = width,
    height = height,
    onefile = FALSE
  )
  print(plot_object)
  grDevices::dev.off()

  grDevices::png(
    file.path(out_dir, paste0(filename, ".png")),
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = "white"
  )
  print(plot_object)
  grDevices::dev.off()
}

theme_public_scRNA <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.key = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# 为legend标签追加细胞数；不修改原始注释列。
add_count_label <- function(object, group_by) {
  group_value <- as.character(object@meta.data[[group_by]])
  count_table <- table(group_value, useNA = "no")
  count_label <- paste0(group_value, " (", unname(count_table[group_value]), ")")

  # 保留原分组顺序，避免legend因字母排序而改变。
  original_levels <- if (is.factor(object@meta.data[[group_by]])) {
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

  new_col <- paste0(group_by, "_with_n")
  object[[new_col]] <- factor(count_label, levels = label_levels)
  list(object = object, group_by = new_col)
}

# SCP优先：theme_blank生成左下角小型UMAP坐标角标。
plot_umap_scp <- function(
    object,
    group_by,
    label = TRUE,
    title = NULL,
    colors = NULL,
    legend_count = TRUE
) {
  object_plot <- object
  group_plot <- group_by

  if (isTRUE(legend_count)) {
    count_result <- add_count_label(object_plot, group_by)
    object_plot <- count_result$object
    group_plot <- count_result$group_by
  }

  if (has_scp) {
    p <- tryCatch(
      SCP::CellDimPlot(
        srt = object_plot,
        group.by = group_plot,
        reduction = "UMAP",
        label = label,
        theme_use = "theme_blank"
      ),
      error = function(e) NULL
    )
  } else {
    p <- NULL
  }

  if (is.null(p)) {
    p <- Seurat::DimPlot(
      object = object_plot,
      reduction = "umap",
      group.by = group_plot,
      label = label,
      repel = TRUE,
      raster = FALSE
    ) +
      theme_void() +
      theme(
        axis.line = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank()
      )
  }

  if (!is.null(colors)) {
    p <- p + scale_color_manual(values = colors, drop = FALSE)
  }

  p +
    ggtitle(title) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
      legend.title = element_blank(),
      legend.text = element_text(size = 9),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# marker在UMAP上的SCP风格绘图；优先FeatureDimPlot，失败时回退FeaturePlot。
plot_feature_umap_scp <- function(object, features, ncol = 2) {
  features_use <- intersect(features, rownames(object))
  if (length(features_use) == 0) return(NULL)

  if (has_scp) {
    p <- tryCatch(
      SCP::FeatureDimPlot(
        srt = object,
        features = features_use,
        reduction = "UMAP",
        theme_use = "theme_blank"
      ),
      error = function(e) NULL
    )
  } else {
    p <- NULL
  }

  if (is.null(p)) {
    p <- Seurat::FeaturePlot(
      object = object,
      features = features_use,
      reduction = "umap",
      ncol = ncol,
      order = TRUE,
      raster = FALSE,
      cols = c("grey90", "#2C7BB6", "#FFFFBF", "#D7191C")
    ) &
      theme_void() &
      theme(
        plot.title = element_text(hjust = 0.5, face = "plain", size = 11),
        legend.title = element_blank(),
        plot.background = element_rect(fill = "white", color = NA)
      )
  }

  p
}

#### 05.质控图 ####
qc_features <- c("nFeature_RNA", "nCount_RNA")
qc_features <- qc_features[
  qc_features %in% colnames(seu@meta.data)
]

if (length(qc_features) > 0) {
  p_qc <- VlnPlot(
    object = seu,
    features = qc_features,
    group.by = "batch",
    pt.size = 0,
    ncol = length(qc_features)
  ) &
    theme_public_scRNA()

  save_plot_pair(
    p_qc,
    plot_dirs$qc,
    "01_QC_violin",
    width = 9,
    height = 4.5
  )
}

if (
  all(
    c("nFeature_RNA", "nCount_RNA", "batch") %in%
      colnames(seu@meta.data)
  )
) {
  qc_df <- seu@meta.data |>
    tibble::rownames_to_column("cell_id")

  p_qc_scatter <- ggplot(
    qc_df,
    aes(
      x = nCount_RNA,
      y = nFeature_RNA,
      color = batch
    )
  ) +
    geom_point(
      size = 0.35,
      alpha = 0.55
    ) +
    scale_x_log10() +
    scale_y_log10() +
    labs(
      x = "UMI counts per cell",
      y = "Detected genes per cell",
      color = "Batch"
    ) +
    theme_public_scRNA()

  save_plot_pair(
    p_qc_scatter,
    plot_dirs$qc,
    "02_nCount_vs_nFeature",
    width = 7,
    height = 6
  )
}

#### 06.UMAP图 ####
# batch使用高区分度配色，避免两组颜色过近。
batch_levels <- if ("batch" %in% colnames(seu@meta.data)) {
  if (is.factor(seu$batch)) levels(seu$batch) else unique(as.character(seu$batch))
} else character(0)

batch_palette_base <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7",
  "#E69F00", "#56B4E9", "#F0E442", "#000000"
)
batch_colors <- setNames(
  batch_palette_base[seq_along(batch_levels)],
  batch_levels
)
# count标签会改变legend level名称，因此同步扩展颜色名称。
if (length(batch_levels) > 0) {
  batch_counts <- table(as.character(seu$batch))
  names(batch_colors) <- paste0(
    batch_levels, " (", unname(batch_counts[batch_levels]), ")"
  )
}

goat_atlas_colors <- c(
  "IRS" = "#A6CEE3", "CX" = "#1F78B4", "Endothelial" = "#B2DF8A",
  "T-cell-like" = "#33A02C", "KRT19+ ORS/CP" = "#FDBF6F", "Basal IFE" = "#FF7F00",
  "Suprabasal IFE" = "#FB9A99", "DS" = "#E31A1C", "Mast cells" = "#CAB2D6",
  "KRT79+ ORS/CP" = "#6A3D9A", "TAC/Matrix-like" = "#FFFF99"
)
umap_specs <- list(
  list(
    group_by = "seurat_clusters", label = TRUE,
    filename = "01_UMAP_cluster", title = "GSE182474 clusters",
    colors = NULL
  ),
  list(
    group_by = "batch", label = FALSE,
    filename = "02_UMAP_batch", title = "GSE182474 batches",
    colors = batch_colors
  ),
  list(
    group_by = "major_cell_type", label = TRUE,
    filename = "03_UMAP_major_celltype", title = "Major cell type",
    colors = NULL
  ),
  list(
    group_by = "cell_subtype", label = TRUE,
    filename = "04_UMAP_cell_subtype", title = "Cell subtype",
    colors = NULL
  ),
  list(
    group_by = "cell_type", label = TRUE,
    filename = "05_UMAP_cell_type", title = "Cell type",
    colors = NULL
  )
)

for (spec in umap_specs) {
  if (spec$group_by %in% colnames(seu@meta.data)) {
    if (spec$group_by == "cell_type") {
      p <- paper_atlas_umap(seu, "cell_type", goat_atlas_colors)
      save_plot_pair(p, plot_dirs$umap, spec$filename, width = 150 / 25.4, height = 122 / 25.4)
      next
    }
    p <- plot_umap_scp(
      object = seu,
      group_by = spec$group_by,
      label = spec$label,
      title = spec$title,
      colors = spec$colors,
      legend_count = TRUE
    )

    save_plot_pair(
      p, plot_dirs$umap, spec$filename,
      width = 7, height = 5.5
    )
  }
}

#### 07.Marker DotPlot及Marker UMAP ####
# 本节输出三类marker图：
# 1）完整marker总览DotPlot：所有候选marker合并绘制；
# 2）分亚群marker DotPlot：marker_panel_full中每个亚群分别输出一张图；
# 3）正文主图DotPlot：marker_panel_main暂时预留，后续人工填入精选marker。

# 07.1 完整候选marker panel：用于注释核查。
marker_panel_full <- list(
  Pan_epithelial = c(
    "EPCAM", "KRT5", "KRT14", "KRT15", "KRT17", "KRT19",
    "KRT7", "KRT8", "KRT18"
  ),
  Basal_keratinocytes = c(
    "KRT5", "KRT14", "TP63", "ITGA6", "ITGB4", "ITGB1",
    "COL17A1", "DST", "LAMB3", "LAMC2", "LY6D", "ACKR3", "CCL27"
  ),
  Suprabasal_keratinocytes = c(
    "KRT1", "KRT10", "IVL", "FLG", "LOR", "KRTDAP",
    "CST6", "DMKN", "DSG1", "DSC1"
  ),
  Terminal_differentiated_keratinocytes = c(
    "LOR", "FLG", "IVL", "CDSN", "KLK5", "KLK14",
    "TGM1", "TGM3", "CSTA", "CNFN"
  ),
  ORS_HFSC_like_keratinocytes = c(
    "KRT5", "KRT14", "KRT15", "KRT17", "KRT19", "SOX9",
    "LHX2", "NFATC1", "TCF3", "COL17A1", "LGR5", "LGR6",
    "DSG3", "CXCL14"
  ),
  KRT79_epithelial_cells = c(
    "KRT79", "GATA6", "KRT7", "KRT8", "KRT18", "KRT19",
    "KRT17", "KRT6A", "KRT6B", "GJB4", "GJB6", "AREG", "HES1"
  ),
  Glandular_ductal_epithelial_cells = c(
    "KRT7", "KRT8", "KRT18", "KRT19", "AQP5", "MUC1", "MUC15", "FOXA1"
  ),
  Sebaceous_lipid_program = c(
    "MGST1", "FABP5", "FASN", "SCD", "ELOVL6", "PPARG", "PLIN2", "SOAT1"
  ),
  TAC_Matrix_like_keratinocytes = c(
    "MKI67", "TOP2A", "PCNA", "UBE2C", "BIRC5", "AURKB",
    "CENPF", "HMGB2", "STMN1", "SHH", "LEF1", "MSX1",
    "MSX2", "FOXN1", "DLX3"
  ),
  IRS_cells = c(
    "GATA3", "FOXN1", "HOXC13", "KRT25", "KRT27", "KRT28",
    "KRT71", "KRT74", "TCHH", "CDIP1", "CDS1"
  ),
  CX_cells = c(
    "KRT31", "KRT32", "KRT33A", "KRT33B", "KRT34", "KRT35",
    "KRT36", "KRT81", "KRT83", "KRT84", "KRT85", "KRT86",
    "HOXC13", "FOXN1", "HEPHL1", "SELENBP1", "DSG4",
    "KRTAP11-1", "KRTAP3-1"
  ),
  ME_cells = c("KRT23", "KRT75", "ALDH1A3", "FOXP1", "PRDM1"),
  Companion_layer_like = c("KRT75", "KRT6A", "KRT6B", "KRT6", "KRT17", "KRT79"),
  Keratinocyte_activation_stress = c(
    "KRT6A", "KRT6B", "KRT16", "KRT17", "S100A7", "S100A7A",
    "S100A8", "S100A9", "HSPA1A", "HSPA1B", "HSPA6", "JUN", "FOS", "AREG"
  ),
  Dermal_fibroblasts = c(
    "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "DPT", "PDGFRA",
    "VIM", "APOD", "MFAP5", "FBLN1", "OGN", "ASPN", "CCDC80"
  ),
  DP_like_cells = c(
    "SOX2", "ALPL", "VCAN", "LEF1", "CORIN", "BMP4", "RSPO3",
    "WIF1", "FGF7", "FGFR1", "CXCL12", "RSPO1"
  ),
  DS_like_cells = c(
    "ACTA2", "TAGLN", "MYL9", "CNN1", "TPM2", "COL1A1",
    "COL1A2", "COL3A1", "POSTN"
  ),
  Pericytes_smooth_muscle_cells = c(
    "RGS5", "MCAM", "PDGFRB", "CSPG4", "NOTCH3", "ACTA2",
    "TAGLN", "MYH11", "CNN1", "ABCC9", "TBX2"
  ),
  Endothelial_cells = c(
    "PECAM1", "PLVAP", "VWF", "KDR", "CDH5", "FLT1",
    "EMCN", "MMRN2", "CD93", "ADGRL4"
  ),
  Immune_cells = c(
    "PTPRC", "LST1", "LYZ", "TYROBP", "C1QA", "C1QB", "C1QC",
    "CD74", "HLA-DRA", "IL7R", "CD3D", "FCER1A", "CPA3", "RGS1"
  ),
  Melanocytes = c("MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10"),
  Schwann_neural_cells = c("SOX10", "MPZ", "PLP1", "S100B", "NGFR", "ERBB3", "STMN3"),
  Adipocytes_preadipocytes = c("ADIPOQ", "PLIN1", "CFD", "LPL", "FABP4", "DPP4", "PI16", "APOE"),
  Muscle_cells = c("MYOD1", "PAX7", "MYOG", "ACTA1", "MYH3", "MYH8")
)

#### 07.正文与附图使用同一套marker ####
marker_panel_main <- paper_marker_panels("goat")
paper_export_marker_views(seu, "goat", plot_dirs$marker, "03_marker_dotplot_main",
  file.path(plot_root, "supplement/08_annotation_markers"), plot_dirs$tables,
  label_col = "cell_type", cluster_col = "seurat_clusters")

# 07.7 Marker UMAP：按SCP FeatureDimPlot风格。
# 可继续在这里补充要展示的marker；每页建议4个基因。
feature_umap_genes <- c(
  "KRT14", "SOX9", "MKI67", "GATA3",
  "KRT71", "KRT31", "DSG4", "COL1A1",
  "VCAN", "PECAM1", "PTPRC", "MITF"
)
feature_umap_genes <- intersect(feature_umap_genes, rownames(seu))

if (length(feature_umap_genes) > 0) {
  feature_pages <- split(
    feature_umap_genes,
    ceiling(seq_along(feature_umap_genes) / 4)
  )

  for (i in seq_along(feature_pages)) {
    p_feature <- plot_feature_umap_scp(
      object = seu,
      features = feature_pages[[i]],
      ncol = 2
    )

    if (!is.null(p_feature)) {
      save_plot_pair(
        p_feature,
        file.path(plot_root, "supplement/05_marker_expression"),
        sprintf("04_marker_UMAP_page_%02d", i),
        width = 10,
        height = 8
      )
    }
  }
}

#### 08.细胞组成图 ####
plot_goat_composition <- function(data, group, title) {
  labels <- unique(as.character(data[[group]]))
  if (group == "cell_type") {
    colors <- goat_atlas_colors[intersect(names(goat_atlas_colors), labels)]
    stopifnot(setequal(labels, names(colors)))
  } else {
    # Keep colours of shared labels and derive the other categories from the same palette.
    shared <- intersect(labels, names(goat_atlas_colors))
    other <- setdiff(labels, shared)
    colors <- c(goat_atlas_colors[shared], setNames(
      rep(unname(goat_atlas_colors[setdiff(names(goat_atlas_colors), shared)]),
          length.out = length(other)), other))
  }
  data[[group]] <- factor(data[[group]], levels = names(colors))
  ggplot(data, aes(batch, fraction, fill = .data[[group]])) +
    geom_col(width = 0.6, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = colors) +
    scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Cell fraction (%)", fill = title) +
    theme_classic(base_size = 7) +
    theme(legend.title = element_text(size = 6), legend.text = element_text(size = 6),
      plot.margin = margin(5, 6, 5, 5))
}

if (
  all(
    c("batch", "major_cell_type") %in%
      colnames(seu@meta.data)
  )
) {
  composition_major <- seu@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::count(
      batch,
      major_cell_type,
      name = "n_cells"
    ) |>
    dplyr::group_by(batch) |>
    dplyr::mutate(
      fraction = n_cells / sum(n_cells) * 100
    ) |>
    dplyr::ungroup()

  p_composition_major <- plot_goat_composition(composition_major, "major_cell_type", "Major cell type")

  save_plot_pair(
    p_composition_major,
    plot_dirs$composition,
    "01_major_celltype_composition_by_batch",
    width = 135 / 25.4,
    height = 90 / 25.4
  )

  write.csv(
    composition_major,
    file.path(
      plot_dirs$composition,
      "01_major_celltype_composition_by_batch.csv"
    ),
    row.names = FALSE
  )
}

if (
  all(
    c("batch", "cell_subtype") %in%
      colnames(seu@meta.data)
  )
) {
  composition_subtype <- seu@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::count(
      batch,
      cell_subtype,
      name = "n_cells"
    ) |>
    dplyr::group_by(batch) |>
    dplyr::mutate(
      fraction = n_cells / sum(n_cells) * 100
    ) |>
    dplyr::ungroup()

  p_composition_subtype <- plot_goat_composition(composition_subtype, "cell_subtype", "Cell subtype")

  save_plot_pair(
    p_composition_subtype,
    plot_dirs$composition,
    "02_subtype_composition_by_batch",
    width = 150 / 25.4,
    height = 95 / 25.4
  )

  write.csv(
    composition_subtype,
    file.path(
      plot_dirs$composition,
      "02_subtype_composition_by_batch.csv"
    ),
    row.names = FALSE
  )
}

if (
  all(
    c("batch", "cell_type") %in%
      colnames(seu@meta.data)
  )
) {
  composition_celltype <- seu@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::count(
      batch,
      cell_type,
      name = "n_cells"
    ) |>
    dplyr::group_by(batch) |>
    dplyr::mutate(
      fraction = n_cells / sum(n_cells) * 100
    ) |>
    dplyr::ungroup()

  p_composition_celltype <- plot_goat_composition(composition_celltype, "cell_type", "Cell type")

  save_plot_pair(
    p_composition_celltype,
    plot_dirs$composition,
    "02_celltype_composition_by_batch",
    width = 150 / 25.4,
    height = 95 / 25.4
  )

  write.csv(
    composition_celltype,
    file.path(
      plot_dirs$composition,
      "02_celltype_composition_by_batch.csv"
    ),
    row.names = FALSE
  )
}

#### 09.Monocle3轨迹可视化：复刻SCP三类表现形式 ####

# 皮肤取样的单细胞数据，暂时不需要进行拟时序。
# 详细的拟时序，到山羊毛囊数据那里再改

# 本节只读取11_GSE182474_epithelial_monocle3_final_filtered.rds
# 以及05脚本已经输出的graph_test结果，不调用：
# preprocess_cds、align_cds、reduce_dimension、cluster_cells、
# learn_graph、order_cells、graph_test或RunSlingshot。

if (is.null(cds)) {
  warning("未读取到Monocle3对象，跳过09节轨迹可视化。")
} else {
  cds_meta_names <- colnames(SummarizedExperiment::colData(cds))

  cds_celltype_col <- if ("cell_type" %in% cds_meta_names) {
    "cell_type"
  } else if ("final_celltype_label" %in% cds_meta_names) {
    "final_celltype_label"
  } else {
    NA_character_
  }

  if (is.na(cds_celltype_col) || !"batch" %in% cds_meta_names) {
    stop(
      "11号Monocle3对象缺少可用的细胞类型列或batch列。可接受的细胞类型列为：",
      "cell_type 或 final_celltype_label。"
    )
  }

  pt <- monocle3::pseudotime(cds)
  partition_vec <- as.character(
    monocle3::partitions(cds, reduction_method = "UMAP")
  )
  names(partition_vec) <- colnames(cds)

  if (!all(is.finite(pt))) {
    warning("11号RDS中存在非有限pseudotime，后续绘图将自动剔除这些细胞。")
  }

  biological_partitions_use <- intersect(
    trajectory_partitions_use,
    sort(unique(partition_vec))
  )

  if (length(biological_partitions_use) == 0) {
    stop("trajectory_partitions_use与11号RDS中的partition没有交集。")
  }

  lineage_map <- setNames(
    paste0("Lineage", seq_along(biological_partitions_use)),
    biological_partitions_use
  )

  #### 09.1 CellDimPlot风格：亚群UMAP + Monocle3 principal graph ####
  umap_mat <- SingleCellExperiment::reducedDims(cds)[["UMAP"]]

  if (is.null(umap_mat) || ncol(umap_mat) < 2) {
    stop("11号Monocle3对象中未找到有效UMAP坐标。")
  }

  cell_plot_df <- data.frame(
    cell_id = rownames(umap_mat),
    UMAP_1 = umap_mat[, 1],
    UMAP_2 = umap_mat[, 2],
    cell_type = as.character(
      SummarizedExperiment::colData(cds)[[cds_celltype_col]]
    ),
    monocle_partition = partition_vec[rownames(umap_mat)],
    pseudotime = as.numeric(pt[rownames(umap_mat)]),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(
      monocle_partition %in% biological_partitions_use,
      is.finite(UMAP_1),
      is.finite(UMAP_2)
    ) |>
    dplyr::mutate(
      lineage = unname(lineage_map[monocle_partition])
    ) |>
    dplyr::filter(!is.na(lineage))

  if (nrow(cell_plot_df) == 0) {
    stop("筛选后没有具有有限UMAP坐标的生物学partition细胞。")
  }

  # 提取principal graph节点坐标。
  dp_mst <- cds@principal_graph_aux[["UMAP"]]$dp_mst
  graph_obj <- monocle3::principal_graph(cds)[["UMAP"]]

  if (is.null(dp_mst) || is.null(graph_obj)) {
    stop("11号RDS中缺少Monocle3 principal graph。")
  }

  node_coord <- t(as.matrix(dp_mst))
  node_df <- data.frame(
    principal_node = rownames(node_coord),
    UMAP_1 = as.numeric(node_coord[, 1]),
    UMAP_2 = as.numeric(node_coord[, 2]),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(is.finite(UMAP_1), is.finite(UMAP_2))

  # 根据映射到各principal node的细胞多数票确定节点所属partition。
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(
    closest_vertex[colnames(cds), , drop = FALSE]
  )

  graph_vertex_names <- igraph::V(graph_obj)$name
  closest_index <- as.integer(closest_vertex[, 1])

  cell_node_df <- data.frame(
    cell_id = colnames(cds),
    principal_node = graph_vertex_names[closest_index],
    monocle_partition = partition_vec[colnames(cds)],
    stringsAsFactors = FALSE
  )

  node_partition_df <- cell_node_df |>
    dplyr::count(principal_node, monocle_partition, name = "n_cells") |>
    dplyr::group_by(principal_node) |>
    dplyr::slice_max(order_by = n_cells, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      lineage = unname(lineage_map[monocle_partition])
    )

  node_df <- node_df |>
    dplyr::left_join(node_partition_df, by = "principal_node")

  edge_df <- igraph::as_data_frame(graph_obj, what = "edges") |>
    dplyr::rename(from = from, to = to) |>
    dplyr::left_join(
      node_df |>
        dplyr::select(
          from = principal_node,
          x = UMAP_1,
          y = UMAP_2,
          from_partition = monocle_partition,
          from_lineage = lineage
        ),
      by = "from"
    ) |>
    dplyr::left_join(
      node_df |>
        dplyr::select(
          to = principal_node,
          xend = UMAP_1,
          yend = UMAP_2,
          to_partition = monocle_partition,
          to_lineage = lineage
        ),
      by = "to"
    ) |>
    dplyr::filter(
      from_partition %in% biological_partitions_use,
      to_partition %in% biological_partitions_use,
      from_partition == to_partition,
      !is.na(from_lineage),
      is.finite(x), is.finite(y),
      is.finite(xend), is.finite(yend)
    ) |>
    dplyr::mutate(lineage = from_lineage)

  celltype_counts <- table(cell_plot_df$cell_type)
  celltype_levels <- unique(cell_plot_df$cell_type)
  celltype_label_map <- setNames(
    paste0(
      celltype_levels,
      " (",
      unname(celltype_counts[celltype_levels]),
      ")"
    ),
    celltype_levels
  )

  cell_plot_df$celltype_with_n <- factor(
    unname(celltype_label_map[cell_plot_df$cell_type]),
    levels = unname(celltype_label_map[celltype_levels])
  )

  lineage_palette <- setNames(
    c("#009E73", "#D55E00", "#7570B3", "#E7298A", "#66A61E")[
      seq_along(biological_partitions_use)
    ],
    unname(lineage_map[biological_partitions_use])
  )

  p_trajectory_scp_style <- ggplot() +
    geom_point(
      data = cell_plot_df,
      aes(
        x = UMAP_1,
        y = UMAP_2,
        color = celltype_with_n
      ),
      size = 0.45,
      alpha = 0.82
    ) +
    geom_segment(
      data = edge_df,
      aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        linetype = lineage
      ),
      color = "grey20",
      linewidth = 0.9,
      lineend = "round"
    ) +
    scale_linetype_manual(
      values = rep("solid", length(lineage_palette)),
      breaks = names(lineage_palette),
      name = "Lineages"
    ) +
    labs(
      title = paste0(
        "GSE182474 epithelial trajectories   nCells: ",
        nrow(cell_plot_df)
      ),
      color = "Cell type"
    ) +
    coord_cartesian(
      xlim = range(cell_plot_df$UMAP_1, finite = TRUE),
      ylim = range(cell_plot_df$UMAP_2, finite = TRUE),
      expand = TRUE
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.title = element_text(face = "bold"),
      plot.background = element_rect(fill = "white", color = NA)
    )

  save_plot_pair(
    p_trajectory_scp_style,
    plot_dirs$monocle,
    "01_Monocle3_CellDimPlot_style_trajectory",
    width = 11,
    height = 8
  )

  write.csv(
    cell_plot_df,
    file.path(
      plot_dirs$monocle,
      "01_Monocle3_CellDimPlot_style_cell_data.csv"
    ),
    row.names = FALSE
  )

  #### 09.2 DynamicHeatmap风格：已有动态基因沿各lineage拟时序变化 ####
  graph_gene_file <- file.path(
    trajectory_result_dir,
    "18_graph_test_significant_genes_filtered.csv"
  )

  if (!file.exists(graph_gene_file)) {
    warning(
      "未找到18_graph_test_significant_genes_filtered.csv，",
      "跳过DynamicHeatmap风格绘图。"
    )
  } else {
    graph_gene_table <- read.csv(
      graph_gene_file,
      stringsAsFactors = FALSE
    )

    gene_col <- if ("gene_id" %in% colnames(graph_gene_table)) {
      "gene_id"
    } else if ("gene" %in% colnames(graph_gene_table)) {
      "gene"
    } else {
      NA_character_
    }

    if (is.na(gene_col)) {
      warning("动态基因结果表缺少gene_id/gene列，跳过热图。")
    } else {
      graph_gene_ranked <- graph_gene_table |>
        dplyr::filter(!is.na(.data[[gene_col]]))

      if (
        all(c("q_value", "morans_I") %in%
              colnames(graph_gene_ranked))
      ) {
        graph_gene_ranked <- graph_gene_ranked |>
          dplyr::arrange(q_value, dplyr::desc(morans_I))
      } else if ("q_value" %in% colnames(graph_gene_ranked)) {
        graph_gene_ranked <- graph_gene_ranked |>
          dplyr::arrange(q_value)
      } else if ("morans_I" %in% colnames(graph_gene_ranked)) {
        graph_gene_ranked <- graph_gene_ranked |>
          dplyr::arrange(dplyr::desc(morans_I))
      }

      dynamic_gene_ids <- graph_gene_ranked |>
        dplyr::pull(.data[[gene_col]]) |>
        unique() |>
        intersect(rownames(cds)) |>
        head(dynamic_heatmap_top_n)

      if (length(dynamic_gene_ids) == 0) {
        warning("没有动态基因能匹配到11号RDS，跳过热图。")
      } else {
        norm_expr <- monocle3::normalized_counts(cds)
        norm_expr <- log1p(norm_expr[dynamic_gene_ids, , drop = FALSE])

        heatmap_cell_meta <- data.frame(
          cell_id = colnames(cds),
          pseudotime = as.numeric(pt[colnames(cds)]),
          monocle_partition = partition_vec[colnames(cds)],
          lineage = unname(lineage_map[partition_vec[colnames(cds)]]),
          cell_type = as.character(
            SummarizedExperiment::colData(cds)[[cds_celltype_col]]
          ),
          stringsAsFactors = FALSE
        ) |>
          dplyr::filter(
            is.finite(pseudotime),
            monocle_partition %in% biological_partitions_use,
            !is.na(lineage)
          ) |>
          dplyr::group_by(lineage) |>
          dplyr::mutate(
            pseudotime_scaled = ifelse(
              max(pseudotime) > min(pseudotime),
              (pseudotime - min(pseudotime)) /
                (max(pseudotime) - min(pseudotime)),
              0
            ),
            pseudotime_bin = pmin(
              dynamic_heatmap_n_bins,
              floor(pseudotime_scaled * dynamic_heatmap_n_bins) + 1
            )
          ) |>
          dplyr::ungroup()

        heatmap_long_list <- lapply(
          split(heatmap_cell_meta, heatmap_cell_meta$lineage),
          function(meta_sub) {
            cell_ids <- meta_sub$cell_id
            bin_ids <- sort(unique(meta_sub$pseudotime_bin))

            avg_by_bin <- vapply(
              bin_ids,
              function(bin_id) {
                cells_bin <- meta_sub$cell_id[
                  meta_sub$pseudotime_bin == bin_id
                ]
                Matrix::rowMeans(
                  norm_expr[, cells_bin, drop = FALSE]
                )
              },
              FUN.VALUE = numeric(nrow(norm_expr))
            )

            if (is.null(dim(avg_by_bin))) {
              avg_by_bin <- matrix(
                avg_by_bin,
                ncol = 1,
                dimnames = list(
                  rownames(norm_expr),
                  as.character(bin_ids)
                )
              )
            }

            scaled_mat <- t(scale(t(avg_by_bin)))
            scaled_mat[!is.finite(scaled_mat)] <- 0

            as.data.frame(as.table(scaled_mat)) |>
              dplyr::rename(
                gene_id = Var1,
                pseudotime_bin = Var2,
                scaled_expression = Freq
              ) |>
              dplyr::mutate(
                lineage = unique(meta_sub$lineage),
                pseudotime_bin = as.integer(
                  as.character(pseudotime_bin)
                )
              )
          }
        )

        heatmap_long <- dplyr::bind_rows(heatmap_long_list) |>
          dplyr::filter(
            !is.na(gene_id),
            !is.na(lineage),
            is.finite(pseudotime_bin),
            is.finite(scaled_expression)
          )

        if (nrow(heatmap_long) == 0) {
          warning("动态热图整理后没有有限数据，跳过热图。")
        } else {

        # 按每个基因的峰值位置排序，使谱系动态更清晰。
        gene_order <- heatmap_long |>
          dplyr::group_by(gene_id) |>
          dplyr::slice_max(
            order_by = scaled_expression,
            n = 1,
            with_ties = FALSE
          ) |>
          dplyr::arrange(lineage, pseudotime_bin) |>
          dplyr::pull(gene_id) |>
          unique()

        heatmap_long$gene_id <- factor(
          heatmap_long$gene_id,
          levels = rev(gene_order)
        )

        p_dynamic_heatmap <- ggplot(
          heatmap_long,
          aes(
            x = pseudotime_bin,
            y = gene_id,
            fill = scaled_expression
          )
        ) +
          geom_tile() +
          facet_grid(
            . ~ lineage,
            scales = "free_x",
            space = "free_x"
          ) +
          scale_fill_viridis_c(
            option = "D",
            name = "Scaled\nexpression"
          ) +
          labs(
            x = "Pseudotime",
            y = NULL,
            title = "Dynamic genes along Monocle3 trajectories"
          ) +
          theme_minimal(base_size = 9) +
          theme(
            panel.grid = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            strip.text = element_text(face = "bold"),
            plot.title = element_text(face = "bold", hjust = 0.5),
            plot.background = element_rect(fill = "white", color = NA)
          )

        save_plot_pair(
          p_dynamic_heatmap,
          plot_dirs$monocle,
          "02_Monocle3_DynamicHeatmap_style",
          width = max(8, 3.2 * length(biological_partitions_use)),
          height = max(8, 0.16 * length(dynamic_gene_ids) + 3)
        )

        write.csv(
          heatmap_long,
          file.path(
            plot_dirs$monocle,
            "02_Monocle3_DynamicHeatmap_style_data.csv"
          ),
          row.names = FALSE
        )
        }
      }
    }
  }

  #### 09.3 DynamicPlot风格：指定基因沿各lineage的平滑趋势 ####
  dynamic_features_use <- intersect(
    dynamic_plot_features,
    rownames(cds)
  )

  if (length(dynamic_features_use) == 0) {
    warning("dynamic_plot_features中的基因均不在11号RDS中，跳过趋势图。")
  } else {
    norm_expr_dynamic <- monocle3::normalized_counts(cds)
    norm_expr_dynamic <- log1p(
      norm_expr_dynamic[dynamic_features_use, , drop = FALSE]
    )

    dynamic_meta <- data.frame(
      cell_id = colnames(cds),
      pseudotime = as.numeric(pt[colnames(cds)]),
      monocle_partition = partition_vec[colnames(cds)],
      lineage = unname(lineage_map[partition_vec[colnames(cds)]]),
      cell_type = as.character(
        SummarizedExperiment::colData(cds)[[cds_celltype_col]]
      ),
      stringsAsFactors = FALSE
    ) |>
      dplyr::filter(
        is.finite(pseudotime),
        monocle_partition %in% biological_partitions_use,
        !is.na(lineage)
      )

    dynamic_long <- lapply(
      dynamic_features_use,
      function(gene_id) {
        data.frame(
          cell_id = dynamic_meta$cell_id,
          pseudotime = dynamic_meta$pseudotime,
          lineage = dynamic_meta$lineage,
          cell_type = dynamic_meta$cell_type,
          gene = gene_id,
          expression = as.numeric(
            norm_expr_dynamic[gene_id, dynamic_meta$cell_id]
          ),
          stringsAsFactors = FALSE
        )
      }
    ) |>
      dplyr::bind_rows() |>
      dplyr::filter(
        !is.na(gene),
        !is.na(lineage),
        is.finite(pseudotime),
        is.finite(expression)
      )

    if (nrow(dynamic_long) == 0) {
      warning("趋势图整理后没有有限数据，跳过DynamicPlot风格绘图。")
    } else {

    set.seed(37)
    points_per_group <- ceiling(
      dynamic_plot_max_points /
        max(
          1,
          length(dynamic_features_use) *
            length(biological_partitions_use)
        )
    )

    dynamic_points <- dynamic_long |>
      dplyr::group_by(gene, lineage) |>
      dplyr::group_modify(
        ~ dplyr::slice_sample(
          .x,
          n = min(nrow(.x), points_per_group)
        )
      ) |>
      dplyr::ungroup()

    smooth_method <- if (requireNamespace("mgcv", quietly = TRUE)) {
      "gam"
    } else {
      "loess"
    }

    p_dynamic_trend <- ggplot(
      dynamic_points,
      aes(
        x = pseudotime,
        y = expression,
        color = cell_type
      )
    ) +
      geom_point(
        size = 0.35,
        alpha = 0.25
      ) +
      facet_grid(
        gene ~ lineage,
        scales = "free_y"
      ) +
      labs(
        x = "Monocle3 pseudotime",
        y = "log1p normalized expression",
        color = "Cell type",
        title = "Selected genes along Monocle3 trajectories"
      ) +
      theme_classic(base_size = 10) +
      theme(
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        legend.position = "right",
        plot.background = element_rect(fill = "white", color = NA)
      )

    if (identical(smooth_method, "gam")) {
      p_dynamic_trend <- p_dynamic_trend +
        geom_smooth(
          data = dynamic_long,
          aes(
            x = pseudotime,
            y = expression,
            group = lineage
          ),
          inherit.aes = FALSE,
          method = "gam",
          formula = y ~ s(x, k = 5),
          se = FALSE,
          linewidth = 0.9,
          color = "black"
        )
    } else {
      p_dynamic_trend <- p_dynamic_trend +
        geom_smooth(
          data = dynamic_long,
          aes(
            x = pseudotime,
            y = expression,
            group = lineage
          ),
          inherit.aes = FALSE,
          method = "loess",
          se = FALSE,
          linewidth = 0.9,
          color = "black"
        )
    }

    save_plot_pair(
      p_dynamic_trend,
      plot_dirs$monocle,
      "03_Monocle3_DynamicPlot_style_selected_genes",
      width = max(10, 3.2 * length(biological_partitions_use)),
      height = max(7, 2.1 * length(dynamic_features_use))
    )

    write.csv(
      dynamic_long,
      file.path(
        plot_dirs$monocle,
        "03_Monocle3_DynamicPlot_style_data.csv"
      ),
      row.names = FALSE
    )
    }
  }

  write.csv(
    data.frame(
      monocle_partition = biological_partitions_use,
      lineage_label = unname(
        lineage_map[biological_partitions_use]
      ),
      biological_interpretation = TRUE,
      stringsAsFactors = FALSE
    ),
    file.path(
      plot_dirs$monocle,
      "00_Monocle3_partition_to_lineage_map.csv"
    ),
    row.names = FALSE
  )
}

source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/qc_before_after.R")
paper_plot_goat_qc_before_after(project_dir, plot_dirs$qc)
