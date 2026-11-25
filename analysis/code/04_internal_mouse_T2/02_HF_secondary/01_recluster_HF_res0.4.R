source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### T2小鼠单细胞分析：毛囊相关细胞提取、重聚类与二次注释准备 ####
# 运行顺序：
# 00_setup_T2.R
# 01_preprocess_T2_soupx_corrected.R
# 02_integrate_cluster_T2_revised.R
# 03_marker_annotation_T2_revised.R
# 04_apply_annotation_T2_revised.R
# → 本脚本
#
# 目的：
# 1）从全体一级注释对象中提取毛囊上皮相关细胞；
# 2）对子集重新降维、聚类和UMAP；
# 3）输出二次聚类marker、一次代表marker DotPlot、二次细分marker DotPlot和人工二次注释模板。
#
# 注意：
# - 本脚本不重新做SoupX、QC或doublet去除；
# - 本脚本不把二次注释结果写回全体对象；
# - 后续05b、06b、07b和98_plot_2ed均读取毛囊子集对象。

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

#### 02.输入与输出路径 ####
input_rds <- file.path(
  rds_dir,
  "04_T2_annotated_final.rds"
)

output_rds <- file.path(
  rds_dir,
  "04b_T2_HF_related_reclustered.rds"
)

hf_result_dir <- file.path(
  result_dir,
  "04b_HF_secondary_annotation"
)

hf_plot_dir <- file.path(
  diagnostic_plot_dir,
  "04b_HF_secondary_annotation"
)

dir.create(hf_result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(hf_plot_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_rds)) {
  stop("未找到一级注释对象：", input_rds)
}

seu <- paper_apply_annotation(readRDS(input_rds), "mouse_primary")

#### 03.基础检查 ####
required_meta <- c(
  "sample_id",
  "condition",
  "replicate",
  "seurat_clusters",
  "final_celltype_label",
  "hf_reference_like_final"
)

missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop("一级注释对象缺少metadata列：", paste(missing_meta, collapse = ", "))
}

required_assays <- c("RNA", "SCT")
missing_assays <- setdiff(required_assays, Seurat::Assays(seu))
if (length(missing_assays) > 0) {
  stop("一级注释对象缺少assay：", paste(missing_assays, collapse = ", "))
}

if (any(grepl("^chx1[-_]", rownames(seu), ignore.case = TRUE))) {
  stop("对象中仍存在山羊chx1前缀基因；T2下游分析应只使用小鼠表达矩阵。")
}

#### 04.提取二次注释细胞 ####
# 本轮只保留毛囊上皮相关细胞：
# 5=uHF，10/12=CP，7/8=ORS，14=Mixed，15=IRS/CX，16=ORS/HFSC_like；保留cluster集合不变。
# cluster 4 已修正为 Cycling basal IFE，不进入本轮毛囊上皮二次注释；
# cluster 13 为 FIB/DP candidate，建议后续单独建立探索性分支，不混入本轮上皮二次注释。
hf_related_clusters <- c(
  "5", "7", "8", "10", "12", "14", "15", "16"
)

hf_related_expected_labels <- c(
  "uHF",
  "CP",
  "ORS",
  "Mixed",
  "IRS/CX",
  "ORS/HFSC_like"
)

cluster_value <- as.character(seu$seurat_clusters)
source_label_value <- as.character(seu$hf_reference_like_final)

cells_hf <- rownames(seu@meta.data)[
  cluster_value %in% hf_related_clusters
]

if (length(cells_hf) == 0) {
  stop(
    "没有检测到需要提取的二次注释细胞。请检查seurat_clusters是否包含5/7/8/10/12/14/15/16。\n当前cluster：",
    paste(sort(unique(cluster_value)), collapse = ", ")
  )
}

observed_keep_labels <- sort(unique(source_label_value[cells_hf]))
unexpected_labels <- setdiff(observed_keep_labels, hf_related_expected_labels)
if (length(unexpected_labels) > 0) {
  warning(
    "保留cluster 5/7/8/10/12/14/15/16后检测到未列入hf_related_expected_labels的标签：",
    paste(unexpected_labels, collapse = ", "),
    "。这不影响提取，但请核对一次注释表。"
  )
}

message("提取二次注释细胞数：", length(cells_hf))
message("二次注释来源标签：", paste(observed_keep_labels, collapse = ", "))

seu_hf <- subset(
  seu,
  cells = cells_hf
)

seu_hf$hf_related_keep <- TRUE
seu_hf$hf_source_cluster <- factor(
  as.character(seu_hf$seurat_clusters),
  levels = hf_related_clusters
)

hf_source_levels <- hf_related_expected_labels[
  hf_related_expected_labels %in% unique(as.character(seu_hf$hf_reference_like_final))
]

hf_source_extra <- setdiff(
  unique(as.character(seu_hf$hf_reference_like_final)),
  hf_source_levels
)

hf_source_levels <- c(
  hf_source_levels,
  hf_source_extra
)

seu_hf$hf_source_label <- factor(
  as.character(seu_hf$hf_reference_like_final),
  levels = hf_source_levels
)

#### 05.毛囊相关子集重新降维与聚类 ####
# 聚类/UMAP优先使用integrated assay；若不存在则回退至SCT。
subcluster_assay <- if ("integrated" %in% Seurat::Assays(seu_hf)) {
  "integrated"
} else {
  "SCT"
}

Seurat::DefaultAssay(seu_hf) <- subcluster_assay

npcs_use <- 30
dims_use <- 1:20
# 固定二次注释聚类分辨率：resolution = 0.4。
# 前期已完成0.2/0.3/0.4/0.5/0.6/0.8探索，正式二次注释对象固定使用0.4。
selected_resolution <- 0.4
clustering_resolutions <- selected_resolution

features_use <- Seurat::VariableFeatures(seu_hf)
if (length(features_use) == 0) {
  features_use <- rownames(seu_hf[[subcluster_assay]])
}

features_use <- features_use[
  features_use %in% rownames(seu_hf[[subcluster_assay]])
]

seu_hf <- Seurat::RunPCA(
  object = seu_hf,
  assay = subcluster_assay,
  features = features_use,
  npcs = npcs_use,
  verbose = FALSE
)

p_elbow <- Seurat::ElbowPlot(
  seu_hf,
  ndims = npcs_use
) +
  ggplot2::ggtitle("HF-related subset PCA elbow") +
  ggplot2::theme_bw()

save_png(
  p_elbow,
  file.path(hf_plot_dir, "04b_HF_subset_PCA_elbow.png"),
  width = 7,
  height = 5
)

seu_hf <- Seurat::FindNeighbors(
  object = seu_hf,
  reduction = "pca",
  dims = dims_use,
  graph.name = "hf_snn",
  verbose = FALSE
)

seu_hf <- Seurat::FindClusters(
  object = seu_hf,
  graph.name = "hf_snn",
  resolution = clustering_resolutions,
  verbose = FALSE
)

selected_cluster_col <- paste0(
  "hf_snn_res.",
  selected_resolution
)

if (!selected_cluster_col %in% colnames(seu_hf@meta.data)) {
  candidate_cols <- grep(
    "^hf_snn_res",
    colnames(seu_hf@meta.data),
    value = TRUE
  )
  stop(
    "未找到所选resolution对应的聚类列：", selected_cluster_col,
    "。当前可用列：", paste(candidate_cols, collapse = ", ")
  )
}

# 记录本轮正式二次注释重聚类参数，便于论文方法和结果复核。
parameter_summary <- data.frame(
  parameter = c(
    "subcluster_assay",
    "npcs_use",
    "dims_use",
    "selected_resolution",
    "clustering_resolutions",
    "neighbor_graph"
  ),
  value = c(
    subcluster_assay,
    as.character(npcs_use),
    paste0(min(dims_use), ":", max(dims_use)),
    as.character(selected_resolution),
    paste(clustering_resolutions, collapse = ","),
    "hf_snn"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  parameter_summary,
  file.path(hf_result_dir, "04b_HF_reclustering_parameter_summary.csv"),
  row.names = FALSE
)

seu_hf$hf_subcluster <- factor(
  as.character(seu_hf@meta.data[[selected_cluster_col]]),
  levels = as.character(
    sort(
      unique(
        as.integer(
          as.character(seu_hf@meta.data[[selected_cluster_col]])
        )
      )
    )
  )
)

Seurat::Idents(seu_hf) <- "hf_subcluster"

seu_hf <- Seurat::RunUMAP(
  object = seu_hf,
  reduction = "pca",
  dims = dims_use,
  reduction.name = "hf_umap",
  reduction.key = "HFUMAP_",
  verbose = FALSE
)

#### 06.通用绘图/marker匹配函数 ####
canonical_gene <- function(x) {
  toupper(gsub("[^A-Za-z0-9]", "", x))
}

match_marker_to_object <- function(marker, object_genes) {
  object_key <- canonical_gene(object_genes)
  marker_key <- canonical_gene(marker)
  hit <- object_genes[object_key == marker_key]

  if (length(hit) > 0) {
    hit[1]
  } else {
    NA_character_
  }
}

make_marker_match_df <- function(marker_groups, object_genes) {
  dplyr::bind_rows(
    lapply(
      names(marker_groups),
      function(group_name) {
        genes <- marker_groups[[group_name]]
        if (length(genes) == 0) {
          return(data.frame())
        }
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
  group_order <- group_order[group_order %in% as.character(unique(marker_df$marker_group))]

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

  celltype_levels <- levels(factor(as.character(object@meta.data[[group_by]])))
  if (is.factor(object@meta.data[[group_by]])) {
    celltype_levels <- levels(object@meta.data[[group_by]])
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

  save_png(
    p,
    file.path(out_dir, paste0(filename, ".png")),
    width = width,
    height = height,
    dpi = 600
  )

  paper_ggsave(
    file.path(out_dir, paste0(filename, ".pdf")),
    p,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )

  write.csv(
    dot_data,
    file.path(out_dir, paste0(filename, "_data.csv")),
    row.names = FALSE
  )

  invisible(p)
}

#### 07.输出二次聚类概览 ####
subcluster_by_source <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(
    hf_subcluster,
    hf_source_cluster,
    hf_source_label,
    name = "n_cells"
  ) |>
  dplyr::group_by(hf_subcluster) |>
  dplyr::mutate(
    proportion_in_subcluster = n_cells / sum(n_cells)
  ) |>
  dplyr::ungroup()

write.csv(
  subcluster_by_source,
  file.path(hf_result_dir, "04b_HF_subcluster_by_source_label.csv"),
  row.names = FALSE
)

subcluster_by_sample <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(
    hf_subcluster,
    sample_id,
    condition,
    replicate,
    name = "n_cells"
  ) |>
  dplyr::arrange(hf_subcluster, sample_id)

write.csv(
  subcluster_by_sample,
  file.path(hf_result_dir, "04b_HF_subcluster_by_sample.csv"),
  row.names = FALSE
)

p_umap_subcluster <- Seurat::DimPlot(
  seu_hf,
  reduction = "hf_umap",
  group.by = "hf_subcluster",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggplot2::ggtitle("HF-related subclusters") +
  ggplot2::theme_void() +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    legend.title = ggplot2::element_blank()
  )

save_png(
  p_umap_subcluster,
  file.path(hf_plot_dir, "04b_HF_subcluster_UMAP.png"),
  width = 7,
  height = 5.5
)

p_umap_source <- Seurat::DimPlot(
  seu_hf,
  reduction = "hf_umap",
  group.by = "hf_source_label",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggplot2::ggtitle("HF-related source labels") +
  ggplot2::theme_void() +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    legend.title = ggplot2::element_blank()
  )

save_png(
  p_umap_source,
  file.path(hf_plot_dir, "04b_HF_source_label_UMAP.png"),
  width = 7,
  height = 5.5
)

p_umap_condition <- Seurat::DimPlot(
  seu_hf,
  reduction = "hf_umap",
  group.by = "condition",
  split.by = "condition",
  label = FALSE,
  raster = FALSE
) +
  ggplot2::theme_void() +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold"),
    legend.title = ggplot2::element_blank()
  )

save_png(
  p_umap_condition,
  file.path(hf_plot_dir, "04b_HF_condition_split_UMAP.png"),
  width = 11,
  height = 5.5
)

#### 08.二次聚类marker分析 ####
Seurat::DefaultAssay(seu_hf) <- "RNA"
Seurat::Idents(seu_hf) <- "hf_subcluster"

# Seurat v5对象如果RNA assay存在多个layer，先合并layer，避免FindAllMarkers读取不完整。
if (
  "JoinLayers" %in% getNamespaceExports("SeuratObject") &&
  length(SeuratObject::Layers(seu_hf[["RNA"]])) > 2
) {
  seu_hf[["RNA"]] <- SeuratObject::JoinLayers(
    seu_hf[["RNA"]]
  )
}

# 确保RNA data层存在。若已经NormalizeData过，会自动覆盖/更新data层。
seu_hf <- Seurat::NormalizeData(
  object = seu_hf,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

hf_markers <- Seurat::FindAllMarkers(
  object = seu_hf,
  assay = "RNA",
  slot = "data",
  only.pos = TRUE,
  min.pct = 0.20,
  logfc.threshold = 0.20,
  test.use = "wilcox",
  verbose = TRUE
)


if (nrow(hf_markers) == 0) {
  warning("二次聚类未获得marker，请检查聚类分辨率或marker筛选阈值。")
} else {
  write.csv(
    hf_markers,
    file.path(hf_result_dir, "04b_HF_subcluster_markers.csv"),
    row.names = FALSE
  )
  
  hf_top10_markers <- hf_markers |>
    dplyr::group_by(cluster) |>
    dplyr::arrange(
      dplyr::desc(avg_log2FC),
      .by_group = TRUE
    ) |>
    dplyr::slice_head(n = 10) |>
    dplyr::ungroup()
  
  write.csv(
    hf_top10_markers,
    file.path(hf_result_dir, "04b_HF_top10_markers_by_subcluster.csv"),
    row.names = FALSE
  )
}
#### 09.一次注释代表性marker总览DotPlot ####
primary_marker_groups <- list(
  "CP" = c("KRT6A", "KRT79", "BARX2"),
  "ORS" = c("SOX9", "KRT5", "KRT17", "LHX2"),
  "IRS/CX" = c("GATA3", "KRT25", "KRT71"),
  "Mixed/basal-activated" = c("KRT5", "KRT14", "KRT17", "KRT79", "BARX2")
)

Seurat::DefaultAssay(seu_hf) <- "RNA"
seu_hf <- tryCatch(
  Seurat::NormalizeData(seu_hf, assay = "RNA", verbose = FALSE),
  error = function(e) seu_hf
)

plot_grouped_dotplot(
  object = seu_hf,
  marker_groups = primary_marker_groups,
  group_by = "hf_subcluster",
  assay = "RNA",
  out_dir = hf_plot_dir,
  filename = "04b_HF_primary_marker_DotPlot",
  width = 12,
  height = max(5, length(levels(seu_hf$hf_subcluster)) * 0.35 + 2)
)

#### 10.二次细分marker panel ####
secondary_marker_groups <- list(
  "Inner_layer_cluster" = c("MSX2"),
  "Suprabasal_outer_layer" = c("BARX2", "KRT5", "KRT14", "PTHLH"),
  "Basal_outer_layer" = c("IL11RA1", "SFRP1"),
  "ORS_1ST" = c("SOX9", "LHX2"),
  "ORS_B1" = c("IL11RA1", "SFRP1", "SCRG1", "GNMT"),
  "ORS_B2" = c("IL11RA1", "SFRP1", "EDN2", "TAGLN"),
  "LPC" = c("IL11RA1", "TAGLN", "LGR5", "FGF5", "PORCN"),
  "ORS_SB" = c("BARX2", "KRT5", "KRT14", "PTHLH"),
  "mCP" = c( "KRT14", "KRT6A", "WFDC18"),
  "uCP" = c("KRT14", "KRT6A", "APOE", "CST6", "KRT79"),
  "GL_Matrix_TAC" = c("MT2", "DCN", "ID3", "LEF1", "HMGB2", "CCNB1", "UBE2C"),
  "IRS" = c("KRT71", "KRT27", "KRT72", "KRT73", "PRSS53", "TCHH", "FBP1", "CRYBA4"),
  "CX" = c("KRT35", "RNASET2B", "DAPL1", "SELENBP1", "HSPB1", "TAGLN3", "KRT36", "KRT31"),
  "ME" = c("ALDH1A3", "RGCC", "CSTA1", "FABP4", "KRT75", "KITL", "FOXQ1", "TNNI1")
)

# 10.1 二次细分panel总览，可用于快速浏览。
plot_grouped_dotplot(
  object = seu_hf,
  marker_groups = secondary_marker_groups,
  group_by = "hf_subcluster",
  assay = "RNA",
  out_dir = hf_plot_dir,
  filename = "04b_HF_secondary_marker_overview_DotPlot",
  width = 18,
  height = max(5, length(levels(seu_hf$hf_subcluster)) * 0.35 + 2)
)

# 10.2 每个细分panel单独输出，便于人工二次注释。
for (panel_name in names(secondary_marker_groups)) {
  one_group <- secondary_marker_groups[panel_name]
  safe_panel_name <- gsub("[^A-Za-z0-9._-]+", "_", panel_name)

  plot_grouped_dotplot(
    object = seu_hf,
    marker_groups = one_group,
    group_by = "hf_subcluster",
    assay = "RNA",
    out_dir = hf_plot_dir,
    filename = paste0("04b_HF_detail_marker_DotPlot_", safe_panel_name),
    width = max(6, length(one_group[[1]]) * 0.45 + 3),
    height = max(5, length(levels(seu_hf$hf_subcluster)) * 0.35 + 2)
  )
}

#### 10.3 每个二次亚群top10 marker DotPlot ####
# 说明：
# - 直接使用前面 FindAllMarkers 后得到的 hf_top10_markers；
# - 不重新读取 04b_HF_top10_markers_by_subcluster.csv；
# - 每个 hf_subcluster 单独输出一个 top10 marker DotPlot；
# - DotPlot 使用 RNA assay，便于和前面的 marker panel 保持一致。

top10_dotplot_dir <- file.path(
  hf_plot_dir,
  "top10_marker_dotplots"
)

dir.create(
  top10_dotplot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!exists("hf_top10_markers")) {
  warning(
    "未检测到对象 hf_top10_markers。请确认前面的 FindAllMarkers 成功运行，",
    "并且已生成 hf_top10_markers 后再绘制 top10 marker DotPlot。"
  )
} else if (nrow(hf_top10_markers) == 0) {
  warning("hf_top10_markers 为空，跳过每个亚群 top10 marker DotPlot。")
} else {
  
  if (!all(c("cluster", "gene") %in% colnames(hf_top10_markers))) {
    stop("hf_top10_markers 中缺少 cluster 或 gene 列，请检查 FindAllMarkers 输出。")
  }
  
  Seurat::DefaultAssay(seu_hf) <- "RNA"
  
  # 确保 RNA data 层存在，避免 DotPlot 使用空 data 层。
  seu_hf <- tryCatch(
    Seurat::NormalizeData(
      object = seu_hf,
      assay = "RNA",
      normalization.method = "LogNormalize",
      scale.factor = 10000,
      verbose = FALSE
    ),
    error = function(e) {
      warning("NormalizeData 失败，将继续尝试使用已有 RNA data 层：", conditionMessage(e))
      seu_hf
    }
  )
  
  top10_marker_table <- hf_top10_markers |>
    dplyr::mutate(
      cluster = as.character(cluster),
      gene = as.character(gene)
    ) |>
    dplyr::group_by(cluster) |>
    dplyr::arrange(
      dplyr::desc(avg_log2FC),
      .by_group = TRUE
    ) |>
    dplyr::slice_head(n = 10) |>
    dplyr::ungroup()
  
  write.csv(
    top10_marker_table,
    file.path(
      top10_dotplot_dir,
      "04b_HF_top10_markers_used_for_DotPlot.csv"
    ),
    row.names = FALSE
  )
  
  top10_clusters <- sort(
    unique(top10_marker_table$cluster),
    na.last = TRUE
  )
  
  for (cl in top10_clusters) {
    
    genes_cl <- top10_marker_table |>
      dplyr::filter(cluster == cl) |>
      dplyr::pull(gene) |>
      unique()
    
    genes_cl <- genes_cl[
      !is.na(genes_cl) &
        genes_cl != "" &
        genes_cl %in% rownames(seu_hf[["RNA"]])
    ]
    
    if (length(genes_cl) == 0) {
      warning("cluster ", cl, " 没有可用于 DotPlot 的 top10 marker，跳过。")
      next
    }
    
    one_top10_group <- list(
      genes_cl
    )
    
    names(one_top10_group) <- paste0(
      "Subcluster_",
      cl,
      "_top10"
    )
    
    plot_grouped_dotplot(
      object = seu_hf,
      marker_groups = one_top10_group,
      group_by = "hf_subcluster",
      assay = "RNA",
      out_dir = top10_dotplot_dir,
      filename = paste0(
        "04b_HF_top10_marker_DotPlot_subcluster_",
        cl
      ),
      width = max(
        6,
        length(genes_cl) * 0.45 + 3
      ),
      height = max(
        5,
        length(levels(seu_hf$hf_subcluster)) * 0.35 + 2
      )
    )
  }
}

#### 10.4 所有二次亚群top10 marker总览DotPlot ####
if (exists("top10_marker_table") && nrow(top10_marker_table) > 0) {
  
  top10_marker_groups <- split(
    top10_marker_table$gene,
    top10_marker_table$cluster
  )
  
  top10_marker_groups <- lapply(
    top10_marker_groups,
    unique
  )
  
  names(top10_marker_groups) <- paste0(
    "Subcluster_",
    names(top10_marker_groups),
    "_top10"
  )
  
  plot_grouped_dotplot(
    object = seu_hf,
    marker_groups = top10_marker_groups,
    group_by = "hf_subcluster",
    assay = "RNA",
    out_dir = top10_dotplot_dir,
    filename = "04b_HF_top10_marker_overview_DotPlot",
    width = max(
      14,
      length(unique(top10_marker_table$gene)) * 0.22 + 5
    ),
    height = max(
      5,
      length(levels(seu_hf$hf_subcluster)) * 0.35 + 2
    )
  )
}

#### 11.输出二次注释模板 ####
subcluster_source_summary <- subcluster_by_source |>
  dplyr::group_by(hf_subcluster) |>
  dplyr::arrange(
    dplyr::desc(n_cells),
    .by_group = TRUE
  ) |>
  dplyr::summarise(
    dominant_source_label = as.character(hf_source_label[1]),
    dominant_source_cluster = as.character(hf_source_cluster[1]),
    dominant_source_fraction = proportion_in_subcluster[1],
    source_composition = paste0(
      as.character(hf_source_label),
      "(c",
      as.character(hf_source_cluster),
      "):",
      n_cells,
      " cells/",
      sprintf("%.1f", proportion_in_subcluster * 100),
      "%",
      collapse = "; "
    ),
    .groups = "drop"
  )

subcluster_sample_summary <- subcluster_by_sample |>
  dplyr::group_by(hf_subcluster) |>
  dplyr::summarise(
    n_cells_total = sum(n_cells),
    sample_distribution = paste0(
      sample_id,
      ":",
      n_cells,
      collapse = "; "
    ),
    .groups = "drop"
  )

annotation_template <- data.frame(
  hf_subcluster = levels(seu_hf$hf_subcluster),
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(
    subcluster_source_summary,
    by = "hf_subcluster"
  ) |>
  dplyr::left_join(
    subcluster_sample_summary,
    by = "hf_subcluster"
  ) |>
  dplyr::mutate(
    hf_lineage_final = "",
    hf_subtype_final = "",
    hf_subtype_label = "",
    hf_marker_support_final = "",
    hf_subannotation_confidence = "",
    hf_subannotation_note = ""
  ) |>
  dplyr::select(
    hf_subcluster,
    dominant_source_label,
    dominant_source_cluster,
    dominant_source_fraction,
    n_cells_total,
    sample_distribution,
    source_composition,
    hf_lineage_final,
    hf_subtype_final,
    hf_subtype_label,
    hf_marker_support_final,
    hf_subannotation_confidence,
    hf_subannotation_note
  )

write.csv(
  annotation_template,
  file.path(hf_result_dir, "04b_HF_annotation_template.csv"),
  row.names = FALSE
)

#### 12.保存重聚类对象 ####
saveRDS(
  seu_hf,
  output_rds
)

message("04b完成：", output_rds)
message("请填写二次注释模板：", file.path(hf_result_dir, "04b_HF_annotation_template.csv"))
