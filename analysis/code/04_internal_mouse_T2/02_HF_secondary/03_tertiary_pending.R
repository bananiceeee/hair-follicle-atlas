#### T2小鼠单细胞分析：HF混合亚群7/8局部重聚类、marker探索、三级注释与映射 ####
# 运行顺序：
# 04c_apply_HF_subannotation_T2.R
# → 本脚本首次运行：
#   1）分别提取hf_subcluster 7和8；
#   2）分别进行局部重聚类；
#   3）输出局部UMAP、差异marker和marker探索DotPlot；
#   4）生成三级人工注释模板。
# → 人工填写：
#   results/04d_HF_tertiary_annotation/
#   04d_HF_tertiary_annotation_template.csv
# → 再次运行本脚本：
#   1）读取已填写模板；
#   2）把三级标签写入亚群7和8局部对象；
#   3）按细胞名映射回完整HF对象；
#   4）生成hf_final_label；
#   5）保存最终完整对象。
#
# 设计原则：
# 1）亚群7和8分别局部重聚类，避免新的聚类只重复7与8之间的差异；
# 2）局部重聚类不修改04b生成的整体hf_umap坐标；
# 3）局部UMAP仅用于展示亚群7或8内部结构；
# 4）整体对象继续保留hf_subcluster和hf_subtype_label；
# 5）亚群7/8的三级标签写入hf_tertiary_label；
# 6）最终标签写入hf_final_label；
# 7）marker探索固定使用IRS、CX、ORS_SB和HFSC四组marker；
# 8）首次运行模板未填写时不伪造标签，只输出探索结果和模板。

source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(grid)
})

#### 02.输入、输出路径与分析参数 ####

input_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

output_rds <- file.path(
  rds_dir,
  "04d_T2_HF_related_tertiary_annotated.rds"
)

tertiary_result_dir <- file.path(
  result_dir,
  "04d_HF_tertiary_annotation"
)

tertiary_plot_dir <- file.path(
  diagnostic_plot_dir,
  "04d_HF_tertiary_annotation"
)

tertiary_umap_plot_dir <- file.path(
  tertiary_plot_dir,
  "01_local_UMAP"
)

tertiary_marker_plot_dir <- file.path(
  tertiary_plot_dir,
  "02_marker_exploration_DotPlot"
)

dir.create(
  tertiary_result_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  tertiary_umap_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  tertiary_marker_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_rds)) {
  stop("未找到毛囊二次注释对象：", input_rds)
}

# 需要在亚群内部继续检查的04b二次亚群。
target_subclusters <- c("7", "8")

# 每个父亚群的正式局部重聚类参数。
# 后续如需调整，只修改此表。
recluster_parameter_table <- data.frame(
  parent_hf_subcluster = c("7", "8"),
  npcs_use = c(30L, 30L),
  dims_max = c(15L, 15L),
  selected_resolution = c(0.2, 0.2),
  stringsAsFactors = FALSE
)

# 同时计算多个分辨率，但正式结果使用selected_resolution。
resolution_grid <- c(0.1, 0.2, 0.3, 0.4)

seu_hf <- readRDS(input_rds)

#### 03.完整HF对象基础检查 ####

required_meta <- c(
  "sample_id",
  "condition",
  "replicate",
  "hf_source_cluster",
  "hf_source_label",
  "hf_subcluster",
  "hf_subtype_label"
)

missing_meta <- setdiff(
  required_meta,
  colnames(seu_hf@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "输入对象缺少metadata列：",
    paste(missing_meta, collapse = ", ")
  )
}

if (!"RNA" %in% Seurat::Assays(seu_hf)) {
  stop("输入对象缺少RNA assay。")
}

missing_targets <- setdiff(
  target_subclusters,
  unique(as.character(seu_hf$hf_subcluster))
)

if (length(missing_targets) > 0) {
  stop(
    "输入对象中缺少目标hf_subcluster：",
    paste(missing_targets, collapse = ", ")
  )
}

if (
  any(
    grepl(
      "^chx1[-_]",
      rownames(seu_hf),
      ignore.case = TRUE
    )
  )
) {
  stop(
    "对象中仍存在山羊chx1前缀基因；",
    "T2下游分析应只使用小鼠表达矩阵。"
  )
}

#### 04.通用函数与marker定义 ####

canonical_gene <- function(x) {
  toupper(
    gsub(
      "[^A-Za-z0-9]",
      "",
      x
    )
  )
}

match_marker_to_object <- function(
    marker,
    object_genes
) {
  object_key <- canonical_gene(object_genes)
  marker_key <- canonical_gene(marker)
  
  hit <- object_genes[
    object_key == marker_key
  ]
  
  if (length(hit) > 0) {
    hit[1]
  } else {
    NA_character_
  }
}

# 亚群7和8内部鉴定固定使用以下marker。
# marker组顺序和组内基因顺序均固定。
tertiary_marker_groups <- list(
  "IRS" = c(
    "KRT71",
    "KRT27",
    "KRT72",
    "KRT73",
    "PRSS53",
    "TCHH",
    "FBP1",
    "CRYBA4"
  ),
  "CX" = c(
    "KRT35",
    "RNASET2B",
    "DAPL1",
    "SELENBP1",
    "HSPB1",
    "TAGLN3",
    "KRT36",
    "KRT31"
  ),
  "ORS_SB" = c(
    "BARX2",
    "KRT5",
    "KRT14",
    "PTHLH"
  ),
  "HFSC" = c(
    "SOX9",
    "CD34",
    "LHX2",
    "LGR5"
  )
)

tertiary_marker_panel_table <- dplyr::bind_rows(
  lapply(
    names(tertiary_marker_groups),
    function(marker_group) {
      data.frame(
        marker_group = marker_group,
        marker_gene = tertiary_marker_groups[[marker_group]],
        marker_order = seq_along(
          tertiary_marker_groups[[marker_group]]
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  tertiary_marker_panel_table,
  file.path(
    tertiary_result_dir,
    "04d_HF_tertiary_marker_panel_used.csv"
  ),
  row.names = FALSE
)

technical_feature_pattern <- paste0(
  "^mt-|",
  "^Mt-|",
  "^Rpl|",
  "^Rps|",
  "^Hba|",
  "^Hbb|",
  "^Gm[0-9]+$"
)

get_resolution_column <- function(
    metadata_columns,
    graph_name,
    resolution
) {
  expected_column <- paste0(
    graph_name,
    "_res.",
    resolution
  )
  
  if (expected_column %in% metadata_columns) {
    return(expected_column)
  }
  
  candidate_columns <- grep(
    paste0(
      "^",
      graph_name,
      "_res\\."
    ),
    metadata_columns,
    value = TRUE
  )
  
  if (length(candidate_columns) == 0) {
    stop(
      "未找到图 ",
      graph_name,
      " 对应的聚类列。"
    )
  }
  
  resolution_suffix <- sub(
    paste0(
      "^",
      graph_name,
      "_res\\."
    ),
    "",
    candidate_columns
  )
  
  resolution_numeric <- suppressWarnings(
    as.numeric(resolution_suffix)
  )
  
  hit <- candidate_columns[
    !is.na(resolution_numeric) &
      abs(resolution_numeric - resolution) < 1e-8
  ]
  
  if (length(hit) != 1) {
    stop(
      "无法唯一定位resolution = ",
      resolution,
      " 的聚类列。当前候选列：",
      paste(candidate_columns, collapse = ", ")
    )
  }
  
  hit
}

summarise_local_cluster <- function(
    object,
    cluster_col,
    parent_cluster
) {
  meta <- object@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::mutate(
      tertiary_cluster = as.character(
        .data[[cluster_col]]
      ),
      sample_id = as.character(sample_id),
      condition = as.character(condition),
      hf_source_cluster = as.character(
        hf_source_cluster
      ),
      hf_source_label = as.character(
        hf_source_label
      )
    )
  
  base_summary <- meta |>
    dplyr::count(
      tertiary_cluster,
      name = "n_cells_total"
    )
  
  sample_summary <- meta |>
    dplyr::count(
      tertiary_cluster,
      sample_id,
      name = "n_cells"
    ) |>
    dplyr::group_by(tertiary_cluster) |>
    dplyr::summarise(
      sample_distribution = paste0(
        sample_id,
        ":",
        n_cells,
        collapse = "; "
      ),
      .groups = "drop"
    )
  
  condition_summary <- meta |>
    dplyr::count(
      tertiary_cluster,
      condition,
      name = "n_cells"
    ) |>
    dplyr::group_by(tertiary_cluster) |>
    dplyr::summarise(
      condition_distribution = paste0(
        condition,
        ":",
        n_cells,
        collapse = "; "
      ),
      .groups = "drop"
    )
  
  source_summary <- meta |>
    dplyr::count(
      tertiary_cluster,
      hf_source_cluster,
      hf_source_label,
      name = "n_cells"
    ) |>
    dplyr::group_by(tertiary_cluster) |>
    dplyr::arrange(
      dplyr::desc(n_cells),
      .by_group = TRUE
    ) |>
    dplyr::summarise(
      dominant_source_cluster = hf_source_cluster[1],
      dominant_source_label = hf_source_label[1],
      source_distribution = paste0(
        hf_source_label,
        "(c",
        hf_source_cluster,
        "):",
        n_cells,
        collapse = "; "
      ),
      .groups = "drop"
    )
  
  base_summary |>
    dplyr::left_join(
      sample_summary,
      by = "tertiary_cluster"
    ) |>
    dplyr::left_join(
      condition_summary,
      by = "tertiary_cluster"
    ) |>
    dplyr::left_join(
      source_summary,
      by = "tertiary_cluster"
    ) |>
    dplyr::mutate(
      parent_hf_subcluster = as.character(
        parent_cluster
      ),
      tertiary_cluster_key = paste0(
        parent_cluster,
        "_",
        tertiary_cluster
      )
    ) |>
    dplyr::select(
      parent_hf_subcluster,
      tertiary_cluster,
      tertiary_cluster_key,
      n_cells_total,
      sample_distribution,
      condition_distribution,
      dominant_source_cluster,
      dominant_source_label,
      source_distribution
    )
}

recluster_one_parent <- function(
    object,
    parent_cluster,
    npcs_use,
    dims_max,
    resolution_grid,
    selected_resolution
) {
  cells_use <- rownames(object@meta.data)[
    as.character(object$hf_subcluster) ==
      as.character(parent_cluster)
  ]
  
  if (length(cells_use) < 30) {
    stop(
      "hf_subcluster ",
      parent_cluster,
      " 仅有 ",
      length(cells_use),
      " 个细胞，不适合按当前流程进行局部重聚类。"
    )
  }
  
  sub <- subset(
    object,
    cells = cells_use
  )
  
  sub$parent_hf_subcluster <- as.character(
    parent_cluster
  )
  
  # RNA assay用于重新寻找当前局部子集的高变基因。
  Seurat::DefaultAssay(sub) <- "RNA"
  
  if (
    "JoinLayers" %in%
    getNamespaceExports("SeuratObject") &&
    length(
      SeuratObject::Layers(
        sub[["RNA"]]
      )
    ) > 2
  ) {
    sub[["RNA"]] <- SeuratObject::JoinLayers(
      sub[["RNA"]]
    )
  }
  
  sub <- Seurat::NormalizeData(
    object = sub,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  sub <- Seurat::FindVariableFeatures(
    object = sub,
    assay = "RNA",
    selection.method = "vst",
    nfeatures = min(
      2500,
      nrow(sub[["RNA"]])
    ),
    verbose = FALSE
  )
  
  local_variable_features <- Seurat::VariableFeatures(
    sub[["RNA"]]
  )
  
  local_variable_features <- local_variable_features[
    !grepl(
      technical_feature_pattern,
      local_variable_features
    )
  ]
  
  # PCA/邻接图优先使用integrated assay；
  # 若不存在则回退至SCT，再回退至RNA。
  clustering_assay <- if (
    "integrated" %in% Seurat::Assays(sub)
  ) {
    "integrated"
  } else if (
    "SCT" %in% Seurat::Assays(sub)
  ) {
    "SCT"
  } else {
    "RNA"
  }
  
  assay_scaled_features <- tryCatch(
    rownames(
      Seurat::GetAssayData(
        sub,
        assay = clustering_assay,
        slot = "scale.data"
      )
    ),
    error = function(e) {
      character(0)
    }
  )
  
  assay_available_features <- if (
    length(assay_scaled_features) > 0
  ) {
    assay_scaled_features
  } else {
    rownames(
      sub[[clustering_assay]]
    )
  }
  
  features_use <- intersect(
    local_variable_features,
    assay_available_features
  )
  
  if (length(features_use) < 200) {
    warning(
      "hf_subcluster ",
      parent_cluster,
      " 的局部RNA高变基因与 ",
      clustering_assay,
      " assay交集少于200；",
      "回退至该assay当前VariableFeatures。"
    )
    
    features_use <- intersect(
      Seurat::VariableFeatures(sub),
      assay_available_features
    )
    
    features_use <- features_use[
      !grepl(
        technical_feature_pattern,
        features_use
      )
    ]
  }
  
  if (length(features_use) < 100) {
    stop(
      "hf_subcluster ",
      parent_cluster,
      " 可用于局部PCA的特征不足100。",
      "当前数量：",
      length(features_use)
    )
  }
  
  Seurat::DefaultAssay(sub) <- clustering_assay
  
  if (clustering_assay == "RNA") {
    sub <- Seurat::ScaleData(
      object = sub,
      assay = "RNA",
      features = features_use,
      verbose = FALSE
    )
  }
  
  npcs_actual <- min(
    as.integer(npcs_use),
    length(features_use) - 1L,
    ncol(sub) - 1L
  )
  
  if (npcs_actual < 5) {
    stop(
      "hf_subcluster ",
      parent_cluster,
      " 可计算PC数量不足5。"
    )
  }
  
  dims_use <- seq_len(
    min(
      as.integer(dims_max),
      npcs_actual
    )
  )
  
  pca_name <- paste0(
    "hf",
    parent_cluster,
    "_tertiary_pca"
  )
  
  pca_key <- paste0(
    "HF",
    parent_cluster,
    "PC_"
  )
  
  graph_name <- paste0(
    "hf",
    parent_cluster,
    "_tertiary_snn"
  )
  
  umap_name <- paste0(
    "hf",
    parent_cluster,
    "_tertiary_umap"
  )
  
  umap_key <- paste0(
    "HF",
    parent_cluster,
    "UMAP_"
  )
  
  cluster_col <- paste0(
    "hf",
    parent_cluster,
    "_tertiary_cluster"
  )
  
  sub <- Seurat::RunPCA(
    object = sub,
    assay = clustering_assay,
    features = features_use,
    npcs = npcs_actual,
    reduction.name = pca_name,
    reduction.key = pca_key,
    verbose = FALSE
  )
  
  sub <- Seurat::FindNeighbors(
    object = sub,
    reduction = pca_name,
    dims = dims_use,
    graph.name = graph_name,
    verbose = FALSE
  )
  
  sub <- Seurat::FindClusters(
    object = sub,
    graph.name = graph_name,
    resolution = resolution_grid,
    verbose = FALSE
  )
  
  selected_cluster_col <- get_resolution_column(
    metadata_columns = colnames(
      sub@meta.data
    ),
    graph_name = graph_name,
    resolution = selected_resolution
  )
  
  selected_values <- as.character(
    sub@meta.data[[selected_cluster_col]]
  )
  
  selected_levels <- as.character(
    sort(
      unique(
        as.integer(selected_values)
      )
    )
  )
  
  sub[[cluster_col]] <- factor(
    selected_values,
    levels = selected_levels
  )
  
  Seurat::Idents(sub) <- cluster_col
  
  sub <- Seurat::RunUMAP(
    object = sub,
    reduction = pca_name,
    dims = dims_use,
    reduction.name = umap_name,
    reduction.key = umap_key,
    verbose = FALSE
  )
  
  # 差异marker始终使用RNA assay。
  Seurat::DefaultAssay(sub) <- "RNA"
  Seurat::Idents(sub) <- cluster_col
  
  markers <- Seurat::FindAllMarkers(
    object = sub,
    assay = "RNA",
    slot = "data",
    only.pos = TRUE,
    min.pct = 0.15,
    logfc.threshold = 0.15,
    test.use = "wilcox",
    verbose = TRUE
  )
  
  top10_markers <- if (nrow(markers) > 0) {
    markers |>
      dplyr::group_by(cluster) |>
      dplyr::arrange(
        dplyr::desc(avg_log2FC),
        .by_group = TRUE
      ) |>
      dplyr::slice_head(n = 10) |>
      dplyr::ungroup()
  } else {
    markers
  }
  
  cluster_summary <- summarise_local_cluster(
    object = sub,
    cluster_col = cluster_col,
    parent_cluster = parent_cluster
  )
  
  parameter_summary <- data.frame(
    parent_hf_subcluster = parent_cluster,
    n_cells = ncol(sub),
    clustering_assay = clustering_assay,
    n_variable_features = length(features_use),
    npcs_actual = npcs_actual,
    dims_use = paste0(
      min(dims_use),
      ":",
      max(dims_use)
    ),
    resolution_grid = paste(
      resolution_grid,
      collapse = ","
    ),
    selected_resolution = selected_resolution,
    selected_cluster_column = selected_cluster_col,
    tertiary_cluster_column = cluster_col,
    local_umap_reduction = umap_name,
    stringsAsFactors = FALSE
  )
  
  list(
    object = sub,
    markers = markers,
    top10_markers = top10_markers,
    cluster_summary = cluster_summary,
    parameter_summary = parameter_summary,
    cluster_col = cluster_col,
    umap_name = umap_name
  )
}

plot_grouped_tertiary_dotplot <- function(
    object,
    marker_groups,
    group_by,
    parent_cluster,
    out_dir,
    filename_suffix,
    plot_title,
    width = 16
) {
  if (!group_by %in% colnames(object@meta.data)) {
    stop(
      "DotPlot分组列不存在：",
      group_by
    )
  }
  
  if (!"RNA" %in% Seurat::Assays(object)) {
    stop("局部对象缺少RNA assay。")
  }
  
  Seurat::DefaultAssay(object) <- "RNA"
  
  object <- tryCatch(
    Seurat::NormalizeData(
      object = object,
      assay = "RNA",
      normalization.method = "LogNormalize",
      scale.factor = 10000,
      verbose = FALSE
    ),
    error = function(e) {
      warning(
        "NormalizeData失败，将尝试使用已有RNA data层：",
        conditionMessage(e)
      )
      object
    }
  )
  
  object_genes <- rownames(
    object[["RNA"]]
  )
  
  marker_match <- dplyr::bind_rows(
    lapply(
      names(marker_groups),
      function(marker_group) {
        genes <- marker_groups[[marker_group]]
        
        data.frame(
          marker_group = marker_group,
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
      present = !is.na(matched_gene) &
        matched_gene %in% object_genes,
      marker_group = factor(
        marker_group,
        levels = names(marker_groups)
      )
    )
  
  filename_base <- paste0(
    "04d_HF_subcluster",
    parent_cluster,
    "_",
    filename_suffix
  )
  
  write.csv(
    marker_match,
    file.path(
      out_dir,
      paste0(
        filename_base,
        "_marker_match.csv"
      )
    ),
    row.names = FALSE
  )
  
  marker_df <- marker_match |>
    dplyr::filter(present) |>
    dplyr::arrange(
      marker_group,
      gene_order
    )
  
  if (nrow(marker_df) == 0) {
    warning(
      "hf_subcluster ",
      parent_cluster,
      " 的 ",
      filename_suffix,
      " 未匹配到可绘制marker。"
    )
    
    return(
      invisible(NULL)
    )
  }
  
  features_use <- unique(
    marker_df$matched_gene
  )
  
  dot_data <- Seurat::DotPlot(
    object = object,
    features = features_use,
    assay = "RNA",
    group.by = group_by,
    scale = TRUE,
    dot.scale = 7
  )$data |>
    dplyr::mutate(
      matched_gene = as.character(
        features.plot
      ),
      local_cluster = as.character(id)
    ) |>
    dplyr::left_join(
      marker_df |>
        dplyr::select(
          marker_group,
          marker_query,
          matched_gene,
          gene_order
        ),
      by = "matched_gene"
    ) |>
    dplyr::mutate(
      marker_group = factor(
        marker_group,
        levels = names(marker_groups)
      ),
      gene_group_key = paste(
        marker_group,
        matched_gene,
        sep = "___"
      )
    )
  
  local_levels <- if (
    is.factor(
      object@meta.data[[group_by]]
    )
  ) {
    levels(
      object@meta.data[[group_by]]
    )
  } else {
    unique(
      as.character(
        object@meta.data[[group_by]]
      )
    )
  }
  
  local_levels_numeric <- suppressWarnings(
    as.integer(local_levels)
  )
  
  if (all(!is.na(local_levels_numeric))) {
    local_levels <- as.character(
      sort(local_levels_numeric)
    )
  }
  
  local_levels <- local_levels[
    local_levels %in%
      unique(dot_data$local_cluster)
  ]
  
  # 为了使cluster 0、1、2从上到下展示，
  # ggplot离散y轴levels需要反向设置。
  dot_data$local_cluster <- factor(
    dot_data$local_cluster,
    levels = rev(local_levels)
  )
  
  gene_levels <- marker_df |>
    dplyr::mutate(
      gene_group_key = paste(
        marker_group,
        matched_gene,
        sep = "___"
      )
    ) |>
    dplyr::arrange(
      marker_group,
      gene_order
    ) |>
    dplyr::pull(gene_group_key)
  
  dot_data$gene_group_key <- factor(
    dot_data$gene_group_key,
    levels = unique(gene_levels)
  )
  
  p <- ggplot2::ggplot(
    dot_data,
    ggplot2::aes(
      x = gene_group_key,
      y = local_cluster
    )
  ) +
    ggplot2::geom_point(
      ggplot2::aes(
        size = pct.exp,
        color = avg.exp.scaled
      )
    ) +
    ggplot2::scale_size(
      range = c(0, 6),
      limits = c(0, 100),
      breaks = c(
        0,
        25,
        50,
        75,
        100
      ),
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
      labels = function(x) {
        sub(
          "^.*___",
          "",
          x
        )
      }
    ) +
    ggplot2::facet_grid(
      cols = ggplot2::vars(
        marker_group
      ),
      scales = "free_x",
      space = "free_x"
    ) +
    ggplot2::labs(
      title = plot_title,
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme_bw(
      base_size = 10
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      panel.grid.major = ggplot2::element_line(
        linewidth = 0.22,
        color = "grey90"
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(
        color = "grey72",
        fill = NA,
        linewidth = 0.35
      ),
      strip.background = ggplot2::element_rect(
        fill = "grey96",
        color = "grey72",
        linewidth = 0.35
      ),
      strip.text = ggplot2::element_text(
        face = "bold",
        size = 9
      ),
      axis.text.x = ggplot2::element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 9
      ),
      axis.text.y = ggplot2::element_text(
        size = 10
      ),
      panel.spacing.x = grid::unit(
        0.12,
        "lines"
      ),
      legend.position = "right"
    )
  
  plot_height <- max(
    5,
    length(local_levels) * 0.42 + 2.5
  )
  
  save_png(
    p,
    file.path(
      out_dir,
      paste0(
        filename_base,
        ".png"
      )
    ),
    width = width,
    height = plot_height,
    dpi = 600
  )
  
  ggplot2::ggsave(
    filename = file.path(
      out_dir,
      paste0(
        filename_base,
        ".pdf"
      )
    ),
    plot = p,
    width = width,
    height = plot_height,
    units = "in",
    bg = "white"
  )
  
  write.csv(
    dot_data,
    file.path(
      out_dir,
      paste0(
        filename_base,
        "_data.csv"
      )
    ),
    row.names = FALSE
  )
  
  invisible(p)
}

#### 05.分别对亚群7和8进行局部重聚类 ####

local_results <- list()

for (
  i in seq_len(
    nrow(recluster_parameter_table)
  )
) {
  parent_cluster <- as.character(
    recluster_parameter_table$
      parent_hf_subcluster[i]
  )
  
  message(
    "开始局部重聚类：hf_subcluster ",
    parent_cluster
  )
  
  one_result <- recluster_one_parent(
    object = seu_hf,
    parent_cluster = parent_cluster,
    npcs_use = recluster_parameter_table$
      npcs_use[i],
    dims_max = recluster_parameter_table$
      dims_max[i],
    resolution_grid = resolution_grid,
    selected_resolution =
      recluster_parameter_table$
      selected_resolution[i]
  )
  
  local_results[[parent_cluster]] <- one_result
  
  local_rds <- file.path(
    rds_dir,
    paste0(
      "04d_T2_HF_subcluster",
      parent_cluster,
      "_reclustered.rds"
    )
  )
  
  saveRDS(
    one_result$object,
    local_rds
  )
  
  write.csv(
    one_result$markers,
    file.path(
      tertiary_result_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_tertiary_markers.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    one_result$top10_markers,
    file.path(
      tertiary_result_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_tertiary_top10_markers.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    one_result$cluster_summary,
    file.path(
      tertiary_result_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_cluster_summary.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    one_result$parameter_summary,
    file.path(
      tertiary_result_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_parameter_summary.csv"
      )
    ),
    row.names = FALSE
  )
  
  p_cluster <- Seurat::DimPlot(
    one_result$object,
    reduction = one_result$umap_name,
    group.by = one_result$cluster_col,
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggplot2::ggtitle(
      paste0(
        "HF subcluster ",
        parent_cluster,
        ": tertiary clusters"
      )
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      legend.title = ggplot2::element_blank()
    )
  
  save_png(
    p_cluster,
    file.path(
      tertiary_umap_plot_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_tertiary_cluster_UMAP.png"
      )
    ),
    width = 7,
    height = 5.5,
    dpi = 600
  )
  
  ggplot2::ggsave(
    filename = file.path(
      tertiary_umap_plot_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_tertiary_cluster_UMAP.pdf"
      )
    ),
    plot = p_cluster,
    width = 7,
    height = 5.5,
    units = "in",
    bg = "white"
  )
  
  p_sample <- Seurat::DimPlot(
    one_result$object,
    reduction = one_result$umap_name,
    group.by = "sample_id",
    label = FALSE,
    raster = FALSE
  ) +
    ggplot2::ggtitle(
      paste0(
        "HF subcluster ",
        parent_cluster,
        ": samples"
      )
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      legend.title = ggplot2::element_blank()
    )
  
  save_png(
    p_sample,
    file.path(
      tertiary_umap_plot_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_sample_UMAP.png"
      )
    ),
    width = 7,
    height = 5.5,
    dpi = 600
  )
  
  ggplot2::ggsave(
    filename = file.path(
      tertiary_umap_plot_dir,
      paste0(
        "04d_HF_subcluster",
        parent_cluster,
        "_sample_UMAP.pdf"
      )
    ),
    plot = p_sample,
    width = 7,
    height = 5.5,
    units = "in",
    bg = "white"
  )
}

#### 06.亚群7和8 marker探索DotPlot ####
# 本节在生成三级注释模板之前运行。
#
# 每个父亚群均输出：
# 1）IRS、CX、ORS_SB、HFSC四组marker总览DotPlot；
# 2）IRS单独DotPlot；
# 3）CX单独DotPlot；
# 4）ORS_SB单独DotPlot；
# 5）HFSC单独DotPlot；
# 6）每张图的marker_match.csv；
# 7）每张图的实际绘图data.csv。
#
# DotPlot的分组是亚群7或亚群8内部重新得到的tertiary cluster，
# 不是04b中的hf_subcluster。

for (
  parent_cluster in names(local_results)
) {
  one_result <- local_results[[parent_cluster]]
  
  message(
    "开始绘制hf_subcluster ",
    parent_cluster,
    " 的marker探索DotPlot。"
  )
  
  # 6.1 四组marker总览。
  plot_grouped_tertiary_dotplot(
    object = one_result$object,
    marker_groups = tertiary_marker_groups,
    group_by = one_result$cluster_col,
    parent_cluster = parent_cluster,
    out_dir = tertiary_marker_plot_dir,
    filename_suffix =
      "marker_exploration_overview_DotPlot",
    plot_title = paste0(
      "HF subcluster ",
      parent_cluster,
      ": IRS/CX/ORS_SB/HFSC marker overview"
    ),
    width = 16
  )
  
  # 6.2 每个marker panel分别输出。
  for (
    panel_name in names(
      tertiary_marker_groups
    )
  ) {
    one_marker_panel <- tertiary_marker_groups[
      panel_name
    ]
    
    safe_panel_name <- gsub(
      "[^A-Za-z0-9._-]+",
      "_",
      panel_name
    )
    
    plot_grouped_tertiary_dotplot(
      object = one_result$object,
      marker_groups = one_marker_panel,
      group_by = one_result$cluster_col,
      parent_cluster = parent_cluster,
      out_dir = tertiary_marker_plot_dir,
      filename_suffix = paste0(
        "marker_exploration_detail_",
        safe_panel_name,
        "_DotPlot"
      ),
      plot_title = paste0(
        "HF subcluster ",
        parent_cluster,
        ": ",
        panel_name,
        " markers"
      ),
      width = max(
        6,
        length(
          one_marker_panel[[1]]
        ) * 0.5 + 3
      )
    )
  }
}

message(
  "亚群7和8的marker探索DotPlot已输出至：",
  tertiary_marker_plot_dir
)

#### 07.生成或更新三级人工注释模板 ####

annotation_file <- file.path(
  tertiary_result_dir,
  "04d_HF_tertiary_annotation_template.csv"
)

new_template_base <- dplyr::bind_rows(
  lapply(
    local_results,
    function(x) {
      x$cluster_summary
    }
  )
) |>
  dplyr::arrange(
    as.integer(parent_hf_subcluster),
    as.integer(tertiary_cluster)
  )

annotation_fields <- c(
  "hf_tertiary_lineage_final",
  "hf_tertiary_subtype_final",
  "hf_tertiary_label",
  "hf_tertiary_marker_support_final",
  "hf_tertiary_confidence",
  "hf_tertiary_note"
)

if (file.exists(annotation_file)) {
  old_template <- read.csv(
    annotation_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  if (
    "tertiary_cluster_key" %in%
    colnames(old_template)
  ) {
    keep_old_fields <- intersect(
      annotation_fields,
      colnames(old_template)
    )
    
    if (length(keep_old_fields) > 0) {
      old_annotation <- old_template |>
        dplyr::select(
          tertiary_cluster_key,
          dplyr::all_of(
            keep_old_fields
          )
        )
      
      new_template <- new_template_base |>
        dplyr::left_join(
          old_annotation,
          by = "tertiary_cluster_key"
        )
    } else {
      new_template <- new_template_base
    }
  } else {
    warning(
      "已有三级注释模板缺少tertiary_cluster_key；",
      "将备份旧模板并重新生成。"
    )
    
    file.copy(
      annotation_file,
      paste0(
        annotation_file,
        ".backup_without_key"
      ),
      overwrite = TRUE
    )
    
    new_template <- new_template_base
  }
} else {
  new_template <- new_template_base
}

for (nm in annotation_fields) {
  if (!nm %in% colnames(new_template)) {
    new_template[[nm]] <- ""
  }
  
  new_template[[nm]] <- dplyr::coalesce(
    as.character(
      new_template[[nm]]
    ),
    ""
  )
}

new_template <- new_template |>
  dplyr::select(
    parent_hf_subcluster,
    tertiary_cluster,
    tertiary_cluster_key,
    n_cells_total,
    sample_distribution,
    condition_distribution,
    dominant_source_cluster,
    dominant_source_label,
    source_distribution,
    dplyr::all_of(annotation_fields)
  )

write.csv(
  new_template,
  annotation_file,
  row.names = FALSE
)

message(
  "三级注释模板已生成或更新：",
  annotation_file
)

#### 08.检查三级注释模板是否填写完成 ####

annotation_table <- read.csv(
  annotation_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_annotation_cols <- c(
  "parent_hf_subcluster",
  "tertiary_cluster",
  "tertiary_cluster_key",
  annotation_fields
)

missing_annotation_cols <- setdiff(
  required_annotation_cols,
  colnames(annotation_table)
)

if (length(missing_annotation_cols) > 0) {
  stop(
    "三级注释模板缺少列：",
    paste(
      missing_annotation_cols,
      collapse = ", "
    )
  )
}

annotation_table <- annotation_table |>
  dplyr::mutate(
    parent_hf_subcluster = trimws(
      as.character(
        parent_hf_subcluster
      )
    ),
    tertiary_cluster = trimws(
      as.character(
        tertiary_cluster
      )
    ),
    tertiary_cluster_key = trimws(
      as.character(
        tertiary_cluster_key
      )
    ),
    dplyr::across(
      dplyr::all_of(annotation_fields),
      ~ trimws(
        as.character(.x)
      )
    )
  )

if (
  anyDuplicated(
    annotation_table$
    tertiary_cluster_key
  ) > 0
) {
  stop(
    "三级注释模板中存在重复tertiary_cluster_key。"
  )
}

expected_keys <- new_template_base$
  tertiary_cluster_key

missing_keys <- setdiff(
  expected_keys,
  annotation_table$
    tertiary_cluster_key
)

extra_keys <- setdiff(
  annotation_table$
    tertiary_cluster_key,
  expected_keys
)

if (length(missing_keys) > 0) {
  stop(
    "三级注释模板缺少以下局部cluster：",
    paste(
      missing_keys,
      collapse = ", "
    )
  )
}

if (length(extra_keys) > 0) {
  warning(
    "三级注释模板包含当前对象中不存在的局部cluster：",
    paste(
      extra_keys,
      collapse = ", "
    )
  )
}

annotation_complete <- all(
  !is.na(
    annotation_table$
      hf_tertiary_label
  ) &
    annotation_table$
    hf_tertiary_label != ""
)

if (!annotation_complete) {
  saveRDS(
    seu_hf,
    file.path(
      rds_dir,
      "04d_T2_HF_related_before_tertiary_annotation.rds"
    )
  )
  
  message(
    "04d首次运行完成：",
    "已完成亚群7/8局部重聚类、marker分析、",
    "marker探索DotPlot和三级注释模板输出。"
  )
  
  message(
    "请先查看以下目录中的DotPlot：",
    tertiary_marker_plot_dir
  )
  
  message(
    "然后填写三级注释模板中的hf_tertiary_label等字段：",
    annotation_file
  )
  
  message(
    "填写完成后重新运行本脚本，",
    "脚本将自动应用三级标签并生成最终对象：",
    output_rds
  )
  
} else {
  
  #### 09.将三级注释写入亚群7和8局部对象 ####
  
  seu_hf$hf_tertiary_cluster <- NA_character_
  seu_hf$hf_tertiary_cluster_key <- NA_character_
  seu_hf$hf_tertiary_lineage_final <- NA_character_
  seu_hf$hf_tertiary_subtype_final <- NA_character_
  seu_hf$hf_tertiary_label <- NA_character_
  seu_hf$hf_tertiary_marker_support_final <- NA_character_
  seu_hf$hf_tertiary_confidence <- NA_character_
  seu_hf$hf_tertiary_note <- NA_character_
  
  for (
    parent_cluster in names(
      local_results
    )
  ) {
    one_result <- local_results[
      [parent_cluster]
    ]
    
    sub <- one_result$object
    cluster_col <- one_result$cluster_col
    
    sub$hf_tertiary_cluster <- as.character(
      sub@meta.data[[cluster_col]]
    )
    
    sub$hf_tertiary_cluster_key <- paste0(
      parent_cluster,
      "_",
      sub$hf_tertiary_cluster
    )
    
    parent_annotation <- annotation_table |>
      dplyr::filter(
        parent_hf_subcluster ==
          parent_cluster
      )
    
    map_annotation_column <- function(
    column_name
    ) {
      mapping <- stats::setNames(
        parent_annotation[[column_name]],
        parent_annotation$
          tertiary_cluster_key
      )
      
      unname(
        mapping[
          sub$
            hf_tertiary_cluster_key
        ]
      )
    }
    
    for (nm in annotation_fields) {
      sub[[nm]] <- map_annotation_column(
        nm
      )
    }
    
    if (
      any(
        is.na(
          sub$hf_tertiary_label
        ) |
        sub$hf_tertiary_label == ""
      )
    ) {
      stop(
        "hf_subcluster ",
        parent_cluster,
        " 映射后仍有细胞缺少三级标签。"
      )
    }
    
    local_label_order <- parent_annotation |>
      dplyr::arrange(
        as.integer(
          tertiary_cluster
        )
      ) |>
      dplyr::pull(
        hf_tertiary_label
      ) |>
      unique()
    
    sub$hf_tertiary_label <- factor(
      as.character(
        sub$hf_tertiary_label
      ),
      levels = local_label_order
    )
    
    cells_local <- colnames(sub)
    
    if (
      !all(
        cells_local %in%
        colnames(seu_hf)
      )
    ) {
      stop(
        "局部对象中存在完整HF对象没有的细胞：",
        "hf_subcluster ",
        parent_cluster
      )
    }
    
    columns_to_map <- c(
      "hf_tertiary_cluster",
      "hf_tertiary_cluster_key",
      annotation_fields
    )
    
    for (nm in columns_to_map) {
      seu_hf@meta.data[
        cells_local,
        nm
      ] <- as.character(
        sub@meta.data[
          cells_local,
          nm
        ]
      )
    }
    
    # 保存已经写入人工三级注释的局部对象，
    # 供98绘图脚本展示局部UMAP。
    local_annotated_rds <- file.path(
      rds_dir,
      paste0(
        "04d_T2_HF_subcluster",
        parent_cluster,
        "_tertiary_annotated.rds"
      )
    )
    
    saveRDS(
      sub,
      local_annotated_rds
    )
  }
  
  #### 10.将三级标签按细胞名映射回完整HF对象 ####
  
  # 上一节已经通过细胞名将局部metadata写入seu_hf。
  # 本节构建用于最终展示和后续分析的统一标签。
  
  seu_hf$hf_final_label <- as.character(
    seu_hf$hf_subtype_label
  )
  
  tertiary_cells <- !is.na(
    seu_hf$hf_tertiary_label
  ) &
    seu_hf$hf_tertiary_label != ""
  
  seu_hf$hf_final_label[
    tertiary_cells
  ] <- seu_hf$hf_tertiary_label[
    tertiary_cells
  ]
  
  # 非7/8细胞沿用04c二次注释；
  # 亚群7和8细胞使用三级注释。
  subtype_order <- if (
    is.factor(
      seu_hf$hf_subtype_label
    )
  ) {
    levels(
      seu_hf$hf_subtype_label
    )
  } else {
    unique(
      as.character(
        seu_hf$hf_subtype_label
      )
    )
  }
  
  non_tertiary_labels_present <- unique(
    as.character(
      seu_hf$hf_final_label[
        !tertiary_cells
      ]
    )
  )
  
  base_label_order <- subtype_order[
    subtype_order %in%
      non_tertiary_labels_present
  ]
  
  tertiary_label_order <- annotation_table |>
    dplyr::arrange(
      as.integer(
        parent_hf_subcluster
      ),
      as.integer(
        tertiary_cluster
      )
    ) |>
    dplyr::pull(
      hf_tertiary_label
    ) |>
    unique()
  
  final_label_order <- unique(
    c(
      base_label_order,
      tertiary_label_order
    )
  )
  
  final_label_order <- final_label_order[
    final_label_order %in%
      unique(
        seu_hf$hf_final_label
      )
  ]
  
  seu_hf$hf_final_label <- factor(
    seu_hf$hf_final_label,
    levels = final_label_order
  )
  
  Seurat::Idents(seu_hf) <- "hf_final_label"
  
  #### 11.输出三级注释映射和细胞组成统计 ####
  
  write.csv(
    annotation_table |>
      dplyr::arrange(
        as.integer(
          parent_hf_subcluster
        ),
        as.integer(
          tertiary_cluster
        )
      ),
    file.path(
      tertiary_result_dir,
      "04d_HF_tertiary_annotation_mapping_final.csv"
    ),
    row.names = FALSE
  )
  
  write.csv(
    as.data.frame.matrix(
      table(
        seu_hf$hf_final_label,
        seu_hf$sample_id
      )
    ),
    file.path(
      tertiary_result_dir,
      "04d_HF_final_label_by_sample.csv"
    )
  )
  
  write.csv(
    as.data.frame.matrix(
      table(
        seu_hf$hf_final_label,
        seu_hf$condition
      )
    ),
    file.path(
      tertiary_result_dir,
      "04d_HF_final_label_by_condition.csv"
    )
  )
  
  write.csv(
    seu_hf@meta.data |>
      tibble::rownames_to_column(
        "cell_id"
      ) |>
      dplyr::count(
        hf_subcluster,
        hf_subtype_label,
        hf_tertiary_cluster_key,
        hf_tertiary_label,
        hf_final_label,
        sample_id,
        condition,
        name = "n_cells"
      ),
    file.path(
      tertiary_result_dir,
      "04d_HF_final_label_source_sample_long.csv"
    ),
    row.names = FALSE
  )
  
  #### 12.保存最终完整HF对象 ####
  
  saveRDS(
    seu_hf,
    output_rds
  )
  
  message(
    "04d完成：三级注释已应用并映射回完整HF对象。"
  )
  
  message(
    "最终完整对象：",
    output_rds
  )
  
  message(
    "整体hf_umap坐标仍保持04b结果不变；",
    "98绘图脚本可使用hf_final_label重新着色。"
  )
}