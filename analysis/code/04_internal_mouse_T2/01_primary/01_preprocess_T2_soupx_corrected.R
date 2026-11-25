#### T2小鼠单细胞分析：读取、物种判定、QC、SoupX和scDblFinder ####

# source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(SoupX)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(SummarizedExperiment)
})

#### 02.读取矩阵与基因名称处理函数 ####
# 注意：keep_mouse_genes()会统一处理基因名称。
# 修改该函数后必须清空旧对象并从脚本开头重新运行，
# 不能沿用此前生成的sample_input_list、raw_seurat_list或qc_object_list。
read_one_matrix <- function(matrix_dir) {
  files_required <- c(
    "matrix.mtx.gz",
    "features.tsv.gz",
    "barcodes.tsv.gz"
  )

  missing_files <- files_required[
    !file.exists(file.path(matrix_dir, files_required))
  ]

  if (length(missing_files) > 0) {
    stop(
      "目录缺少矩阵文件：", matrix_dir, "\n",
      paste(missing_files, collapse = ", ")
    )
  }

  mat <- Matrix::readMM(file.path(matrix_dir, "matrix.mtx.gz"))
  feature_table <- read.delim(
    file.path(matrix_dir, "features.tsv.gz"),
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE
  )
  barcode_table <- read.delim(
    file.path(matrix_dir, "barcodes.tsv.gz"),
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  gene_names <- if (ncol(feature_table) >= 2) {
    feature_table[[2]]
  } else {
    feature_table[[1]]
  }

  rownames(mat) <- make.unique(gene_names)
  colnames(mat) <- barcode_table[[1]]
  methods::as(mat, "dgCMatrix")
}

is_mouse_gene <- function(x) {
  grepl("^(mm39|mm10)[-_]", x, ignore.case = TRUE)
}

is_goat_gene <- function(x) {
  grepl("^chx1[-_]", x, ignore.case = TRUE)
}

strip_mouse_prefix <- function(x) {
  sub("^(mm39|mm10)[-_]", "", x, ignore.case = TRUE)
}


#### 02.1.定义当前mm39参考中的线粒体基因 ####
# 已根据实际用于建库的genes.gtf确认：
# 小鼠线粒体序列位于mm39_NC_005089.1；
# 对应13个蛋白编码线粒体基因的gene symbol如下。
#
# 当前矩阵原始feature名称为mm39_ND1等；
# keep_mouse_genes()去除mm39_前缀后，Seurat对象中的名称为ND1等；
# 因此不能再依据传统mt前缀匹配。

mouse_mt_symbols <- c(
  "ATP6", "ATP8",
  "COX1", "COX2", "COX3",
  "CYTB",
  "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"
)

find_mouse_mt_genes <- function(feature_names) {
  feature_names[toupper(feature_names) %in% mouse_mt_symbols]
}

calculate_percent_mt <- function(seu, assay = "RNA") {
  mt_genes <- find_mouse_mt_genes(rownames(seu))

  missing_mt_genes <- setdiff(
    mouse_mt_symbols,
    toupper(mt_genes)
  )

  if (length(mt_genes) == 0) {
    stop(
      "未匹配到任何已确认的mm39线粒体基因。请检查对象基因名。"
    )
  }

  if (length(missing_mt_genes) > 0) {
    warning(
      "以下线粒体基因未出现在当前对象中：",
      paste(missing_mt_genes, collapse = ", ")
    )
  }

  seu$percent.mt <- Seurat::PercentageFeatureSet(
    object = seu,
    features = mt_genes,
    assay = assay
  )

  list(
    object = seu,
    mt_genes = mt_genes,
    missing_mt_genes = missing_mt_genes
  )
}

classify_species <- function(
    counts,
    dominant_fraction = 0.80,
    min_species_umi = 20
) {
  mouse_idx <- is_mouse_gene(rownames(counts))
  goat_idx <- is_goat_gene(rownames(counts))

  if (!any(mouse_idx)) {
    stop("未识别到mm39/mm10前缀的小鼠基因。")
  }
  if (!any(goat_idx)) {
    stop("未识别到chx1前缀的山羊基因。")
  }

  mouse_umi <- Matrix::colSums(counts[mouse_idx, , drop = FALSE])
  goat_umi <- Matrix::colSums(counts[goat_idx, , drop = FALSE])
  total_umi <- mouse_umi + goat_umi

  mouse_fraction <- ifelse(total_umi > 0, mouse_umi / total_umi, 0)
  goat_fraction <- ifelse(total_umi > 0, goat_umi / total_umi, 0)

  species_class <- dplyr::case_when(
    total_umi < min_species_umi ~ "low_species_umi",
    mouse_fraction >= dominant_fraction ~ "mouse",
    goat_fraction >= dominant_fraction ~ "goat",
    mouse_umi >= min_species_umi & goat_umi >= min_species_umi ~
      "cross_species_doublet",
    TRUE ~ "ambiguous"
  )

  tibble::tibble(
    barcode = colnames(counts),
    mouse_umi = as.numeric(mouse_umi),
    goat_umi = as.numeric(goat_umi),
    species_umi = as.numeric(total_umi),
    mouse_fraction = as.numeric(mouse_fraction),
    goat_fraction = as.numeric(goat_fraction),
    species_class = species_class
  )
}

keep_mouse_genes <- function(counts) {
  mouse_counts <- counts[
    is_mouse_gene(rownames(counts)),
    ,
    drop = FALSE
  ]
  
  gene_names <- strip_mouse_prefix(
    rownames(mouse_counts)
  )
  
  # 与Seurat的feature命名规则保持一致：
  # Seurat会将下划线替换为连字符。
  gene_names <- gsub(
    "_",
    "-",
    gene_names,
    fixed = TRUE
  )
  
  rownames(mouse_counts) <- make.unique(
    gene_names
  )
  
  mouse_counts
}

#### 03.读取六个样本并完成物种判定 ####
sample_input_list <- list()
species_summary_list <- list()

for (i in seq_len(nrow(sample_info))) {
  sid <- sample_info$sample_id[i]
  sample_path <- sample_info$data_path[i]
  raw_dir <- file.path(sample_path, "raw_matrix")
  filter_dir <- file.path(sample_path, "filter_matrix")

  message("读取样本：", sid)

  raw_counts_all <- read_one_matrix(raw_dir)
  filtered_counts_all <- read_one_matrix(filter_dir)

  species_meta <- classify_species(filtered_counts_all)
  species_meta$sample_id <- sid

  keep_cells <- species_meta$barcode[
    species_meta$species_class == "mouse"
  ]

  filtered_counts_mouse <- keep_mouse_genes(
    filtered_counts_all[, keep_cells, drop = FALSE]
  )
  raw_counts_mouse <- keep_mouse_genes(raw_counts_all)

  common_genes <- intersect(
    rownames(raw_counts_mouse),
    rownames(filtered_counts_mouse)
  )

  raw_counts_mouse <- raw_counts_mouse[
    common_genes,
    ,
    drop = FALSE
  ]
  filtered_counts_mouse <- filtered_counts_mouse[
    common_genes,
    ,
    drop = FALSE
  ]

  sample_input_list[[sid]] <- list(
    raw_counts = raw_counts_mouse,
    filtered_counts = filtered_counts_mouse,
    condition = sample_info$condition[i],
    replicate = sample_info$replicate[i]
  )

  species_summary_list[[sid]] <- species_meta |>
    dplyr::count(
      sample_id,
      species_class,
      name = "n_cells"
    )

}

species_summary <- dplyr::bind_rows(species_summary_list)
write.csv(
  species_summary,
  file.path(result_dir, "01_species_summary.csv"),
  row.names = FALSE
)
#### 04.建立未过滤Seurat对象并检查线粒体基因 ####
raw_seurat_list <- list()
mt_check_list <- list()

for (sid in names(sample_input_list)) {
  x <- sample_input_list[[sid]]

  seu <- Seurat::CreateSeuratObject(
    counts = x$filtered_counts,
    project = "T2",
    min.cells = 3,
    min.features = 0
  )

  seu$sample_id <- sid
  seu$condition <- x$condition
  seu$replicate <- x$replicate

  mt_result <- calculate_percent_mt(
    seu = seu,
    assay = "RNA"
  )

  seu <- mt_result$object
  mt_genes <- mt_result$mt_genes
  missing_mt_genes <- mt_result$missing_mt_genes

  mt_check_list[[sid]] <- data.frame(
    sample_id = sid,
    n_expected_mt_genes = length(mouse_mt_symbols),
    n_detected_mt_genes = length(mt_genes),
    detected_mt_genes = paste(
      sort(toupper(mt_genes)),
      collapse = ";"
    ),
    missing_mt_genes = if (
      length(missing_mt_genes) == 0
    ) "" else paste(
      sort(missing_mt_genes),
      collapse = ";"
    ),
    mt_median = median(seu$percent.mt, na.rm = TRUE),
    mt_q95 = as.numeric(
      stats::quantile(
        seu$percent.mt,
        0.95,
        na.rm = TRUE
      )
    ),
    mt_max = max(seu$percent.mt, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  raw_seurat_list[[sid]] <- seu
}

mt_check_table <- dplyr::bind_rows(mt_check_list)
write.csv(
  mt_check_table,
  file.path(result_dir, "01_mt_gene_check.csv"),
  row.names = FALSE
)

if (any(mt_check_table$n_detected_mt_genes != length(mouse_mt_symbols))) {
  warning(
    "至少一个样本未检测到完整的13个mm39线粒体蛋白编码基因；",
    "请检查01_mt_gene_check.csv。"
  )
}

#### 05.输出QC前分布图和分位数 ####
plot_qc_stage <- function(object_list, stage_name) {
  metadata <- dplyr::bind_rows(
    lapply(names(object_list), function(sid) {
      object_list[[sid]]@meta.data |>
        tibble::rownames_to_column("cell_id")
    })
  )

  p_violin <- metadata |>
    tidyr::pivot_longer(
      cols = c(nFeature_RNA, nCount_RNA, percent.mt),
      names_to = "metric",
      values_to = "value"
    ) |>
    ggplot2::ggplot(
      ggplot2::aes(x = sample_id, y = value, fill = condition)
    ) +
    ggplot2::geom_violin(scale = "width", trim = TRUE) +
    ggplot2::geom_boxplot(
      width = 0.12,
      outlier.shape = NA,
      fill = "white"
    ) +
    ggplot2::facet_wrap(
      ~metric,
      scales = "free_y",
      nrow = 1
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = NULL, y = NULL, fill = "Group")

  save_png(
    p_violin,
    file.path(
      diagnostic_plot_dir,
      paste0(stage_name, "_QC_violin.png")
    ),
    width = 12,
    height = 4.5
  )

  p_count_feature <- ggplot2::ggplot(
    metadata,
    ggplot2::aes(
      x = nCount_RNA,
      y = nFeature_RNA,
      color = sample_id
    )
  ) +
    ggplot2::geom_point(size = 0.25, alpha = 0.45) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "UMI counts per cell",
      y = "Detected genes per cell",
      color = "Sample"
    )

  save_png(
    p_count_feature,
    file.path(
      diagnostic_plot_dir,
      paste0(stage_name, "_nCount_vs_nFeature.png")
    ),
    width = 7,
    height = 6
  )

  p_count_mt <- ggplot2::ggplot(
    metadata,
    ggplot2::aes(
      x = nCount_RNA,
      y = percent.mt,
      color = sample_id
    )
  ) +
    ggplot2::geom_point(size = 0.25, alpha = 0.45) +
    ggplot2::scale_x_log10() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "UMI counts per cell",
      y = "Mitochondrial reads (%)",
      color = "Sample"
    )

  save_png(
    p_count_mt,
    file.path(
      diagnostic_plot_dir,
      paste0(stage_name, "_nCount_vs_percent_mt.png")
    ),
    width = 7,
    height = 6
  )

  metadata
}

qc_before_meta <- plot_qc_stage(
  raw_seurat_list,
  "01_before_QC"
)

#### 06.设置QC阈值 ####
# 以下阈值根据六个样本的QC前小提琴图确定。

qc_thresholds <- tibble::tribble(
  ~sample_id, ~min_features, ~max_features, ~min_counts, ~max_counts, ~max_mt,
  "M-1",      1000,           7500,          1000,        80000,       5,
  "M-2",      1000,           7500,          1000,        80000,       2.5,
  "M-3",      1000,           7500,          1000,        80000,       2.5,
  "X-1",      1000,           7500,          1000,        80000,       5,
  "X-2",      1000,           7500,          1000,        80000,       2.5,
  "X-3",      1000,           7500,          1000,        80000,       2.5
)

#### 07.应用QC阈值并检查QC后分布 ####
qc_object_list <- list()
qc_summary_list <- list()

for (sid in names(raw_seurat_list)) {
  seu <- raw_seurat_list[[sid]]
  cutoff <- qc_thresholds[
    qc_thresholds$sample_id == sid,
    ,
    drop = FALSE
  ]

  if (nrow(cutoff) != 1) {
    stop(sid, "在QC阈值表中不是唯一一行。")
  }

  n_before <- ncol(seu)

  keep_cells <- rownames(seu@meta.data)[
    seu$nFeature_RNA >= cutoff$min_features &
      seu$nFeature_RNA <= cutoff$max_features &
      seu$nCount_RNA >= cutoff$min_counts &
      seu$nCount_RNA <= cutoff$max_counts &
      seu$percent.mt <= cutoff$max_mt
  ]

  seu <- subset(seu, cells = keep_cells)
  qc_object_list[[sid]] <- seu

  qc_summary_list[[sid]] <- data.frame(
    sample_id = sid,
    n_before_qc = n_before,
    n_after_qc = ncol(seu),
    retention_rate = ncol(seu) / n_before,
    fail_min_features = sum(
      raw_seurat_list[[sid]]$nFeature_RNA < cutoff$min_features
    ),
    fail_max_features = sum(
      raw_seurat_list[[sid]]$nFeature_RNA > cutoff$max_features
    ),
    fail_min_counts = sum(
      raw_seurat_list[[sid]]$nCount_RNA < cutoff$min_counts
    ),
    fail_max_counts = sum(
      raw_seurat_list[[sid]]$nCount_RNA > cutoff$max_counts
    ),
    fail_max_mt = sum(
      raw_seurat_list[[sid]]$percent.mt > cutoff$max_mt
    ),
    stringsAsFactors = FALSE
  )
}

write.csv(
  dplyr::bind_rows(qc_summary_list),
  file.path(result_dir, "01_qc_summary.csv"),
  row.names = FALSE
)

qc_after_meta <- plot_qc_stage(
  qc_object_list,
  "02_after_QC"
)

#### 08.SoupX粗聚类参数与正式运行函数 ####
# SoupX所需聚类仅用于环境RNA污染估计，不代表后续整合分析中的最终聚类。
#
# 参数选择依据：
# 1）六个样本的PCA拐点图显示，PC20之后曲线整体趋于平缓，
#    因此六个样本统一使用前20个PC；
# 2）比较resolution = 0.1–0.8后：
#    - resolution = 0.1时，部分样本的主要连续结构划分不足；
#    - resolution = 0.2已能分开主要连续结构和独立细胞群；
#    - resolution >= 0.3后主要增加局部细分和小cluster；
#    因此六个样本统一采用resolution = 0.2。
#
# 下方“探索性参数比较代码”完整保留，但用if (FALSE)注释停用。
# 正式运行时只执行最终参数和正式粗聚类函数。

#### 08.1.SoupX最终参数 ####
soupx_dims_use <- c(
  "M-1" = 20,
  "M-2" = 20,
  "M-3" = 20,
  "X-1" = 20,
  "X-2" = 20,
  "X-3" = 20
)

soupx_resolution_use <- c(
  "M-1" = 0.2,
  "M-2" = 0.2,
  "M-3" = 0.2,
  "X-1" = 0.2,
  "X-2" = 0.2,
  "X-3" = 0.2
)

if (
  !setequal(
    names(soupx_dims_use),
    names(qc_object_list)
  )
) {
  stop(
    "soupx_dims_use中的样本名称与qc_object_list不一致。"
  )
}

if (
  !setequal(
    names(soupx_resolution_use),
    names(qc_object_list)
  )
) {
  stop(
    "soupx_resolution_use中的样本名称与qc_object_list不一致。"
  )
}

#### 08.2.SoupX正式粗聚类函数 ####
prepare_soupx_pca <- function(
    seu,
    npcs_use = 20
) {
  x <- Seurat::NormalizeData(
    seu,
    verbose = FALSE
  )

  x <- Seurat::FindVariableFeatures(
    x,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )

  variable_features <- Seurat::VariableFeatures(x)

  x <- Seurat::ScaleData(
    x,
    features = variable_features,
    verbose = FALSE
  )

  x <- Seurat::RunPCA(
    x,
    features = variable_features,
    npcs = npcs_use,
    verbose = FALSE
  )

  x
}

make_soupx_clusters <- function(
    seu,
    dims_use,
    resolution_use
) {
  if (
    length(dims_use) != 1 ||
      is.na(dims_use) ||
      dims_use < 2
  ) {
    stop(
      "dims_use必须是大于等于2的单个数值。"
    )
  }

  if (
    length(resolution_use) != 1 ||
      is.na(resolution_use) ||
      resolution_use <= 0
  ) {
    stop(
      "resolution_use必须是大于0的单个数值。"
    )
  }

  x <- prepare_soupx_pca(
    seu = seu,
    npcs_use = as.integer(dims_use)
  )

  dims_vec <- seq_len(
    as.integer(dims_use)
  )

  x <- Seurat::FindNeighbors(
    x,
    reduction = "pca",
    dims = dims_vec,
    verbose = FALSE
  )

  x <- Seurat::FindClusters(
    x,
    resolution = resolution_use,
    algorithm = 1,
    random.seed = 123,
    verbose = FALSE
  )

  clusters <- as.character(
    Seurat::Idents(x)
  )
  names(clusters) <- colnames(x)

  if (
    length(clusters) != ncol(seu) ||
      any(is.na(clusters))
  ) {
    stop(
      "SoupX粗聚类标签与输入细胞不一致。"
    )
  }

  clusters
}

#### 08.3.SoupX探索性参数比较代码：保留但不执行 ####
# 该部分用于记录dims = 20和resolution = 0.2的选择过程。
# 如需重新进行参数探索，将if (FALSE)改为if (TRUE)后单独运行本节。
# if (FALSE) {
# 
#   resolution_candidates <- seq(
#     0.1,
#     0.8,
#     by = 0.1
#   )
# 
#   for (sid in names(qc_object_list)) {
#     dims_use <- soupx_dims_use[[sid]]
# 
#     x <- prepare_soupx_pca(
#       seu = qc_object_list[[sid]],
#       npcs_use = 50
#     )
# 
#     p_elbow <- Seurat::ElbowPlot(
#       x,
#       ndims = 50
#     ) +
#       ggplot2::ggtitle(
#         paste0(
#           sid,
#           "：SoupX粗聚类PCA维度判断"
#         )
#       ) +
#       ggplot2::theme_bw()
# 
#     save_png(
#       p_elbow,
#       file.path(
#         diagnostic_plot_dir,
#         paste0(
#           "03_SoupX_PCA_elbow_",
#           sid,
#           ".png"
#         )
#       ),
#       width = 7,
#       height = 5
#     )
# 
#     dims_vec <- seq_len(
#       as.integer(dims_use)
#     )
# 
#     x <- Seurat::FindNeighbors(
#       x,
#       reduction = "pca",
#       dims = dims_vec,
#       verbose = FALSE
#     )
# 
#     plot_list <- list()
# 
#     for (res in resolution_candidates) {
#       res_label <- format(
#         res,
#         trim = TRUE,
#         scientific = FALSE
#       )
# 
#       x <- Seurat::FindClusters(
#         x,
#         resolution = res,
#         algorithm = 1,
#         random.seed = 123,
#         verbose = FALSE
#       )
# 
#       reduction_name <- paste0(
#         "umap_res_",
#         gsub("\\.", "_", res_label)
#       )
# 
#       x <- Seurat::RunUMAP(
#         x,
#         reduction = "pca",
#         dims = dims_vec,
#         n.neighbors = 30,
#         min.dist = 0.3,
#         reduction.name = reduction_name,
#         reduction.key = paste0(
#           "UMAP",
#           gsub("\\.", "", res_label),
#           "_"
#         ),
#         verbose = FALSE
#       )
# 
#       plot_list[[res_label]] <- Seurat::DimPlot(
#         x,
#         reduction = reduction_name,
#         group.by = "seurat_clusters",
#         label = TRUE,
#         repel = TRUE,
#         raster = FALSE
#       ) +
#         ggplot2::ggtitle(
#           paste0(
#             "resolution = ",
#             res_label
#           )
#         ) +
#         ggplot2::theme_void()
#     }
# 
#     p_resolution <- patchwork::wrap_plots(
#       plot_list,
#       ncol = 4
#     ) +
#       patchwork::plot_annotation(
#         title = paste0(
#           sid,
#           "：SoupX粗聚类resolution比较（dims 1:",
#           dims_use,
#           "）"
#         )
#       )
# 
#     save_png(
#       p_resolution,
#       file.path(
#         diagnostic_plot_dir,
#         paste0(
#           "04_SoupX_resolution_panel_",
#           sid,
#           ".png"
#         )
#       ),
#       width = 14,
#       height = 7
#     )
#   }
# }

#### 09.SoupX污染率估计与审核设置 ####
# 不再生成或读取审核CSV。
#
# decision可选：
# "auto"   ：接受autoEstCont自动估计值；
# "manual" ：使用下面manual_rho中的人工污染率；
# "skip"   ：跳过SoupX校正。
#
# 第一次得到05_SoupX_autoEstCont_*.png和控制台auto_rho后，
# 直接在下面的命名向量中修改decision和manual_rho。
#
# 当前默认全部使用auto；如果某个样本自动估计失败或明显异常，
# 再把该样本改为manual或skip。

soupx_decision <- c(
  "M-1" = "auto",
  "M-2" = "auto",
  "M-3" = "auto",
  "X-1" = "auto",
  "X-2" = "auto",
  "X-3" = "auto"
)

soupx_manual_rho <- c(
  "M-1" = NA_real_,
  "M-2" = NA_real_,
  "M-3" = NA_real_,
  "X-1" = NA_real_,
  "X-2" = NA_real_,
  "X-3" = NA_real_
)

allowed_soupx_decisions <- c(
  "auto",
  "manual",
  "skip"
)

if (
  any(!soupx_decision %in% allowed_soupx_decisions)
) {
  stop(
    "soupx_decision只能填写auto、manual或skip。"
  )
}

manual_samples <- names(soupx_decision)[
  soupx_decision == "manual"
]

if (
  length(manual_samples) > 0 &&
    any(is.na(soupx_manual_rho[manual_samples]))
) {
  stop(
    "decision为manual的样本必须在soupx_manual_rho中填写污染率。"
  )
}

estimate_soupx <- function(sid) {
  input <- sample_input_list[[sid]]
  seu_qc <- qc_object_list[[sid]]

  qc_cells <- colnames(seu_qc)

  toc <- input$filtered_counts[
    ,
    qc_cells,
    drop = FALSE
  ]

  tod <- input$raw_counts

  common_genes <- intersect(
    rownames(tod),
    rownames(toc)
  )

  tod <- tod[
    common_genes,
    ,
    drop = FALSE
  ]

  toc <- toc[
    common_genes,
    ,
    drop = FALSE
  ]

  sc <- SoupX::SoupChannel(
    tod = tod,
    toc = toc,
    calcSoupProfile = TRUE
  )

  clusters <- make_soupx_clusters(
    seu = seu_qc,
    dims_use = soupx_dims_use[[sid]],
    resolution_use = soupx_resolution_use[[sid]]
  )

  cluster_size <- table(clusters)

  message(
    sid,
    "：SoupX粗聚类数量 = ",
    length(cluster_size),
    "；最小cluster细胞数 = ",
    min(cluster_size),
    "；最大cluster细胞数 = ",
    max(cluster_size)
  )

  if (length(cluster_size) < 2) {
    stop(sid, "：SoupX粗聚类只有一个cluster，无法支持autoEstCont。")
  }

  if (min(cluster_size) < 20) {
    warning(sid, "：存在少于20个细胞的SoupX粗聚类，请结合autoEstCont诊断图审核。")
  }

  sc <- SoupX::setClusters(
    sc,
    clusters
  )

  plot_file <- file.path(
    diagnostic_plot_dir,
    paste0(
      "05_SoupX_autoEstCont_",
      sid,
      ".png"
    )
  )

  grDevices::png(
    filename = plot_file,
    width = 1800,
    height = 1400,
    res = 220,
    bg = "white"
  )

  sc <- tryCatch(
    SoupX::autoEstCont(
      sc,
      doPlot = TRUE,
      forceAccept = FALSE
    ),
    finally = {
      grDevices::dev.off()
    }
  )

  rho_values <- unique(
    as.numeric(sc$metaData$rho)
  )

  rho_values <- rho_values[
    is.finite(rho_values)
  ]

  auto_rho <- if (
    length(rho_values) == 0
  ) {
    NA_real_
  } else {
    rho_values[1]
  }

  message(
    sid,
    "：SoupX auto_rho = ",
    ifelse(
      is.na(auto_rho),
      "NA",
      format(
        auto_rho,
        digits = 4
      )
    )
  )

  list(
    sc = sc,
    auto_rho = auto_rho
  )
}

#### 10.应用SoupX校正 ####
soupx_object_list <- list()
soupx_summary_list <- list()

for (sid in names(qc_object_list)) {
  decision <- soupx_decision[[sid]]
  estimate <- estimate_soupx(sid)

  sc <- estimate$sc
  auto_rho <- estimate$auto_rho
  rho_used <- auto_rho

  if (
    decision == "auto" &&
      is.na(auto_rho)
  ) {
    stop(
      sid,
      "：autoEstCont没有得到有效污染率。",
      "请把该样本的soupx_decision改为manual或skip。"
    )
  }

  if (decision == "manual") {
    rho_used <- soupx_manual_rho[[sid]]

    sc <- SoupX::setContaminationFraction(
      sc,
      contFrac = rho_used,
      forceAccept = FALSE
    )
  }

  if (decision == "skip") {
    corrected_counts <- get_counts(
      qc_object_list[[sid]],
      assay = "RNA"
    )

    rho_used <- NA_real_
  } else {
    corrected_counts <- SoupX::adjustCounts(
      sc,
      method = "subtraction",
      roundToInt = TRUE
    )
  }

  seu <- qc_object_list[[sid]]

  #### 将SoupX校正矩阵与Seurat对象严格对齐 ####
  target_genes <- rownames(seu)
  target_cells <- colnames(seu)

  if (is.null(rownames(corrected_counts))) {
    stop(
      sid,
      "：SoupX校正矩阵没有基因行名。"
    )
  }

  if (is.null(colnames(corrected_counts))) {
    stop(
      sid,
      "：SoupX校正矩阵没有细胞列名。"
    )
  }

  missing_cells <- setdiff(
    target_cells,
    colnames(corrected_counts)
  )

  if (length(missing_cells) > 0) {
    stop(
      sid,
      "：SoupX校正矩阵缺少",
      length(missing_cells),
      "个目标细胞。"
    )
  }

  missing_genes <- setdiff(
    target_genes,
    rownames(corrected_counts)
  )

  if (length(missing_genes) > 0) {
    stop(
      sid,
      "：SoupX校正矩阵仍缺少以下Seurat基因：",
      paste(missing_genes, collapse = ", "),
      "。请检查基因名称统一过程。"
    )
  }

  corrected_counts <- corrected_counts[
    target_genes,
    target_cells,
    drop = FALSE
  ]

  corrected_counts <- methods::as(
    corrected_counts,
    "dgCMatrix"
  )

  stopifnot(
    identical(
      rownames(corrected_counts),
      target_genes
    ),
    identical(
      colnames(corrected_counts),
      target_cells
    )
  )

  seu[["RNA"]] <- SeuratObject::CreateAssayObject(
    counts = corrected_counts
  )

  # 替换RNA assay后，重新计算SoupX校正后的QC指标。
  seu$nCount_RNA <- Matrix::colSums(
    corrected_counts
  )

  seu$nFeature_RNA <- Matrix::colSums(
    corrected_counts > 0
  )

  mt_result_after_soupx <- calculate_percent_mt(
    seu = seu,
    assay = "RNA"
  )

  seu <- mt_result_after_soupx$object
  soupx_object_list[[sid]] <- seu

  umi_before <- sum(
    get_counts(
      qc_object_list[[sid]],
      assay = "RNA"
    )
  )

  umi_after <- sum(corrected_counts)

  soupx_summary_list[[sid]] <- data.frame(
    sample_id = sid,
    dims_use = soupx_dims_use[[sid]],
    resolution_use = soupx_resolution_use[[sid]],
    decision = decision,
    auto_rho = auto_rho,
    rho_used = rho_used,
    umi_before = umi_before,
    umi_after = umi_after,
    removed_fraction = 1 - umi_after / umi_before,
    stringsAsFactors = FALSE
  )
}

write.csv(
  dplyr::bind_rows(soupx_summary_list),
  file.path(
    result_dir,
    "01_soupx_summary.csv"
  ),
  row.names = FALSE
)

#### 11.scDblFinder按官方自动流程识别双细胞 ####
# 每个独立捕获样本分别运行。
# clusters = TRUE时由scDblFinder内部快速聚类。
# 不人为指定Seurat dims、resolution、dbr或score cutoff。
# 最终singlet/doublet分类由scDblFinder自动确定。

singlet_list <- list()
doublet_summary_list <- list()

for (sid in names(soupx_object_list)) {
  message("scDblFinder：", sid)

  seu <- soupx_object_list[[sid]]
  counts <- get_counts(seu, assay = "RNA")

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts)
  )

  set.seed(123)
  sce <- scDblFinder::scDblFinder(
    sce,
    clusters = TRUE,
    verbose = TRUE
  )

  seu$scDblFinder.score <- as.numeric(
    SummarizedExperiment::colData(sce)$scDblFinder.score
  )
  seu$scDblFinder.class <- as.character(
    SummarizedExperiment::colData(sce)$scDblFinder.class
  )

  doublet_metadata <- seu@meta.data |>
    tibble::rownames_to_column("cell_id")

  p_score <- ggplot2::ggplot(
    doublet_metadata,
    ggplot2::aes(
      x = scDblFinder.score,
      fill = scDblFinder.class
    )
  ) +
    ggplot2::geom_histogram(
      bins = 60,
      alpha = 0.75,
      position = "identity"
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = sid,
      x = "scDblFinder score",
      y = "Cell count",
      fill = "Class"
    )

  save_png(
    p_score,
    file.path(
      diagnostic_plot_dir,
      paste0("06_scDblFinder_score_", sid, ".png")
    ),
    width = 7,
    height = 5
  )

  doublet_summary_list[[sid]] <- data.frame(
    sample_id = sid,
    n_input = ncol(seu),
    n_singlet = sum(
      seu$scDblFinder.class == "singlet"
    ),
    n_doublet = sum(
      seu$scDblFinder.class == "doublet"
    ),
    doublet_rate = mean(
      seu$scDblFinder.class == "doublet"
    ),
    stringsAsFactors = FALSE
  )

  singlet_list[[sid]] <- subset(
    seu,
    subset = scDblFinder.class == "singlet"
  )
}

write.csv(
  dplyr::bind_rows(doublet_summary_list),
  file.path(result_dir, "01_scdblfinder_summary.csv"),
  row.names = FALSE
)

#### 12.最终singlet质控检查与保存 ####
final_meta <- plot_qc_stage(
  singlet_list,
  "07_final_singlet"
)

saveRDS(
  singlet_list,
  file.path(rds_dir, "01_T2_singlet_list.rds")
)

message(
  "预处理完成：",
  file.path(rds_dir, "01_T2_singlet_list.rds")
)
