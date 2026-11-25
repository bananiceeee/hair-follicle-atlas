#### T2小鼠单细胞分析：SCT-RPCA整合、参数判断与聚类 ####

# source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

#### 02.读取预处理对象并检查 ####
# 输入对象来自01脚本：
# 1）仅保留小鼠基因；
# 2）已完成SoupX校正；
# 3）已重新计算nCount_RNA、nFeature_RNA和percent.mt；
# 4）已去除scDblFinder判定的doublet。
#
# 若01脚本重新运行过，必须删除旧的02缓存并重新整合。

singlet_list <- readRDS(
  file.path(rds_dir, "01_T2_singlet_list.rds")
)

expected_samples <- c(
  "M-1", "M-2", "M-3",
  "X-1", "X-2", "X-3"
)

if (!setequal(names(singlet_list), expected_samples)) {
  stop(
    "01_T2_singlet_list.rds中的样本名称不完整或与预期不一致。"
  )
}

for (sid in names(singlet_list)) {
  x <- singlet_list[[sid]]

  if (any(grepl("^chx1[-_]", rownames(x), ignore.case = TRUE))) {
    stop(
      sid,
      "：对象中仍存在山羊chx1前缀基因。"
    )
  }

  required_meta <- c(
    "sample_id",
    "condition",
    "replicate",
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "scDblFinder.class"
  )

  missing_meta <- setdiff(
    required_meta,
    colnames(x@meta.data)
  )

  if (length(missing_meta) > 0) {
    stop(
      sid,
      "：缺少metadata列：",
      paste(missing_meta, collapse = ", ")
    )
  }

  if (any(x$scDblFinder.class != "singlet")) {
    stop(
      sid,
      "：输入对象中仍存在非singlet细胞。"
    )
  }

  if (ncol(x) == 0) {
    stop(
      sid,
      "：没有可用于整合的细胞。"
    )
  }
}

#### 03.清理旧的02缓存 ####
# 若01脚本有任何改动，旧的SCT或整合缓存不能继续复用。
# 正式重跑前，将下面开关设为TRUE并运行一次；
# 删除完成后可改回FALSE，避免每次都重复删除。

remove_old_02_cache <- FALSE

cache_files <- c(
  file.path(rds_dir, "02a_T2_SCT_list.rds"),
  file.path(rds_dir, "02b_T2_integrated_precluster.rds"),
  file.path(rds_dir, "02_T2_integrated.rds")
)

if (isTRUE(remove_old_02_cache)) {
  existing_cache <- cache_files[file.exists(cache_files)]

  if (length(existing_cache) > 0) {
    file.remove(existing_cache)
    message(
      "已删除旧的02缓存：",
      paste(basename(existing_cache), collapse = ", ")
    )
  } else {
    message("未检测到需要删除的旧02缓存。")
  }
}

#### 04.RPCA整合参数 ####
# anchor_dims_max需根据六个样本的PCA拐点图确定。
# 第一次运行时保持NA，脚本会生成08_RPCA_PCA_elbow_*.png并停止。
# 查看结果后，直接在脚本中填写整数，例如20或30。

anchor_dims_max <- 20

#### 05.SCTransform并运行各样本PCA ####
# percent.mt已经在01脚本中完成QC并在SoupX后重新计算。
# 此处不默认回归percent.mt，避免把潜在真实生物学状态一并移除。

sct_rds <- file.path(
  rds_dir,
  "02a_T2_SCT_list.rds"
)

if (!file.exists(sct_rds)) {
  sct_list <- lapply(
    names(singlet_list),
    function(sid) {
      message("SCTransform：", sid)

      x <- singlet_list[[sid]]
      x$sample_id <- sid

      x <- Seurat::SCTransform(
        x,
        assay = "RNA",
        new.assay.name = "SCT",
        vst.flavor = "v2",
        verbose = FALSE
      )

      x <- Seurat::RunPCA(
        x,
        assay = "SCT",
        npcs = 50,
        verbose = FALSE
      )

      p <- Seurat::ElbowPlot(
        x,
        ndims = 50
      ) +
        ggplot2::ggtitle(
          paste0(
            sid,
            "：RPCA整合前PCA维度判断"
          )
        ) +
        ggplot2::theme_bw()

      save_png(
        p,
        file.path(
          diagnostic_plot_dir,
          paste0(
            "08_RPCA_PCA_elbow_",
            sid,
            ".png"
          )
        ),
        width = 7,
        height = 5
      )

      x
    }
  )

  names(sct_list) <- names(singlet_list)

  saveRDS(
    sct_list,
    sct_rds
  )
} else {
  sct_list <- readRDS(
    sct_rds
  )
}

if (is.na(anchor_dims_max)) {
  stop(
    "已生成六个样本的PCA诊断图。",
    "请查看08_RPCA_PCA_elbow_*.png，",
    "然后直接在脚本中填写anchor_dims_max并重新运行。"
  )
}

if (
  length(anchor_dims_max) != 1 ||
    anchor_dims_max < 2 ||
    anchor_dims_max > 50
) {
  stop(
    "anchor_dims_max必须是2到50之间的单个整数。"
  )
}

anchor_dims <- seq_len(
  as.integer(anchor_dims_max)
)

#### 06.SCT-RPCA整合 ####
future::plan(future::sequential)

options(
  future.globals.maxSize = 12 * 1024^3
)

integrated_precluster_rds <- file.path(
  rds_dir,
  "02b_T2_integrated_precluster.rds"
)

if (!file.exists(integrated_precluster_rds)) {
  integration_features <- Seurat::SelectIntegrationFeatures(
    object.list = sct_list,
    nfeatures = 3000
  )

  sct_list <- Seurat::PrepSCTIntegration(
    object.list = sct_list,
    anchor.features = integration_features,
    verbose = FALSE
  )

  sct_list <- lapply(
    sct_list,
    function(x) {
      Seurat::RunPCA(
        x,
        assay = "SCT",
        features = integration_features,
        npcs = max(
          50,
          max(anchor_dims)
        ),
        verbose = FALSE
      )
    }
  )

  anchors <- Seurat::FindIntegrationAnchors(
    object.list = sct_list,
    normalization.method = "SCT",
    anchor.features = integration_features,
    reduction = "rpca",
    dims = anchor_dims,
    verbose = FALSE
  )

  seu <- Seurat::IntegrateData(
    anchorset = anchors,
    normalization.method = "SCT",
    dims = anchor_dims,
    verbose = FALSE
  )

  Seurat::DefaultAssay(seu) <- "integrated"

  seu <- Seurat::RunPCA(
    seu,
    assay = "integrated",
    npcs = 50,
    verbose = FALSE
  )

  saveRDS(
    seu,
    integrated_precluster_rds
  )
} else {
  seu <- readRDS(
    integrated_precluster_rds
  )
}

#### 07.整合后聚类与UMAP参数 ####
# cluster_dims_max需根据09_integrated_PCA_elbow.png判断。
# cluster_resolution需根据10_resolution_panel.png判断。
#
# UMAP参数只影响可视化布局，不决定邻居图或聚类本身。
# 当前先固定常用值，如后续需要再直接在脚本中调整。

cluster_dims_max <- 20
cluster_resolution <- 0.4

umap_n_neighbors <- 30
umap_min_dist <- 0.3

#### 08.输出整合后PCA诊断 ####
p_integrated_elbow <- Seurat::ElbowPlot(
  seu,
  ndims = 50
) +
  ggplot2::ggtitle(
    "T2整合对象PCA维度判断"
  ) +
  ggplot2::theme_bw()

save_png(
  p_integrated_elbow,
  file.path(
    diagnostic_plot_dir,
    "09_integrated_PCA_elbow.png"
  ),
  width = 7,
  height = 5
)

if (is.na(cluster_dims_max)) {
  stop(
    "已生成09_integrated_PCA_elbow.png。",
    "请直接在脚本中填写cluster_dims_max后重新运行。"
  )
}

if (
  length(cluster_dims_max) != 1 ||
    cluster_dims_max < 2 ||
    cluster_dims_max > 50
) {
  stop(
    "cluster_dims_max必须是2到50之间的单个整数。"
  )
}

if (
  length(umap_n_neighbors) != 1 ||
    is.na(umap_n_neighbors) ||
    umap_n_neighbors < 2
) {
  stop(
    "umap_n_neighbors必须是大于等于2的单个整数。"
  )
}

if (
  length(umap_min_dist) != 1 ||
    is.na(umap_min_dist) ||
    umap_min_dist < 0 ||
    umap_min_dist > 1
) {
  stop(
    "umap_min_dist必须是0到1之间的单个数值。"
  )
}

dims_vec <- seq_len(
  as.integer(cluster_dims_max)
)

seu <- Seurat::FindNeighbors(
  seu,
  reduction = "pca",
  dims = dims_vec,
  verbose = FALSE
)

#### 09.探索性resolution比较：保留但仅在需要时运行 ####
# 第一次判断resolution时，将run_resolution_exploration设为TRUE。
# 参数确定后改回FALSE，探索代码继续保留作为选择依据。

run_resolution_exploration <- F

resolution_candidates <- seq(
  0.1,
  1.2,
  by = 0.1
)

if (
  isTRUE(run_resolution_exploration) ||
    is.na(cluster_resolution)
) {
  plot_list <- list()

  for (res in resolution_candidates) {
    res_label <- format(
      res,
      trim = TRUE,
      scientific = FALSE
    )

    seu <- Seurat::FindClusters(
      seu,
      resolution = res,
      algorithm = 1,
      random.seed = 123,
      verbose = FALSE
    )

    reduction_name <- paste0(
      "umap_res_",
      gsub("\\.", "_", res_label)
    )

    seu <- Seurat::RunUMAP(
      seu,
      reduction = "pca",
      dims = dims_vec,
      n.neighbors = as.integer(
        umap_n_neighbors
      ),
      min.dist = umap_min_dist,
      reduction.name = reduction_name,
      reduction.key = paste0(
        "UMAP",
        gsub("\\.", "", res_label),
        "_"
      ),
      seed.use = 123,
      verbose = FALSE
    )

    plot_list[[res_label]] <- Seurat::DimPlot(
      seu,
      reduction = reduction_name,
      group.by = "seurat_clusters",
      label = TRUE,
      repel = TRUE,
      raster = FALSE
    ) +
      ggplot2::ggtitle(
        paste0(
          "resolution = ",
          res_label
        )
      ) +
      ggplot2::theme_void()
  }

  p_resolution <- patchwork::wrap_plots(
    plot_list,
    ncol = 4
  ) +
    patchwork::plot_annotation(
      title = paste0(
        "T2多resolution比较（dims 1:",
        cluster_dims_max,
        "）"
      )
    )

  save_png(
    p_resolution,
    file.path(
      diagnostic_plot_dir,
      "10_resolution_panel.png"
    ),
    width = 15,
    height = 10
  )

  stop(
    "已生成10_resolution_panel.png。",
    "请根据主要谱系分离、碎片群和相邻resolution稳定性，",
    "直接在脚本中填写cluster_resolution，",
    "并将run_resolution_exploration改为FALSE后重新运行。"
  )
}

#### 10.运行最终聚类和UMAP ####
if (
  length(cluster_resolution) != 1 ||
    is.na(cluster_resolution) ||
    cluster_resolution <= 0
) {
  stop(
    "cluster_resolution必须是大于0的单个数值。"
  )
}

seu <- Seurat::FindClusters(
  seu,
  resolution = cluster_resolution,
  algorithm = 1,
  random.seed = 123,
  verbose = FALSE
)

seu <- Seurat::RunUMAP(
  seu,
  reduction = "pca",
  dims = dims_vec,
  n.neighbors = as.integer(
    umap_n_neighbors
  ),
  min.dist = umap_min_dist,
  reduction.name = "umap",
  reduction.key = "UMAP_",
  seed.use = 123,
  verbose = FALSE
)

#### 11.输出整合检查结果 ####
write.csv(
  as.data.frame.matrix(
    table(
      seu$seurat_clusters,
      seu$sample_id
    )
  ),
  file.path(
    result_dir,
    "02_cluster_by_sample.csv"
  )
)

write.csv(
  as.data.frame.matrix(
    table(
      seu$seurat_clusters,
      seu$condition
    )
  ),
  file.path(
    result_dir,
    "02_cluster_by_condition.csv"
  )
)

#### 12.保存最终整合对象 ####
# integrated assay用于降维、邻居图和聚类。
# 后续marker和差异表达分析不能直接使用integrated assay，
# 应在对应脚本中明确切换到RNA或SCT assay。

saveRDS(
  seu,
  file.path(
    rds_dir,
    "02_T2_integrated.rds"
  )
)

message(
  "整合与聚类完成：",
  file.path(
    rds_dir,
    "02_T2_integrated.rds"
  )
)
