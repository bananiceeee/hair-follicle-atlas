source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
# 01具有batch的数据就是作者对细胞进行过滤好的数据，所以不必进行细胞过滤

# 1. 读取 Step01 得到的 13,051 cells 对象
# 2. 计算 nFeature_RNA / nCount_RNA / percent.mt
# 3. 画 QC 图，记录 QC flags
# 4. 不再额外 subset 过滤
# 5. LogNormalize / HVG / Scale / PCA
# 6. 根据原文先用 dims = 1:10
# 7. 原文用 t-SNE，这里 tSNE + UMAP 都输出
# 8. 扫描 resolution，自动选最接近 13 clusters 的结果
# 9. 保存 clustered RDS

#==================================================
# GSE182474
# Step02: QC检查、标准化、PCA、聚类、tSNE/UMAP
#==================================================

source("script/00_setup_GSE182474.R")

library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)

#========================
# 1. 读取 Step01 对象
#========================
seu <- readRDS("rds/01_GSE182474_raw_seurat.rds")

DefaultAssay(seu) <- "RNA"

message("Step01 对象细胞数: ", ncol(seu))
message("Step01 对象基因数: ", nrow(seu))
print(table(seu$batch))

#========================
# 2. 计算 QC 指标
#========================
counts_mat <- seu[["RNA"]]$counts

seu$nCount_RNA <- as.numeric(Matrix::colSums(counts_mat))
seu$nFeature_RNA <- as.numeric(Matrix::colSums(counts_mat > 0))

# 山羊线粒体基因
goat_mt_gene_symbols <- c(
  "ATP6", "ATP8",
  "COX1", "COX2", "COX3",
  "CYTB",
  "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"
)

all_genes <- rownames(seu)

mt_genes <- all_genes[
  grepl("^MT[-_]", all_genes, ignore.case = TRUE) |
    toupper(all_genes) %in% goat_mt_gene_symbols |
    toupper(sub("^MT[-_]", "", all_genes)) %in% goat_mt_gene_symbols |
    toupper(sub("^mt[-_]", "", all_genes)) %in% goat_mt_gene_symbols
]

mt_genes <- unique(mt_genes)

message("检测到线粒体基因数量: ", length(mt_genes))
print(mt_genes)
# 并没有检测到线粒体，这个逆天数据

write.csv(
  data.frame(mt_gene = mt_genes),
  file = "results/qc/02_GSE182474_detected_mt_genes.csv",
  row.names = FALSE
)

if (length(mt_genes) > 0) {
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, features = mt_genes)
} else {
  warning("未检测到线粒体基因，percent.mt 设置为 0。")
  seu$percent.mt <- 0
}

qc_meta <- seu@meta.data
qc_meta$cell_id <- rownames(qc_meta)

write.csv(
  qc_meta,
  file = "results/qc/02_GSE182474_qc_meta_before_filter.csv",
  row.names = FALSE
)

#========================
# 3. QC 指标统计
#========================
qc_summary_total <- qc_meta %>%
  summarise(
    n_cells = n(),
    nFeature_min = min(nFeature_RNA),
    nFeature_q05 = quantile(nFeature_RNA, 0.05),
    nFeature_median = median(nFeature_RNA),
    nFeature_q95 = quantile(nFeature_RNA, 0.95),
    nFeature_max = max(nFeature_RNA),
    nCount_min = min(nCount_RNA),
    nCount_q05 = quantile(nCount_RNA, 0.05),
    nCount_median = median(nCount_RNA),
    nCount_q95 = quantile(nCount_RNA, 0.95),
    nCount_max = max(nCount_RNA),
    mt_min = min(percent.mt),
    mt_q05 = quantile(percent.mt, 0.05),
    mt_median = median(percent.mt),
    mt_q95 = quantile(percent.mt, 0.95),
    mt_max = max(percent.mt)
  )

print(qc_summary_total)

write.csv(
  qc_summary_total,
  file = "results/qc/02_GSE182474_qc_metric_quantiles_total.csv",
  row.names = FALSE
)

qc_summary_by_batch <- qc_meta %>%
  group_by(batch) %>%
  summarise(
    n_cells = n(),
    nFeature_median = median(nFeature_RNA),
    nFeature_q05 = quantile(nFeature_RNA, 0.05),
    nFeature_q95 = quantile(nFeature_RNA, 0.95),
    nCount_median = median(nCount_RNA),
    nCount_q05 = quantile(nCount_RNA, 0.05),
    nCount_q95 = quantile(nCount_RNA, 0.95),
    mt_median = median(percent.mt),
    mt_q95 = quantile(percent.mt, 0.95),
    mt_max = max(percent.mt),
    .groups = "drop"
  )

print(qc_summary_by_batch)

write.csv(
  qc_summary_by_batch,
  file = "results/qc/02_GSE182474_qc_metric_quantiles_by_batch.csv",
  row.names = FALSE
)

#========================
# 4. 记录原文 QC flags，但不再额外过滤
# 原文过滤条件：nFeature_RNA >= 500, percent.mt <= 10
# 但 Step01 已根据 cell_batch 保留作者下游分析细胞，所以此处只记录
#========================
qc_meta <- qc_meta %>%
  mutate(
    pass_min_features = nFeature_RNA >= 500,
    pass_mt = percent.mt <= 10,
    qc_pass_paper_rule = pass_min_features & pass_mt
  )

qc_flag_summary <- qc_meta %>%
  group_by(batch) %>%
  summarise(
    n_cells = n(),
    n_pass_paper_rule = sum(qc_pass_paper_rule),
    n_fail_paper_rule = sum(!qc_pass_paper_rule),
    fail_min_features = sum(!pass_min_features),
    fail_mt = sum(!pass_mt),
    .groups = "drop"
  )

print(qc_flag_summary)

write.csv(
  qc_flag_summary,
  file = "results/qc/02_GSE182474_qc_flag_summary_by_batch.csv",
  row.names = FALSE
)

qc_flag_summary_total <- qc_meta %>%
  summarise(
    n_cells = n(),
    n_pass_paper_rule = sum(qc_pass_paper_rule),
    n_fail_paper_rule = sum(!qc_pass_paper_rule),
    fail_min_features = sum(!pass_min_features),
    fail_mt = sum(!pass_mt)
  )

print(qc_flag_summary_total)

write.csv(
  qc_flag_summary_total,
  file = "results/qc/02_GSE182474_qc_flag_summary_total.csv",
  row.names = FALSE
)

rownames(qc_meta) <- qc_meta$cell_id
qc_meta <- qc_meta[colnames(seu), , drop = FALSE]

seu$pass_min_features <- qc_meta$pass_min_features
seu$pass_mt <- qc_meta$pass_mt
seu$qc_pass_paper_rule <- qc_meta$qc_pass_paper_rule

write.csv(
  qc_meta,
  file = "results/qc/02_GSE182474_qc_meta_with_flags.csv",
  row.names = FALSE
)

saveRDS(
  seu,
  file = "rds/02_GSE182474_seurat_with_qc_flags.rds"
)

#========================
# 5. QC 图
#========================
p_qc <- VlnPlot(
  seu,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "batch",
  pt.size = 0.02,
  ncol = 3
)

paper_ggsave(
  filename = "plots/qc/02_GSE182474_QC_violin.png",
  plot = p_qc,
  width = 12,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

p1 <- ggplot(qc_meta, aes(x = nCount_RNA, y = nFeature_RNA, color = batch)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  theme_bw() +
  ggtitle("GSE182474: nCount_RNA vs nFeature_RNA")

p2 <- ggplot(qc_meta, aes(x = nCount_RNA, y = percent.mt, color = batch)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_x_log10() +
  theme_bw() +
  ggtitle("GSE182474: nCount_RNA vs percent.mt")

p3 <- ggplot(qc_meta, aes(x = nFeature_RNA, fill = batch)) +
  geom_histogram(bins = 80, alpha = 0.6, position = "identity") +
  theme_bw() +
  ggtitle("GSE182474: nFeature_RNA distribution")

paper_ggsave(
  filename = "plots/qc/02_GSE182474_QC_scatter_hist.png",
  plot = p1 / p2 / p3,
  width = 8,
  height = 12,
  dpi = 300,
  bg = "white"
)

#========================
# 6. 标准 Seurat 流程
#========================
DefaultAssay(seu) <- "RNA"

seu <- NormalizeData(
  seu,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

seu <- FindVariableFeatures(
  seu,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = TRUE
)

seu <- ScaleData(
  seu,
  features = rownames(seu),
  verbose = TRUE
)

seu <- RunPCA(
  seu,
  features = VariableFeatures(seu),
  npcs = 50,
  verbose = TRUE
)

png("plots/umap/02_GSE182474_ElbowPlot.png", width = 1800, height = 1200, res = 200)
print(ElbowPlot(seu, ndims = 50))
dev.off()

saveRDS(
  seu,
  file = "rds/02_GSE182474_seurat_after_pca.rds"
)

#========================
# 7. 降维参数
# 原文使用前 10 PCs 做 clustering 和 t-SNE
#========================
use_dims <- 1:10

#========================
# 8. 可选 Harmony
# 如果 harmony 已安装，则按 batch 去批次；否则直接用 PCA
#========================
if (requireNamespace("harmony", quietly = TRUE) && length(unique(seu$batch)) > 1) {
  
  message("检测到 harmony，运行 Harmony 去批次。")
  
  seu <- harmony::RunHarmony(
    object = seu,
    group.by.vars = "batch",
    reduction.use = "pca",
    dims.use = use_dims,
    verbose = TRUE
  )
  
  reduction_used <- "harmony"
  
} else {
  
  message("未使用 Harmony，使用 PCA reduction。")
  reduction_used <- "pca"
}

#========================
# 9. 构建邻居图
#========================
seu <- FindNeighbors(
  seu,
  reduction = reduction_used,
  dims = use_dims,
  verbose = TRUE
)

#========================
# 10. 扫描 resolution，选择最接近原文 13 clusters 的结果
#========================
resolution_list <- seq(0.2, 1.2, by = 0.1)

cluster_scan <- list()

for (res in resolution_list) {
  
  seu <- FindClusters(
    seu,
    resolution = res,
    verbose = FALSE
  )
  
  cluster_col <- paste0("RNA_snn_res.", res)
  
  if (!cluster_col %in% colnames(seu@meta.data)) {
    cluster_col <- grep(
      paste0("snn_res\\.", res, "$"),
      colnames(seu@meta.data),
      value = TRUE
    )[1]
  }
  
  n_cluster <- length(unique(seu@meta.data[[cluster_col]]))
  
  cluster_scan[[as.character(res)]] <- data.frame(
    resolution = res,
    cluster_col = cluster_col,
    n_clusters = n_cluster,
    distance_to_13 = abs(n_cluster - 13),
    stringsAsFactors = FALSE
  )
}

cluster_scan_df <- bind_rows(cluster_scan) %>%
  arrange(distance_to_13, resolution)

print(cluster_scan_df)

write.csv(
  cluster_scan_df,
  file = "results/umap/02_GSE182474_resolution_scan.csv",
  row.names = FALSE
)

selected_resolution <- cluster_scan_df$resolution[1]
selected_cluster_col <- cluster_scan_df$cluster_col[1]

message("选择 resolution: ", selected_resolution)
message("对应 cluster 列: ", selected_cluster_col)

seu$seurat_clusters <- as.factor(unname(seu@meta.data[[selected_cluster_col]]))
Idents(seu) <- seu$seurat_clusters

#========================
# 11. tSNE 和 UMAP
# 原文展示 t-SNE，这里同时保存 t-SNE 和 UMAP
#========================
seu <- RunTSNE(
  seu,
  reduction = reduction_used,
  dims = use_dims,
  verbose = TRUE
)

seu <- RunUMAP(
  seu,
  reduction = reduction_used,
  dims = use_dims,
  verbose = TRUE
)

analysis_params <- data.frame(
  n_cells = ncol(seu),
  n_features = nrow(seu),
  reduction_used = reduction_used,
  dims_used = paste0(min(use_dims), ":", max(use_dims)),
  selected_resolution = selected_resolution,
  n_clusters = length(unique(seu$seurat_clusters)),
  stringsAsFactors = FALSE
)

print(analysis_params)

write.csv(
  analysis_params,
  file = "results/umap/02_GSE182474_analysis_params.csv",
  row.names = FALSE
)

#========================
# 12. 输出图
#========================
p_tsne_cluster <- DimPlot(
  seu,
  reduction = "tsne",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 t-SNE by cluster") +
  theme_bw()

p_tsne_batch <- DimPlot(
  seu,
  reduction = "tsne",
  group.by = "batch"
) +
  ggtitle("GSE182474 t-SNE by batch") +
  theme_bw()

p_umap_cluster <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 UMAP by cluster") +
  theme_bw()

p_umap_batch <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "batch"
) +
  ggtitle("GSE182474 UMAP by batch") +
  theme_bw()

paper_ggsave(
  "plots/umap/02_GSE182474_tSNE_by_cluster.png",
  p_tsne_cluster,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

paper_ggsave(
  "plots/umap/02_GSE182474_tSNE_by_batch.png",
  p_tsne_batch,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

paper_ggsave(
  "plots/umap/02_GSE182474_UMAP_by_cluster.png",
  p_umap_cluster,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

paper_ggsave(
  "plots/umap/02_GSE182474_UMAP_by_batch.png",
  p_umap_batch,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

#========================
# 13. 输出统计表
#========================
meta_out <- seu@meta.data
meta_out$cell_id <- rownames(meta_out)

write.csv(
  meta_out,
  file = "results/umap/02_GSE182474_meta_after_cluster.csv",
  row.names = FALSE
)

cluster_summary <- meta_out %>%
  count(seurat_clusters, name = "n_cells") %>%
  mutate(
    fraction = round(n_cells / sum(n_cells) * 100, 2)
  ) %>%
  arrange(as.numeric(as.character(seurat_clusters)))

print(cluster_summary)

write.csv(
  cluster_summary,
  file = "results/umap/02_GSE182474_cluster_cell_counts.csv",
  row.names = FALSE
)

cluster_batch_summary <- meta_out %>%
  count(seurat_clusters, batch, name = "n_cells") %>%
  group_by(seurat_clusters) %>%
  mutate(
    fraction_in_cluster = round(n_cells / sum(n_cells) * 100, 2)
  ) %>%
  ungroup()

write.csv(
  cluster_batch_summary,
  file = "results/umap/02_GSE182474_cluster_batch_counts.csv",
  row.names = FALSE
)

saveRDS(
  seu,
  file = "rds/02_GSE182474_seurat_clustered.rds"
)

message("Step02 完成：rds/02_GSE182474_seurat_clustered.rds")




