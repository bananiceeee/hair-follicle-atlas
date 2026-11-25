#==================================================
# GSE182474
# Step01: read 10x matrix and cell batch metadata
#==================================================

source("script/00_setup_GSE182474.R")

library(Seurat)
library(Matrix)
library(data.table)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)

#========================
# 1. 文件路径
#========================
mtx_file <- "data/GSE182474_matrix.mtx.gz"
barcode_file <- "data/GSE182474_barcodes.tsv.gz"
feature_file <- "data/GSE182474_features.tsv.gz"
batch_file <- "data/GSE182474_cell_batch.tsv.gz"

needed_files <- c(mtx_file, barcode_file, feature_file, batch_file)

if (!all(file.exists(needed_files))) {
  print(data.frame(file = needed_files, exists = file.exists(needed_files)))
  stop("数据文件不完整，请检查 data 目录。")
}

#========================
# 2. 检查 features 和 barcodes
#========================
features_dt <- data.table::fread(feature_file, header = FALSE)
barcodes_dt <- data.table::fread(barcode_file, header = FALSE)

message("features.tsv.gz 维度:")
print(dim(features_dt))
message("features 前几行:")
print(head(features_dt))

message("barcodes 数量:")
print(nrow(barcodes_dt))
message("barcodes 前几行:")
print(head(barcodes_dt))

write.csv(
  as.data.frame(head(features_dt, 50)),
  file = "results/qc/01_features_head.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(head(barcodes_dt, 50)),
  file = "results/qc/01_barcodes_head.csv",
  row.names = FALSE
)

#========================
# 3. 读取 10x matrix
# feature.column = 2 通常是 gene symbol
# 如果后续基因名异常，再改为 1
#========================
counts <- ReadMtx(
  mtx = mtx_file,
  cells = barcode_file,
  features = feature_file,
  feature.column = 2,
  unique.features = TRUE
)

message("counts matrix dim genes × cells:")
print(dim(counts))

#========================
# 4. 判断是否为 raw UMI count
#========================
test_values <- counts@x[1:min(10000, length(counts@x))]
is_integer_like <- all(abs(test_values - round(test_values)) < 1e-6)

message("是否近似整数 raw UMI counts: ", is_integer_like)

if (!is_integer_like) {
  warning("矩阵看起来不像 raw UMI counts，请检查 GEO 文件。")
}

#========================
# 5. 创建 Seurat 对象
#========================
seu <- CreateSeuratObject(
  counts = counts,
  project = "GSE182474_skin",
  min.cells = 0,
  min.features = 0
)

seu$source <- "GEO_GSE182474"
seu$data_type <- "raw_UMI_count"
seu$barcode <- colnames(seu)

#========================
# 6. 读取 cell_batch.tsv.gz
# 文件有表头：Cell / batch
#========================
batch_dt <- data.table::fread(
  batch_file,
  header = TRUE
)

message("cell_batch 维度:")
print(dim(batch_dt))

message("cell_batch 前几行:")
print(head(batch_dt))

write.csv(
  as.data.frame(head(batch_dt, 50)),
  file = "results/qc/01_cell_batch_head.csv",
  row.names = FALSE
)

# 检查列名
print(colnames(batch_dt))

if (!all(c("Cell", "batch") %in% colnames(batch_dt))) {
  stop("cell_batch.tsv.gz 中没有检测到 Cell 和 batch 两列，请检查文件列名。")
}

batch_df <- data.frame(
  barcode_raw = as.character(batch_dt$Cell),
  batch = as.character(batch_dt$batch),
  stringsAsFactors = FALSE
)

# 优先按完整 barcode 匹配
batch_map <- setNames(batch_df$batch, batch_df$barcode_raw)
batch_vec <- batch_map[colnames(seu)]

# 如果完整 barcode 匹配不充分，尝试去掉 -1 后匹配
if (sum(!is.na(batch_vec)) < ncol(seu)) {
  batch_df$barcode_clean <- sub("-1$", "", batch_df$barcode_raw)
  seu_barcode_clean <- sub("-1$", "", colnames(seu))
  
  batch_map_clean <- setNames(batch_df$batch, batch_df$barcode_clean)
  batch_vec_clean <- batch_map_clean[seu_barcode_clean]
  
  # 如果 clean 匹配更多，则使用 clean 匹配结果
  if (sum(!is.na(batch_vec_clean)) > sum(!is.na(batch_vec))) {
    batch_vec <- batch_vec_clean
  }
}

# 如果仍然完全匹配不上，但行数相同，则按顺序写入
if (sum(!is.na(batch_vec)) == 0 && nrow(batch_df) == ncol(seu)) {
  warning("cell_batch barcode 无法匹配，改为按顺序写入 batch。")
  batch_vec <- batch_df$batch
}

# 检查匹配结果
batch_match_summary <- data.frame(
  n_cells_in_seurat = ncol(seu),
  n_rows_in_batch_file = nrow(batch_df),
  n_matched = sum(!is.na(batch_vec)),
  n_unmatched = sum(is.na(batch_vec)),
  stringsAsFactors = FALSE
)

print(batch_match_summary)

write.csv(
  batch_match_summary,
  file = "results/qc/01_GSE182474_batch_match_summary.csv",
  row.names = FALSE
)

if (any(is.na(batch_vec))) {
  warning("仍有细胞没有匹配到 batch 信息。请检查 barcode 是否一致。")
}

# 关键：去掉 names 后再写入 Seurat metadata
seu$batch <- unname(batch_vec)
seu$sample_id <- unname(batch_vec)

#========================
# 6.1 只保留 cell_batch.tsv.gz 中记录的细胞
#========================
seu$in_cell_batch <- !is.na(seu$batch)

cell_batch_filter_summary <- data.frame(
  n_before_filter_by_cell_batch = ncol(seu),
  n_in_cell_batch = sum(seu$in_cell_batch),
  n_removed_not_in_cell_batch = sum(!seu$in_cell_batch),
  stringsAsFactors = FALSE
)

print(cell_batch_filter_summary)

write.csv(
  cell_batch_filter_summary,
  file = "results/qc/01_GSE182474_filter_by_cell_batch_summary.csv",
  row.names = FALSE
)

seu <- subset(seu, subset = in_cell_batch)
seu$in_cell_batch <- NULL

# subset 后强制检查
message("subset 后细胞数: ", ncol(seu))
print(table(seu$batch, useNA = "ifany"))

if (any(is.na(seu$batch))) {
  stop("subset 后仍存在 batch 为 NA 的细胞，请检查 cell_batch 匹配。")
}

if (ncol(seu) != 13051) {
  warning("subset 后细胞数不是 13051，请检查。当前细胞数: ", ncol(seu))
}

#========================
# 7. 保存读取结果
#========================
read_summary <- data.frame(
  n_genes = nrow(seu),
  n_cells = ncol(seu),
  is_integer_like = is_integer_like,
  n_batch = length(unique(seu$batch)),
  batch_names = paste(unique(seu$batch), collapse = ";"),
  stringsAsFactors = FALSE
)

print(read_summary)

write.csv(
  read_summary,
  file = "results/qc/01_GSE182474_read_summary.csv",
  row.names = FALSE
)

batch_count <- as.data.frame(table(seu$batch))
colnames(batch_count) <- c("batch", "n_cells")

print(batch_count)

write.csv(
  batch_count,
  file = "results/qc/01_GSE182474_batch_cell_counts.csv",
  row.names = FALSE
)

saveRDS(
  seu,
  file = "rds/01_GSE182474_raw_seurat.rds"
)

message("Step01 完成：rds/01_GSE182474_raw_seurat.rds")
