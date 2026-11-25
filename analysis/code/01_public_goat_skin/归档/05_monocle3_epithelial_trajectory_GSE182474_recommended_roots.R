#### GSE182474山羊皮肤上皮谱系Monocle3拟时序分析 ####

#### 01.全局参数 ####
set.seed(37)
random_seed <- 37

project_dir <- "D:/Desktop/water/01.data/public/SingleCell_Skin"
rds_dir <- file.path(project_dir, "rds")
trajectory_dir <- file.path(project_dir, "results", "monocle3_epithelial")

dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(trajectory_dir, recursive = TRUE, showWarnings = FALSE)

input_rds <- file.path(
  rds_dir,
  "04_GSE182474_custom_annotated_final.rds"
)

epithelial_subtypes <- c(
  "Basal keratinocytes",
  "ORS / HFSC-like keratinocytes",
  "KRT79+ epithelial cells",
  "TAC/Matrix-like keratinocytes",
  "IRS cells",
  "CX cells",
  "Suprabasal keratinocytes",
  "Terminal differentiated keratinocytes"
)

epithelial_subset_confirmed <- TRUE

monocle_num_dim <- 50
use_batch_alignment <- TRUE

# 初次完整上皮Monocle3分析后，只保留这些partition中的细胞。
# 当前诊断结果显示partition 3、4为少量孤立细胞，因此保留1和2。
retained_initial_partitions <- c("1", "2")

# 正式轨迹参数。
learn_graph_close_loop <- FALSE
learn_graph_minimal_branch_len <- 20
learn_graph_prune_graph <- TRUE

# 用于候选根节点筛选的早期上皮细胞类型。
root_celltypes <- c(
  "Basal keratinocytes",
  "ORS / HFSC-like keratinocytes"
)

# 推荐根节点：
# partition 1：Y_14，偏ORS/HFSC-like早期状态；
# partition 2：Y_43，偏Basal早期状态；
# partition 3：Y_64，偏ORS/HFSC-like早期状态；
# partition 4：Y_86，仅作为技术性根节点，不作生物学解释。
recommended_root_pr_nodes <- c(
  "Y_14",
  "Y_43",
  "Y_64",
  "Y_86"
)

# 第一次运行保持FALSE，先检查候选根节点定位图。
# 确认后只需改为TRUE；如位置不合理，再修改confirmed_root_pr_nodes。
trajectory_and_root_confirmed <- T
confirmed_root_pr_nodes <- recommended_root_pr_nodes

# partition 1、2、3用于正式生物学解释；
# partition 4仅用于保证全部细胞获得有限pseudotime。
biological_partitions <- c("1", "2", "3")
technical_partitions <- c("4")

graph_test_cores <- max(
  1,
  parallel::detectCores() - 2
)

graph_test_q_cutoff <- 0.05
graph_test_morans_I_cutoff <- 0.10
run_gene_module_analysis <- TRUE
gene_module_resolution <- 1e-3

#### 02.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(monocle3)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(igraph)
})

#### 03.定义辅助函数 ####
get_counts <- function(object, assay = "RNA") {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    SeuratObject::LayerData(
      object,
      assay = assay,
      layer = "counts"
    )
  } else {
    Seurat::GetAssayData(
      object,
      assay = assay,
      slot = "counts"
    )
  }
}

save_csv <- function(x, file) {
  write.csv(
    x,
    file = file,
    row.names = FALSE,
    na = ""
  )
}

build_root_node_table <- function(cds, root_cells) {
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex

  closest_vertex <- as.matrix(
    closest_vertex[
      colnames(cds),
      ,
      drop = FALSE
    ]
  )

  if (ncol(closest_vertex) < 1) {
    stop(
      "Monocle3对象中未找到细胞到principal graph节点的映射。"
    )
  }

  graph_vertex_names <- igraph::V(
    monocle3::principal_graph(cds)[["UMAP"]]
  )$name

  closest_index <- as.integer(
    closest_vertex[, 1]
  )

  if (
    any(is.na(closest_index)) ||
    any(closest_index < 1) ||
    any(closest_index > length(graph_vertex_names))
  ) {
    stop(
      "principal graph节点索引异常，无法生成根节点候选表。"
    )
  }

  cell_to_node <- data.frame(
    cell_id = colnames(cds),
    principal_node =
      graph_vertex_names[closest_index],
    monocle_partition = as.character(
      monocle3::partitions(
        cds,
        reduction_method = "UMAP"
      )
    ),
    final_celltype_label = as.character(
      SummarizedExperiment::colData(cds)$final_celltype_label
    ),
    batch = as.character(
      SummarizedExperiment::colData(cds)$batch
    ),
    stringsAsFactors = FALSE
  )

  root_node_table <- cell_to_node |>
    dplyr::filter(
      cell_id %in% root_cells
    ) |>
    dplyr::count(
      monocle_partition,
      final_celltype_label,
      principal_node,
      name = "n_root_cells"
    ) |>
    dplyr::group_by(
      monocle_partition,
      final_celltype_label
    ) |>
    dplyr::mutate(
      fraction_within_root_celltype =
        round(
          n_root_cells / sum(n_root_cells) * 100,
          2
        )
    ) |>
    dplyr::ungroup() |>
    dplyr::arrange(
      monocle_partition,
      final_celltype_label,
      dplyr::desc(n_root_cells)
    )

  list(
    cell_to_node = cell_to_node,
    root_node_table = root_node_table
  )
}

get_principal_node_coordinates <- function(cds) {
  dp_mst <- cds@principal_graph_aux[["UMAP"]]$dp_mst

  if (is.null(dp_mst)) {
    stop("Monocle3对象中未找到principal graph节点坐标。")
  }

  node_matrix <- t(as.matrix(dp_mst))

  if (ncol(node_matrix) < 2) {
    stop("principal graph节点坐标少于2维。")
  }

  data.frame(
    principal_node = rownames(node_matrix),
    UMAP_1 = node_matrix[, 1],
    UMAP_2 = node_matrix[, 2],
    stringsAsFactors = FALSE
  )
}

#### 04.读取最终注释Seurat对象 ####
if (!file.exists(input_rds)) {
  stop(
    "未找到最终注释RDS：",
    input_rds
  )
}

seu <- readRDS(input_rds)
DefaultAssay(seu) <- "RNA"

required_meta <- c(
  "batch",
  "celltype_major_final",
  "celltype_sub_final",
  "final_celltype_label"
)

missing_meta <- setdiff(
  required_meta,
  colnames(seu@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Seurat对象缺少metadata列：",
    paste(
      missing_meta,
      collapse = ", "
    )
  )
}

#### 05.提取已确认的上皮谱系细胞 ####
available_subtypes <- sort(
  unique(
    as.character(
      seu$final_celltype_label
    )
  )
)

missing_requested_subtypes <- setdiff(
  epithelial_subtypes,
  available_subtypes
)

if (length(missing_requested_subtypes) > 0) {
  warning(
    "以下拟纳入亚群在对象中不存在：",
    paste(
      missing_requested_subtypes,
      collapse = ", "
    )
  )
}

epithelial_subtypes_use <- intersect(
  epithelial_subtypes,
  available_subtypes
)

if (length(epithelial_subtypes_use) < 2) {
  stop(
    "实际可用的上皮亚群少于2类，无法进行拟时序分析。"
  )
}

epi_cells <- colnames(seu)[
  as.character(
    seu$final_celltype_label
  ) %in% epithelial_subtypes_use
]

if (length(epi_cells) < 100) {
  warning(
    "纳入上皮细胞少于100个，轨迹稳定性可能不足。"
  )
}

epi_seu <- subset(
  seu,
  cells = epi_cells
)

Idents(epi_seu) <-
  epi_seu$final_celltype_label

epi_cell_summary <- epi_seu@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(
    batch,
    final_celltype_label,
    name = "n_cells"
  ) |>
  dplyr::group_by(batch) |>
  dplyr::mutate(
    fraction_in_batch =
      round(
        n_cells / sum(n_cells) * 100,
        2
      )
  ) |>
  dplyr::ungroup()

epi_total_summary <- epi_seu@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(
    final_celltype_label,
    name = "n_cells"
  ) |>
  dplyr::mutate(
    fraction_total =
      round(
        n_cells / sum(n_cells) * 100,
        2
      )
  ) |>
  dplyr::arrange(
    dplyr::desc(n_cells)
  )

save_csv(
  epi_cell_summary,
  file.path(
    trajectory_dir,
    "01_epithelial_cells_by_batch_and_subtype.csv"
  )
)

save_csv(
  epi_total_summary,
  file.path(
    trajectory_dir,
    "02_epithelial_cells_by_subtype.csv"
  )
)

save_csv(
  data.frame(
    requested_subtype = epithelial_subtypes,
    present =
      epithelial_subtypes %in% available_subtypes,
    stringsAsFactors = FALSE
  ),
  file.path(
    trajectory_dir,
    "03_epithelial_subtype_selection_check.csv"
  )
)

saveRDS(
  epi_seu,
  file.path(
    rds_dir,
    "05_GSE182474_epithelial_subset.rds"
  )
)

#### 06.交互检查点一：确认上皮细胞集合 ####
if (!isTRUE(epithelial_subset_confirmed)) {
  stop(
    paste0(
      "已输出上皮细胞组成并保存",
      "05_GSE182474_epithelial_subset.rds。\n",
      "请检查results/monocle3_epithelial中的01—03号结果表。\n",
      "确认后将epithelial_subset_confirmed设为TRUE。"
    )
  )
}

#### 07.创建初次完整上皮Monocle3对象 ####
counts_mat_initial <- get_counts(epi_seu)

cell_metadata_initial <- epi_seu@meta.data[
  colnames(counts_mat_initial),
  ,
  drop = FALSE
]

gene_metadata_initial <- data.frame(
  gene_short_name = rownames(counts_mat_initial),
  row.names = rownames(counts_mat_initial),
  stringsAsFactors = FALSE
)

if (
  !identical(
    colnames(counts_mat_initial),
    rownames(cell_metadata_initial)
  )
) {
  stop(
    "初次counts矩阵列名与cell metadata行名不一致。"
  )
}

cds_initial <- monocle3::new_cell_data_set(
  expression_data = counts_mat_initial,
  cell_metadata = cell_metadata_initial,
  gene_metadata = gene_metadata_initial
)

#### 08.初次完整上皮Monocle3预处理和批次校正 ####
set.seed(random_seed)

cds_initial <- monocle3::preprocess_cds(
  cds_initial,
  num_dim = monocle_num_dim,
  method = "PCA"
)

if (isTRUE(use_batch_alignment)) {
  if (
    length(
      unique(
        SummarizedExperiment::colData(cds_initial)$batch
      )
    ) < 2
  ) {
    stop(
      "初次上皮对象batch少于2个水平，无法执行align_cds。"
    )
  }

  cds_initial <- monocle3::align_cds(
    cds_initial,
    num_dim = monocle_num_dim,
    alignment_group = "batch"
  )
}

#### 09.初次完整上皮UMAP和partition识别 ####
set.seed(random_seed)

cds_initial <- monocle3::reduce_dimension(
  cds_initial,
  reduction_method = "UMAP",
  preprocess_method =
    if (isTRUE(use_batch_alignment)) {
      "Aligned"
    } else {
      "PCA"
    }
)

set.seed(random_seed)

cds_initial <- monocle3::cluster_cells(
  cds_initial,
  reduction_method = "UMAP"
)

initial_cluster_info <- data.frame(
  cell_id = colnames(cds_initial),
  initial_monocle_cluster = as.character(
    monocle3::clusters(
      cds_initial,
      reduction_method = "UMAP"
    )
  ),
  initial_monocle_partition = as.character(
    monocle3::partitions(
      cds_initial,
      reduction_method = "UMAP"
    )
  ),
  final_celltype_label = as.character(
    SummarizedExperiment::colData(cds_initial)$final_celltype_label
  ),
  batch = as.character(
    SummarizedExperiment::colData(cds_initial)$batch
  ),
  stringsAsFactors = FALSE
)

initial_partition_summary <- initial_cluster_info |>
  dplyr::count(
    initial_monocle_partition,
    final_celltype_label,
    name = "n_cells"
  ) |>
  dplyr::group_by(
    initial_monocle_partition
  ) |>
  dplyr::mutate(
    fraction_in_partition =
      round(
        n_cells / sum(n_cells) * 100,
        2
      )
  ) |>
  dplyr::ungroup()

save_csv(
  initial_cluster_info,
  file.path(
    trajectory_dir,
    "04_initial_monocle3_cluster_partition_metadata.csv"
  )
)

save_csv(
  initial_partition_summary,
  file.path(
    trajectory_dir,
    "05_initial_partition_celltype_summary.csv"
  )
)

saveRDS(
  cds_initial,
  file.path(
    rds_dir,
    "06_GSE182474_epithelial_initial_monocle3_before_filter.rds"
  )
)

#### 10.根据初次partition结果筛选正式保留细胞 ####
initial_partition <- initial_cluster_info$initial_monocle_partition
names(initial_partition) <- initial_cluster_info$cell_id

partition_filter_summary <- data.frame(
  initial_partition =
    names(table(initial_partition)),
  n_cells =
    as.integer(table(initial_partition)),
  retained =
    names(table(initial_partition)) %in%
      retained_initial_partitions,
  stringsAsFactors = FALSE
)

save_csv(
  partition_filter_summary,
  file.path(
    trajectory_dir,
    "06_initial_partition_filter_summary.csv"
  )
)

keep_cells <- names(initial_partition)[
  initial_partition %in%
    retained_initial_partitions
]

excluded_cells <- setdiff(
  names(initial_partition),
  keep_cells
)

if (length(keep_cells) == 0) {
  stop(
    "没有细胞属于retained_initial_partitions，请检查初次partition编号。"
  )
}

save_csv(
  data.frame(
    cell_id = names(initial_partition),
    initial_partition = initial_partition,
    retained =
      names(initial_partition) %in%
        keep_cells,
    stringsAsFactors = FALSE
  ),
  file.path(
    trajectory_dir,
    "07_initial_partition_cell_filter.csv"
  )
)

message(
  "初次Monocle3结果中保留partition ",
  paste(
    retained_initial_partitions,
    collapse = ", "
  ),
  "；保留细胞数：",
  length(keep_cells),
  "；排除细胞数：",
  length(excluded_cells)
)

#### 11.基于保留细胞重新创建正式Monocle3对象 ####
epi_seu_final <- subset(
  epi_seu,
  cells = keep_cells
)

epi_seu_final$initial_monocle_partition <-
  initial_partition[
    colnames(epi_seu_final)
  ]

saveRDS(
  epi_seu_final,
  file.path(
    rds_dir,
    "07_GSE182474_epithelial_filtered_seurat_subset.rds"
  )
)

counts_mat_final <- get_counts(
  epi_seu_final
)

cell_metadata_final <- epi_seu_final@meta.data[
  colnames(counts_mat_final),
  ,
  drop = FALSE
]

gene_metadata_final <- data.frame(
  gene_short_name =
    rownames(counts_mat_final),
  row.names =
    rownames(counts_mat_final),
  stringsAsFactors = FALSE
)

if (
  !identical(
    colnames(counts_mat_final),
    rownames(cell_metadata_final)
  )
) {
  stop(
    "正式子集counts矩阵列名与cell metadata行名不一致。"
  )
}

cds <- monocle3::new_cell_data_set(
  expression_data = counts_mat_final,
  cell_metadata = cell_metadata_final,
  gene_metadata = gene_metadata_final
)

#### 12.正式子集重新预处理和批次校正 ####
set.seed(random_seed)

cds <- monocle3::preprocess_cds(
  cds,
  num_dim = monocle_num_dim,
  method = "PCA"
)

if (isTRUE(use_batch_alignment)) {
  if (
    length(
      unique(
        SummarizedExperiment::colData(cds)$batch
      )
    ) < 2
  ) {
    stop(
      "正式子集中batch少于2个水平，无法执行align_cds。"
    )
  }

  cds <- monocle3::align_cds(
    cds,
    num_dim = monocle_num_dim,
    alignment_group = "batch"
  )
}

#### 13.正式子集重新计算UMAP、cluster和partition ####
set.seed(random_seed)

cds <- monocle3::reduce_dimension(
  cds,
  reduction_method = "UMAP",
  preprocess_method =
    if (isTRUE(use_batch_alignment)) {
      "Aligned"
    } else {
      "PCA"
    }
)

set.seed(random_seed)

cds <- monocle3::cluster_cells(
  cds,
  reduction_method = "UMAP"
)

final_cluster_info <- data.frame(
  cell_id = colnames(cds),
  final_monocle_cluster = as.character(
    monocle3::clusters(
      cds,
      reduction_method = "UMAP"
    )
  ),
  final_monocle_partition = as.character(
    monocle3::partitions(
      cds,
      reduction_method = "UMAP"
    )
  ),
  initial_monocle_partition = as.character(
    SummarizedExperiment::colData(cds)$initial_monocle_partition
  ),
  final_celltype_label = as.character(
    SummarizedExperiment::colData(cds)$final_celltype_label
  ),
  batch = as.character(
    SummarizedExperiment::colData(cds)$batch
  ),
  stringsAsFactors = FALSE
)

final_partition_summary <- final_cluster_info |>
  dplyr::count(
    final_monocle_partition,
    final_celltype_label,
    name = "n_cells"
  ) |>
  dplyr::group_by(
    final_monocle_partition
  ) |>
  dplyr::mutate(
    fraction_in_partition =
      round(
        n_cells / sum(n_cells) * 100,
        2
      )
  ) |>
  dplyr::ungroup()

save_csv(
  final_cluster_info,
  file.path(
    trajectory_dir,
    "08_final_monocle3_cluster_partition_metadata.csv"
  )
)

save_csv(
  final_partition_summary,
  file.path(
    trajectory_dir,
    "09_final_partition_celltype_summary.csv"
  )
)

saveRDS(
  cds,
  file.path(
    rds_dir,
    "08_GSE182474_epithelial_filtered_before_graph.rds"
  )
)

#### 14.在正式子集内学习轨迹 ####
set.seed(random_seed)

cds <- monocle3::learn_graph(
  cds,
  use_partition = TRUE,
  close_loop =
    learn_graph_close_loop,
  learn_graph_control = list(
    minimal_branch_len =
      learn_graph_minimal_branch_len,
    prune_graph =
      learn_graph_prune_graph
  )
)

saveRDS(
  cds,
  file.path(
    rds_dir,
    "09_GSE182474_epithelial_monocle3_graph_filtered.rds"
  )
)

#### 15.生成正式子集根节点候选表 ####
root_celltypes_use <- intersect(
  root_celltypes,
  unique(
    as.character(
      SummarizedExperiment::colData(cds)$final_celltype_label
    )
  )
)

root_cells <- colnames(cds)[
  as.character(
    SummarizedExperiment::colData(cds)$final_celltype_label
  ) %in% root_celltypes_use
]

save_csv(
  data.frame(
    requested_root_celltype =
      root_celltypes,
    present =
      root_celltypes %in%
        unique(
          as.character(
            SummarizedExperiment::colData(cds)$final_celltype_label
          )
        ),
    stringsAsFactors = FALSE
  ),
  file.path(
    trajectory_dir,
    "10_root_celltype_check_filtered.csv"
  )
)

if (length(root_cells) == 0) {
  stop(
    "候选根细胞类型没有匹配到任何细胞。"
  )
}

root_node_result <- build_root_node_table(
  cds,
  root_cells
)

save_csv(
  root_node_result$cell_to_node,
  file.path(
    trajectory_dir,
    "11_all_cells_principal_node_assignment_filtered.csv"
  )
)

save_csv(
  root_node_result$root_node_table,
  file.path(
    trajectory_dir,
    "12_root_principal_node_candidates_filtered.csv"
  )
)

principal_node_coordinates <- get_principal_node_coordinates(cds)

candidate_root_node_coordinates <- principal_node_coordinates |>
  dplyr::filter(
    principal_node %in% recommended_root_pr_nodes
  ) |>
  dplyr::left_join(
    root_node_result$cell_to_node |>
      dplyr::distinct(
        principal_node,
        monocle_partition
      ),
    by = "principal_node"
  )

missing_recommended_nodes <- setdiff(
  recommended_root_pr_nodes,
  candidate_root_node_coordinates$principal_node
)

if (length(missing_recommended_nodes) > 0) {
  warning(
    "以下推荐根节点在当前正式graph中不存在：",
    paste(missing_recommended_nodes, collapse = ", "),
    "。请根据新的候选表重新选择。"
  )
}

save_csv(
  principal_node_coordinates,
  file.path(
    trajectory_dir,
    "13_all_principal_node_coordinates.csv"
  )
)

save_csv(
  candidate_root_node_coordinates,
  file.path(
    trajectory_dir,
    "14_recommended_root_node_coordinates.csv"
  )
)

#### 16.交互检查点二：确认正式轨迹结构和根节点 ####
if (!isTRUE(trajectory_and_root_confirmed)) {
  stop(
    paste0(
      "已完成初次partition筛选、正式子集重建、重新UMAP、",
      "重新cluster/partition及learn_graph。\n",
      "正式graph对象已保存为：",
      "09_GSE182474_epithelial_monocle3_graph_filtered.rds。\n",
      "请运行修改后的06绘图脚本，并检查：\n",
      "1）正式子集UMAP；\n",
      "2）最终partition；\n",
      "3）轨迹主图；\n",
      "4）12_root_principal_node_candidates_filtered.csv；\n",
      "5）14_recommended_root_node_coordinates.csv及候选根节点定位图。\n",
      "当前已预填Y_14、Y_43、Y_64和Y_86。",
      "确认位置合理后，将trajectory_and_root_confirmed设为TRUE。"
    )
  )
}

#### 17.验证最终每个partition的根节点 ####
available_pr_nodes <- igraph::V(
  monocle3::principal_graph(cds)[["UMAP"]]
)$name

invalid_root_nodes <- setdiff(
  confirmed_root_pr_nodes,
  available_pr_nodes
)

final_partitions_present <- sort(
  unique(
    as.character(
      monocle3::partitions(
        cds,
        reduction_method = "UMAP"
      )
    )
  )
)

missing_biological_partitions <- setdiff(
  biological_partitions,
  final_partitions_present
)

if (length(missing_biological_partitions) > 0) {
  stop(
    "以下拟作生物学解释的partition不存在：",
    paste(missing_biological_partitions, collapse = ", ")
  )
}

if (
  length(confirmed_root_pr_nodes) !=
  length(final_partitions_present)
) {
  stop(
    "confirmed_root_pr_nodes必须包含",
    length(final_partitions_present),
    "个节点，即最终每个partition各一个。当前最终partition为：",
    paste(
      final_partitions_present,
      collapse = ", "
    )
  )
}

if (length(invalid_root_nodes) > 0) {
  stop(
    "以下根节点不存在：",
    paste(
      invalid_root_nodes,
      collapse = ", "
    )
  )
}

node_partition_map <-
  root_node_result$cell_to_node |>
  dplyr::filter(
    principal_node %in%
      confirmed_root_pr_nodes
  ) |>
  dplyr::distinct(
    principal_node,
    monocle_partition
  )

if (
  nrow(node_partition_map) !=
  length(confirmed_root_pr_nodes)
) {
  stop(
    "部分根节点无法映射到唯一partition，请重新检查候选节点。"
  )
}

root_partition_coverage <- sort(
  unique(
    node_partition_map$monocle_partition
  )
)

if (
  !identical(
    root_partition_coverage,
    final_partitions_present
  )
) {
  stop(
    "根节点没有完整覆盖最终partition。当前覆盖：",
    paste(
      root_partition_coverage,
      collapse = ", "
    ),
    "；应覆盖：",
    paste(
      final_partitions_present,
      collapse = ", "
    )
  )
}

save_csv(
  node_partition_map,
  file.path(
    trajectory_dir,
    "15_confirmed_root_nodes_by_partition.csv"
  )
)

#### 18.正式计算pseudotime ####
cds <- monocle3::order_cells(
  cds,
  reduction_method = "UMAP",
  root_pr_nodes =
    confirmed_root_pr_nodes
)

pt <- monocle3::pseudotime(cds)

if (!all(is.finite(pt))) {
  stop(
    "仍有细胞没有获得有限pseudotime；",
    "请检查是否为每个最终partition指定了有效根节点。"
  )
}

pseudotime_meta <- data.frame(
  cell_id = names(pt),
  pseudotime = as.numeric(pt),
  pseudotime_finite = is.finite(pt),
  monocle_partition = as.character(
    monocle3::partitions(
      cds,
      reduction_method = "UMAP"
    )
  ),
  biological_interpretation = as.character(
    monocle3::partitions(
      cds,
      reduction_method = "UMAP"
    )
  ) %in% biological_partitions,
  final_celltype_label = as.character(
    SummarizedExperiment::colData(cds)$final_celltype_label
  ),
  batch = as.character(
    SummarizedExperiment::colData(cds)$batch
  ),
  stringsAsFactors = FALSE
)

save_csv(
  pseudotime_meta,
  file.path(
    trajectory_dir,
    "16_epithelial_pseudotime_metadata_filtered.csv"
  )
)

#### 19.将正式Monocle3结果写回Seurat对象 ####
seu$monocle3_epithelial_pseudotime <-
  NA_real_

seu$monocle3_epithelial_partition <-
  NA_character_

seu$monocle3_epithelial_retained <-
  FALSE

matched_index <- match(
  names(pt),
  colnames(seu)
)

seu$monocle3_epithelial_pseudotime[
  matched_index
] <- as.numeric(pt)

seu$monocle3_epithelial_partition[
  matched_index
] <- as.character(
  monocle3::partitions(
    cds,
    reduction_method = "UMAP"
  )
)

seu$monocle3_epithelial_retained[
  matched_index
] <- TRUE

saveRDS(
  seu,
  file.path(
    rds_dir,
    "10_GSE182474_annotated_with_epithelial_pseudotime_filtered.rds"
  )
)

#### 20.整体principal graph动态基因 ####
trajectory_gene_test <- monocle3::graph_test(
  cds,
  neighbor_graph = "principal_graph",
  cores = graph_test_cores
)

trajectory_gene_test <- trajectory_gene_test |>
  tibble::rownames_to_column("gene_id") |>
  dplyr::mutate(
    gene = as.character(
      SummarizedExperiment::rowData(cds)[
        gene_id,
        "gene_short_name"
      ]
    )
  ) |>
  dplyr::arrange(
    q_value,
    dplyr::desc(morans_I)
  )

significant_trajectory_genes <- trajectory_gene_test |>
  dplyr::filter(
    !is.na(q_value),
    q_value < graph_test_q_cutoff,
    !is.na(morans_I),
    morans_I >= graph_test_morans_I_cutoff
  )

save_csv(
  trajectory_gene_test,
  file.path(
    trajectory_dir,
    "17_graph_test_all_genes_filtered.csv"
  )
)

save_csv(
  significant_trajectory_genes,
  file.path(
    trajectory_dir,
    "18_graph_test_significant_genes_filtered.csv"
  )
)

#### 21.分partition状态动态基因 ####
partition_vector <- as.character(
  monocle3::partitions(
    cds,
    reduction_method = "UMAP"
  )
)
names(partition_vector) <- colnames(cds)

partition_graph_test_summary <- list()

for (partition_id in biological_partitions) {
  partition_cells <- names(partition_vector)[
    partition_vector == partition_id
  ]

  if (length(partition_cells) < 100) {
    warning(
      "Partition ",
      partition_id,
      " 细胞数少于100，跳过分partition动态基因分析。"
    )
    next
  }

  cds_partition <- cds[, partition_cells]

  partition_gene_test <- monocle3::graph_test(
    cds_partition,
    neighbor_graph = "knn",
    cores = graph_test_cores
  )

  partition_gene_test <- partition_gene_test |>
    tibble::rownames_to_column("gene_id") |>
    dplyr::mutate(
      gene = as.character(
        SummarizedExperiment::rowData(cds_partition)[
          gene_id,
          "gene_short_name"
        ]
      ),
      monocle_partition = partition_id
    ) |>
    dplyr::arrange(
      q_value,
      dplyr::desc(morans_I)
    )

  partition_gene_test_significant <- partition_gene_test |>
    dplyr::filter(
      !is.na(q_value),
      q_value < graph_test_q_cutoff,
      !is.na(morans_I),
      morans_I >= graph_test_morans_I_cutoff
    )

  save_csv(
    partition_gene_test,
    file.path(
      trajectory_dir,
      paste0(
        "21_partition_",
        partition_id,
        "_knn_graph_test_all_genes.csv"
      )
    )
  )

  save_csv(
    partition_gene_test_significant,
    file.path(
      trajectory_dir,
      paste0(
        "22_partition_",
        partition_id,
        "_knn_graph_test_significant_genes.csv"
      )
    )
  )

  partition_graph_test_summary[[partition_id]] <- data.frame(
    monocle_partition = partition_id,
    n_cells = length(partition_cells),
    n_tested_genes = nrow(partition_gene_test),
    n_significant_genes =
      nrow(partition_gene_test_significant),
    stringsAsFactors = FALSE
  )
}

if (length(partition_graph_test_summary) > 0) {
  save_csv(
    dplyr::bind_rows(partition_graph_test_summary),
    file.path(
      trajectory_dir,
      "23_partition_graph_test_summary.csv"
    )
  )
}

#### 22.构建动态基因模块 ####
if (
  isTRUE(run_gene_module_analysis) &&
  nrow(significant_trajectory_genes) >= 20
) {
  significant_gene_ids <- intersect(
    significant_trajectory_genes$gene_id,
    rownames(cds)
  )

  set.seed(random_seed)

  gene_module_df <- monocle3::find_gene_modules(
    cds[
      significant_gene_ids,
    ],
    resolution =
      gene_module_resolution,
    random_seed =
      random_seed,
    cores =
      graph_test_cores
  )

  cell_group_df <- data.frame(
    cell = colnames(cds),
    cell_group = paste(
      as.character(
        monocle3::partitions(
          cds,
          reduction_method = "UMAP"
        )
      ),
      as.character(
        SummarizedExperiment::colData(cds)$final_celltype_label
      ),
      sep = "__"
    ),
    stringsAsFactors = FALSE
  )

  module_matrix <-
    monocle3::aggregate_gene_expression(
      cds,
      gene_module_df,
      cell_group_df
    )

  save_csv(
    gene_module_df,
    file.path(
      trajectory_dir,
      "19_trajectory_gene_modules_filtered.csv"
    )
  )

  write.csv(
    as.data.frame(module_matrix),
    file.path(
      trajectory_dir,
      "20_gene_module_expression_by_partition_celltype.csv"
    ),
    row.names = TRUE,
    na = ""
  )
} else {
  message(
    "显著动态基因少于20个或run_gene_module_analysis=FALSE，",
    "跳过基因模块分析。"
  )
}

#### 23.保存最终对象与参数 ####
trajectory_params <- data.frame(
  random_seed = random_seed,
  n_initial_epithelial_cells =
    ncol(cds_initial),
  n_retained_epithelial_cells =
    ncol(cds),
  n_genes = nrow(cds),
  epithelial_subtypes =
    paste(
      epithelial_subtypes_use,
      collapse = ";"
    ),
  retained_initial_partitions =
    paste(
      retained_initial_partitions,
      collapse = ";"
    ),
  final_partitions =
    paste(
      final_partitions_present,
      collapse = ";"
    ),
  biological_partitions =
    paste(
      biological_partitions,
      collapse = ";"
    ),
  technical_partitions =
    paste(
      technical_partitions,
      collapse = ";"
    ),
  recommended_root_pr_nodes =
    paste(
      recommended_root_pr_nodes,
      collapse = ";"
    ),
  monocle_num_dim =
    monocle_num_dim,
  use_batch_alignment =
    use_batch_alignment,
  reduction_method =
    "Monocle3 independent UMAP rebuilt after partition filtering",
  trajectory_graph_method =
    "learn_graph partition-wise pruned graph",
  learn_graph_close_loop =
    learn_graph_close_loop,
  learn_graph_minimal_branch_len =
    learn_graph_minimal_branch_len,
  learn_graph_prune_graph =
    learn_graph_prune_graph,
  root_celltypes_for_candidates =
    paste(
      root_celltypes_use,
      collapse = ";"
    ),
  confirmed_root_pr_nodes =
    paste(
      confirmed_root_pr_nodes,
      collapse = ";"
    ),
  graph_test_q_cutoff =
    graph_test_q_cutoff,
  graph_test_morans_I_cutoff =
    graph_test_morans_I_cutoff,
  gene_module_resolution =
    gene_module_resolution,
  stringsAsFactors = FALSE
)

save_csv(
  trajectory_params,
  file.path(
    trajectory_dir,
    "24_trajectory_analysis_parameters_filtered.csv"
  )
)

saveRDS(
  cds,
  file.path(
    rds_dir,
    "11_GSE182474_epithelial_monocle3_final_filtered.rds"
  )
)

message(
  "Monocle3正式拟时序分析完成：",
  file.path(
    rds_dir,
    "11_GSE182474_epithelial_monocle3_final_filtered.rds"
  )
)
