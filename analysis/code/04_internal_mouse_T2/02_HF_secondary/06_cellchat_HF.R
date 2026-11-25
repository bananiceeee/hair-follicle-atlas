#### T2小鼠毛囊相关细胞二次注释：CellChat分析 ####
# 运行顺序：
# 04b_recluster_HF_related_T2.R
# → 人工完成毛囊相关细胞二次注释
# → 04c_apply_HF_subannotation_T2.R
# → 本脚本
#
# 输入对象：只包含毛囊相关细胞的二次注释对象
# rds/04c_T2_HF_related_annotated.rds
#
# 分析目标：
# 1）在M组和X组内分别推断毛囊相关细胞亚群之间的潜在配体-受体通讯；
# 2）比较X组与M组在通讯数量、通讯强度和主要信号通路上的差异；
# 3）输出CellChat对象、汇总表和基础诊断图。正式排版绘图仍放入99_plot.R。

#### 00.全局设置 ####
source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/hf_downstream_contract.R")
# New results stay in the archive; frozen original results are preserved.
result_dir <- file.path(paper_hf_root, "results/mouse_T2/analysis")
diagnostic_plot_dir <- file.path(paper_hf_root, "figures/Fig5/supplement/07_analysis_diagnostics")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(future)
})

#### 02.输入输出路径 ####
input_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

cellchat_root <- file.path(
  result_dir,
  "07b_cellchat_HF_subtypes_current_annotation"
)

cellchat_plot_dir <- file.path(
  diagnostic_plot_dir,
  "07b_cellchat_HF_subtypes_current_annotation"
)

dir.create(
  cellchat_root,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  cellchat_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

#### 03.分析参数 ####
# 二次注释后的细胞亚群列。
celltype_col <- "paper_hf_celltype"

# 实验分组列。
group_col <- "condition"

# 样本列；用于诊断每个亚群是否被少数样本主导。
sample_col <- "sample_id"

# M / X 分开建CellChat对象。
groups_run <- c("M", "X")

# 每个二次亚群在某个实验组中至少需要的细胞数。
# 低于该阈值的亚群不进入该组CellChat，以减少极小群导致的不稳定推断。
min_cells_per_celltype_group <- 20

# 表达筛选沿用 CellChat 当前函数默认值；truncatedMean 的 trim=0.1 不是表达比例阈值。
min_samples_per_group <- 2

# 是否使用PPI投影。对正式通讯分析可设TRUE；若运行慢或报错，可设FALSE。
use_ppi_projection <- FALSE

# 并行设置。Windows环境建议sequential；Linux服务器可改为multisession。
future::plan(future::sequential)
options(future.globals.maxSize = 12 * 1024^3)

#### 04.读取二次注释对象并检查 ####
if (!file.exists(input_rds)) {
  stop("未找到毛囊相关细胞二次注释对象：", input_rds)
}

seu_hf <- paper_hf_prepare(readRDS(input_rds))
paper_hf_write_provenance(cellchat_root, input_rds, "running")
write.csv(seu_hf[[]], file.path(cellchat_root, "metadata_used.csv"), row.names = TRUE)

required_meta <- c(
  sample_col,
  group_col,
  celltype_col
)

missing_meta <- setdiff(
  required_meta,
  colnames(seu_hf@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "二次注释对象缺少metadata列：",
    paste(missing_meta, collapse = ", ")
  )
}

if (!"RNA" %in% Seurat::Assays(seu_hf)) {
  stop("二次注释对象中不存在RNA assay。")
}

if (
  any(
    is.na(seu_hf@meta.data[[celltype_col]]) |
      trimws(as.character(seu_hf@meta.data[[celltype_col]])) == ""
  )
) {
  stop(celltype_col, "中存在NA或空值，请先完成二次注释。")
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
  stop("对象中仍存在山羊chx1前缀基因；本分析应只使用小鼠表达矩阵。")
}

seu_hf[[group_col]] <- factor(
  as.character(seu_hf@meta.data[[group_col]]),
  levels = groups_run
)

# 保留二次注释已有顺序；若没有factor顺序，则按出现顺序。
celltype_values <- as.character(
  seu_hf@meta.data[[celltype_col]]
)

if (is.factor(seu_hf@meta.data[[celltype_col]])) {
  celltype_levels <- levels(
    seu_hf@meta.data[[celltype_col]]
  )
  celltype_levels <- celltype_levels[
    celltype_levels %in% unique(celltype_values)
  ]
} else {
  celltype_levels <- unique(celltype_values)
}

seu_hf[[celltype_col]] <- factor(
  celltype_values,
  levels = celltype_levels
)

Seurat::DefaultAssay(seu_hf) <- "RNA"

# Seurat v5对象如存在多layer，CellChat前建议合并RNA layer。
if (
  "JoinLayers" %in% getNamespaceExports("SeuratObject") &&
    length(SeuratObject::Layers(seu_hf[["RNA"]])) > 2
) {
  seu_hf[["RNA"]] <- SeuratObject::JoinLayers(
    seu_hf[["RNA"]]
  )
}

#### 05.输出细胞数诊断表 ####
cellchat_cell_count <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(
    .data[[group_col]],
    .data[[sample_col]],
    .data[[celltype_col]],
    name = "n_cells"
  ) |>
  dplyr::rename(
    condition = dplyr::all_of(group_col),
    sample_id = dplyr::all_of(sample_col),
    celltype = dplyr::all_of(celltype_col)
  ) |>
  dplyr::mutate(
    condition = as.character(condition),
    sample_id = as.character(sample_id),
    celltype = as.character(celltype)
  )

write.csv(
  cellchat_cell_count,
  file.path(
    cellchat_root,
    "07b_cellchat_cell_counts_by_sample.csv"
  ),
  row.names = FALSE
)

cellchat_celltype_check <- cellchat_cell_count |>
  dplyr::group_by(
    condition,
    celltype
  ) |>
  dplyr::summarise(
    n_cells_group = sum(n_cells),
    n_samples_present = sum(n_cells > 0),
    .groups = "drop"
  ) |>
  tidyr::complete(
    condition = groups_run,
    celltype = celltype_levels,
    fill = list(
      n_cells_group = 0,
      n_samples_present = 0
    )
  ) |>
  dplyr::mutate(
    keep_for_cellchat = n_cells_group >= min_cells_per_celltype_group &
      n_samples_present >= min_samples_per_group
  ) |>
  dplyr::arrange(
    condition,
    factor(celltype, levels = celltype_levels)
  )

write.csv(
  cellchat_celltype_check,
  file.path(
    cellchat_root,
    "07b_cellchat_celltype_filter_check.csv"
  ),
  row.names = FALSE
)

# Use a common node set so H/L network summaries have identical cell-type coverage.
common_celltypes <- cellchat_celltype_check |>
  dplyr::group_by(celltype) |>
  dplyr::summarise(keep = all(keep_for_cellchat), .groups = "drop") |>
  dplyr::filter(keep) |>
  dplyr::pull(celltype)
if (length(common_celltypes) < 2) stop("Fewer than two HF types eligible in both H/L")
write.csv(data.frame(celltype = common_celltypes),
          file.path(cellchat_root, "common_celltypes_M_X.csv"), row.names = FALSE)
# Pooled-condition inference remains exploratory, not a paired biological-replicate test.

#### 06.CellChat辅助函数 ####
get_rna_data_matrix <- function(object) {
  if (!"RNA" %in% Seurat::Assays(object)) {
    stop("对象中不存在RNA assay。")
  }
  
  mat <- SeuratObject::LayerData(
    object = object,
    assay = "RNA",
    layer = "data"
  )
  
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    stop("RNA data层为空，无法进行CellChat分析。")
  }
  
  mat
}

run_one_cellchat <- function(
    object,
    condition_name,
    celltypes_keep
) {
  message("开始CellChat分析：", condition_name)

  cells_use <- rownames(object@meta.data)[
    as.character(object@meta.data[[group_col]]) == condition_name &
      as.character(object@meta.data[[celltype_col]]) %in% celltypes_keep
  ]

  if (length(cells_use) == 0) {
    stop(condition_name, "：没有可用于CellChat的细胞。")
  }

  object_sub <- subset(
    object,
    cells = cells_use
  )

  object_sub[[celltype_col]] <- factor(
    as.character(object_sub@meta.data[[celltype_col]]),
    levels = celltype_levels[celltype_levels %in% celltypes_keep]
  )

  data_input <- get_rna_data_matrix(object_sub)

  meta_input <- object_sub@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::transmute(
      cell_id = cell_id,
      labels = as.character(.data[[celltype_col]]),
      condition = as.character(.data[[group_col]]),
      
      # CellChat v2识别的样本/重复列必须命名为samples。
      samples = factor(
        as.character(.data[[sample_col]])
      )
    )
  
  rownames(meta_input) <- meta_input$cell_id

  cellchat <- CellChat::createCellChat(
    object = data_input,
    meta = meta_input,
    group.by = "labels"
  )

  # 小鼠数据库。
  cellchat@DB <- CellChatDB.mouse

  # 标准CellChat流程。
  cellchat <- CellChat::subsetData(
    cellchat
  )

  cellchat <- CellChat::identifyOverExpressedGenes(
    cellchat
  )

  cellchat <- CellChat::identifyOverExpressedInteractions(
    cellchat
  )

  if (isTRUE(use_ppi_projection)) {
    cellchat <- CellChat::projectData(
      cellchat,
      PPI.mouse
    )
  }

  cellchat <- CellChat::computeCommunProb(
    cellchat,
    type = "truncatedMean",
    trim = 0.1,
    raw.use = !isTRUE(use_ppi_projection),
    population.size = TRUE
  )

  cellchat <- CellChat::filterCommunication(
    cellchat,
    min.cells = min_cells_per_celltype_group
  )

  cellchat <- CellChat::computeCommunProbPathway(
    cellchat
  )

  cellchat <- CellChat::aggregateNet(
    cellchat
  )

  cellchat <- CellChat::netAnalysis_computeCentrality(
    cellchat,
    slot.name = "netP"
  )

  cellchat
}

#### 07.分别运行M组和X组CellChat ####
cellchat_list <- list()

for (condition_name in groups_run) {
  celltypes_keep_condition <- cellchat_celltype_check |>
    dplyr::filter(
      condition == condition_name,
      keep_for_cellchat,
      celltype %in% common_celltypes
    ) |>
    dplyr::pull(celltype)

  if (length(celltypes_keep_condition) < 2) {
    warning(
      condition_name,
      "组满足细胞数阈值的细胞亚群少于2个，跳过该组CellChat。"
    )
    next
  }

  cellchat_list[[condition_name]] <- run_one_cellchat(
    object = seu_hf,
    condition_name = condition_name,
    celltypes_keep = celltypes_keep_condition
  )

  saveRDS(
    cellchat_list[[condition_name]],
    file.path(
      cellchat_root,
      paste0(
        "07b_T2_HF_cellchat_",
        condition_name,
        ".rds"
      )
    )
  )

  communication_table <- CellChat::subsetCommunication(
    cellchat_list[[condition_name]]
  )

  write.csv(
    communication_table,
    file.path(
      cellchat_root,
      paste0(
        "07b_cellchat_communication_",
        condition_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  pathway_table <- data.frame(
    condition = condition_name,
    pathway = cellchat_list[[condition_name]]@netP$pathways,
    stringsAsFactors = FALSE
  )

  write.csv(
    pathway_table,
    file.path(
      cellchat_root,
      paste0(
        "07b_cellchat_pathways_",
        condition_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )
}

if (length(cellchat_list) == 0) {
  stop("M和X均未获得可用CellChat对象，请检查细胞数阈值或二次注释结果。")
}

saveRDS(
  cellchat_list,
  file.path(
    cellchat_root,
    "07b_T2_HF_cellchat_list.rds"
  )
)

#### 08.合并M/X对象用于比较 ####
# 注意：mergeCellChat要求各对象的细胞亚群标签尽量一致。
# 若M或X某些极小亚群被过滤，比较图仍可运行，但解释时需注意缺失亚群。
if (all(groups_run %in% names(cellchat_list))) {
  cellchat_merged <- CellChat::mergeCellChat(
    cellchat_list[groups_run],
    add.names = groups_run
  )

  saveRDS(
    cellchat_merged,
    file.path(
      cellchat_root,
      "07b_T2_HF_cellchat_merged_M_X.rds"
    )
  )
} else {
  cellchat_merged <- NULL
  warning("未同时获得M和X两个CellChat对象，跳过M/X比较。")
}

#### 09.输出网络汇总表 ####
net_summary_list <- lapply(
  names(cellchat_list),
  function(condition_name) {
    cc <- cellchat_list[[condition_name]]

    count_mat <- cc@net$count
    weight_mat <- cc@net$weight

    expand.grid(
      source = rownames(count_mat),
      target = colnames(count_mat),
      stringsAsFactors = FALSE
    ) |>
      dplyr::mutate(
        condition = condition_name,
        interaction_count = as.numeric(count_mat[cbind(source, target)]),
        interaction_weight = as.numeric(weight_mat[cbind(source, target)])
      ) |>
      dplyr::select(
        condition,
        source,
        target,
        interaction_count,
        interaction_weight
      )
  }
)

net_summary <- dplyr::bind_rows(
  net_summary_list
)

write.csv(
  net_summary,
  file.path(
    cellchat_root,
    "07b_cellchat_network_summary_M_X.csv"
  ),
  row.names = FALSE
)

paper_hf_write_provenance(cellchat_root, input_rds, "complete")
writeLines(capture.output(sessionInfo()), file.path(cellchat_root, "sessionInfo.txt"))

#### 10.可选旧基础诊断图（默认关闭；正式绘图单独运行09） ####
if (isTRUE(getOption("aroh.cellchat_legacy_diagnostics", FALSE))) {
# 正式排版图建议放入99_plot.R；这里先输出基础诊断图用于检查结果。

#### 10.1 每组通讯数量与强度圆图 ####
for (condition_name in names(cellchat_list)) {
  cc <- cellchat_list[[condition_name]]
  group_size <- as.numeric(table(cc@idents))

  pdf(
    file.path(
      cellchat_plot_dir,
      paste0("07b_cellchat_circle_count_", condition_name, ".pdf")
    ),
    width = 7,
    height = 7
  )
  CellChat::netVisual_circle(
    cc@net$count,
    vertex.weight = group_size,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = paste0(condition_name, " interaction number")
  )
  dev.off()

  png(
    file.path(
      cellchat_plot_dir,
      paste0("07b_cellchat_circle_count_", condition_name, ".png")
    ),
    width = 7,
    height = 7,
    units = "in",
    res = 300,
    bg = "white"
  )
  CellChat::netVisual_circle(
    cc@net$count,
    vertex.weight = group_size,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = paste0(condition_name, " interaction number")
  )
  dev.off()

  pdf(
    file.path(
      cellchat_plot_dir,
      paste0("07b_cellchat_circle_weight_", condition_name, ".pdf")
    ),
    width = 7,
    height = 7
  )
  CellChat::netVisual_circle(
    cc@net$weight,
    vertex.weight = group_size,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = paste0(condition_name, " interaction strength")
  )
  dev.off()

  png(
    file.path(
      cellchat_plot_dir,
      paste0("07b_cellchat_circle_weight_", condition_name, ".png")
    ),
    width = 7,
    height = 7,
    units = "in",
    res = 300,
    bg = "white"
  )
  CellChat::netVisual_circle(
    cc@net$weight,
    vertex.weight = group_size,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = paste0(condition_name, " interaction strength")
  )
  dev.off()
}

#### 10.2 M/X总体通讯比较 ####
if (!is.null(cellchat_merged)) {
  pdf(
    file.path(
      cellchat_plot_dir,
      "07b_cellchat_compare_interactions_count_weight.pdf"
    ),
    width = 8,
    height = 4
  )
  print(
    CellChat::compareInteractions(
      cellchat_merged,
      show.legend = FALSE,
      group = c(1, 2),
      measure = "count"
    ) +
      CellChat::compareInteractions(
        cellchat_merged,
        show.legend = FALSE,
        group = c(1, 2),
        measure = "weight"
      )
  )
  dev.off()

  png(
    file.path(
      cellchat_plot_dir,
      "07b_cellchat_compare_interactions_count_weight.png"
    ),
    width = 8,
    height = 4,
    units = "in",
    res = 300,
    bg = "white"
  )
  print(
    CellChat::compareInteractions(
      cellchat_merged,
      show.legend = FALSE,
      group = c(1, 2),
      measure = "count"
    ) +
      CellChat::compareInteractions(
        cellchat_merged,
        show.legend = FALSE,
        group = c(1, 2),
        measure = "weight"
      )
  )
  dev.off()

  pdf(
    file.path(
      cellchat_plot_dir,
      "07b_cellchat_diff_interaction_count.pdf"
    ),
    width = 7,
    height = 7
  )
  CellChat::netVisual_diffInteraction(
    cellchat_merged,
    weight.scale = TRUE,
    measure = "count"
  )
  dev.off()

  pdf(
    file.path(
      cellchat_plot_dir,
      "07b_cellchat_diff_interaction_weight.pdf"
    ),
    width = 7,
    height = 7
  )
  CellChat::netVisual_diffInteraction(
    cellchat_merged,
    weight.scale = TRUE,
    measure = "weight"
  )
  dev.off()
}

#### 10.3 通路总体贡献排序 ####
if (!is.null(cellchat_merged)) {
  pdf(
    file.path(
      cellchat_plot_dir,
      "07b_cellchat_rankNet_M_X.pdf"
    ),
    width = 9,
    height = 5
  )
  print(
    CellChat::rankNet(
      cellchat_merged,
      mode = "comparison",
      stacked = TRUE,
      do.stat = FALSE
    )
  )
  dev.off()

  png(
    file.path(
      cellchat_plot_dir,
      "07b_cellchat_rankNet_M_X.png"
    ),
    width = 9,
    height = 5,
    units = "in",
    res = 300,
    bg = "white"
  )
  print(
    CellChat::rankNet(
      cellchat_merged,
      mode = "comparison",
      stacked = TRUE,
      do.stat = FALSE
    )
  )
  dev.off()
}

#### 11.重点通路bubble图 ####
pathways_focus <- c(
  "WNT",
  "BMP",
  "FGF",
  "EGF",
  "TGFb",
  "NOTCH",
  "LAMININ",
  "COLLAGEN",
  "FN1",
  "CXCL",
  "CCL"
)

for (condition_name in names(cellchat_list)) {
  cc <- cellchat_list[[condition_name]]
  pathways_use <- intersect(
    pathways_focus,
    cc@netP$pathways
  )

  if (length(pathways_use) == 0) {
    warning(condition_name, "：重点通路均未在CellChat结果中出现，跳过bubble图。")
    next
  }

  pdf(
    file.path(
      cellchat_plot_dir,
      paste0("07b_cellchat_focus_pathway_bubble_", condition_name, ".pdf")
    ),
    width = 10,
    height = max(5, length(pathways_use) * 0.6)
  )
  print(
    CellChat::netVisual_bubble(
      cc,
      signaling = pathways_use,
      remove.isolate = TRUE
    )
  )
  dev.off()

  png(
    file.path(
      cellchat_plot_dir,
      paste0("07b_cellchat_focus_pathway_bubble_", condition_name, ".png")
    ),
    width = 10,
    height = max(5, length(pathways_use) * 0.6),
    units = "in",
    res = 300,
    bg = "white"
  )
  print(
    CellChat::netVisual_bubble(
      cc,
      signaling = pathways_use,
      remove.isolate = TRUE
    )
  )
  dev.off()
}

}

#### 12.保存会话信息 ####
writeLines(
  capture.output(sessionInfo()),
  file.path(
    cellchat_root,
    "07b_cellchat_sessionInfo.txt"
  )
)

message("T2毛囊相关细胞二次注释CellChat分析完成：", cellchat_root)
