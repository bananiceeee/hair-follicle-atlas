source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### 09.gene_explore：T2毛囊二次聚类对象候选基因探索 ####
#
# 输入对象：
# D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds
#
# 注释层级：hf_subtype_label
# 比较条件：X vs M
# 当前候选基因：K5、K79、IL11RA1、NR4A1
#
# 主要输出：
# 1. X与M分别展开、按hf_subtype_label着色的UMAP
# 2. 四个基因在X与M中的配对Feature UMAP
# 3. 四个基因在各hf_subtype_label亚群、两种condition下的小提琴图
# 4. 推荐补充：平均表达量 + 阳性细胞比例DotPlot
# 5. 推荐补充：以sample为单位的表达汇总与重复点图
#
# 注意：
# - UMAP用于观察空间分布，不用于定量比较。
# - 小提琴图中的每个细胞不是独立生物学重复；正式比较应优先看sample级结果。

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

#### 02.参数设置 ####
annotation_col <- "hf_subtype_label"
condition_col <- "condition"
sample_col <- "sample_id"
condition_levels <- c("X", "M")
density_labels <- c(X = "L", M = "H")

# 是否输出sample级重复点图。
# 建议保持TRUE，因为它比单纯按细胞展示更接近生物学重复层面的比较。
make_sample_level_plots <- TRUE

# 用户输入名称及其常见同义写法。
# 脚本会自动匹配对象中的实际小鼠Gene symbol，例如Krt5、Krt79等。
gene_aliases <- list(
  K5 = c("K5", "KRT5", "Krt5"),
  K79 = c("K79", "KRT79", "Krt79"),
  IL11RA1 = c("IL11RA1", "Il11ra1"),
  NR4A1 = c("NR4A1", "Nr4a1")
)

condition_colors <- c(
  X = "#0072B2",
  M = "#D55E00"
)

feature_colors <- c(
  "#E6E6E6",
  "#4575B4",
  "#FFFFBF",
  "#D73027"
)

#### 03.路径与读取对象 ####
# 优先沿用00_setup_T2.R中定义的rds_dir。
hf_rds <- file.path(
  rds_dir,
  "04c_T2_HF_related_annotated.rds"
)

# 若setup中的rds_dir与当前项目不一致，则回退到用户指定的绝对路径。
hf_rds_absolute <- file.path(
  "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds",
  "04c_T2_HF_related_annotated.rds"
)

if (!file.exists(hf_rds) && file.exists(hf_rds_absolute)) {
  hf_rds <- hf_rds_absolute
}

if (!file.exists(hf_rds)) {
  stop(
    "未找到毛囊二次注释对象。检查以下路径：\n",
    hf_rds, "\n",
    hf_rds_absolute
  )
}

seu_hf <- paper_apply_annotation(readRDS(hf_rds), "mouse_secondary")

plot_root <- "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/main"

support_dir <- file.path(dirname(plot_root), "supplement/10_candidate_expression")
plot_dirs <- list(
  condition_umap = plot_root,
  if_expression = file.path(dirname(dirname(plot_root)), "Fig6", "main"),
  feature_umap = file.path(dirname(dirname(plot_root)), "Fig6", "main"),
  violin = support_dir,
  dotplot = support_dir,
  sample_level = support_dir,
  table = "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/source_data/gene_explore"
)

invisible(
  lapply(
    plot_dirs,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

#### 04.通用函数 ####
save_plot_pair <- function(
    plot_object,
    out_dir,
    filename,
    width = 8,
    height = 6
) {
  paper_ggsave(
    filename = file.path(out_dir, paste0(filename, ".pdf")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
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

theme_T2 <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(
        fill = "white",
        color = NA
      )
    )
}

safe_filename <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

canonical_gene <- function(x) {
  toupper(gsub("[^A-Za-z0-9]", "", x))
}

match_gene_aliases <- function(alias_vector, object_genes) {
  object_key <- canonical_gene(object_genes)

  for (one_alias in alias_vector) {
    hit <- object_genes[object_key == canonical_gene(one_alias)]
    if (length(hit) > 0) {
      return(hit[1])
    }
  }

  NA_character_
}

present_factor_levels <- function(x) {
  observed <- unique(as.character(x))
  observed <- observed[!is.na(observed) & observed != ""]

  if (is.factor(x)) {
    factor_levels <- levels(x)
    c(
      factor_levels[factor_levels %in% observed],
      setdiff(observed, factor_levels)
    ) |>
      unique()
  } else {
    observed
  }
}

range_with_padding <- function(x, padding = 0.03) {
  current_range <- range(x, finite = TRUE)
  current_diff <- diff(current_range)

  if (!is.finite(current_diff) || current_diff == 0) {
    current_diff <- 1
  }

  current_range + c(-1, 1) * current_diff * padding
}

fetch_rna_data <- function(object, genes) {
  result <- tryCatch(
    Seurat::FetchData(
      object = object,
      vars = genes,
      layer = "data",
      clean = FALSE
    ),
    error = function(e_layer) {
      tryCatch(
        Seurat::FetchData(
          object = object,
          vars = genes,
          slot = "data"
        ),
        error = function(e_slot) {
          stop(
            "无法从RNA data层提取表达量。\n",
            "layer方式报错：", conditionMessage(e_layer), "\n",
            "slot方式报错：", conditionMessage(e_slot)
          )
        }
      )
    }
  )

  as.data.frame(result)
}

scale_within_gene <- function(x) {
  if (all(is.na(x)) || stats::sd(x, na.rm = TRUE) == 0) {
    return(rep(0, length(x)))
  }

  scaled <- as.numeric(scale(x))
  pmax(pmin(scaled, 2), -2)
}

#### 05.对象检查与表达层准备 ####
required_meta <- c(annotation_col, condition_col)
missing_meta <- setdiff(required_meta, colnames(seu_hf@meta.data))

if (length(missing_meta) > 0) {
  stop(
    "对象缺少必要metadata列：",
    paste(missing_meta, collapse = ", ")
  )
}

if (!"RNA" %in% names(seu_hf@assays)) {
  stop("对象中缺少RNA assay。")
}

umap_reduction <- if ("hf_umap" %in% names(seu_hf@reductions)) {
  "hf_umap"
} else if ("umap" %in% names(seu_hf@reductions)) {
  "umap"
} else {
  stop("对象中未检测到hf_umap或umap降维结果。")
}

Seurat::DefaultAssay(seu_hf) <- "RNA"

# Seurat v5对象若RNA assay仍保留多个分层data/counts layer，先合并，
# 避免FetchData只读取第一层或漏掉部分细胞。
if (inherits(seu_hf[["RNA"]], "Assay5")) {
  rna_layers <- SeuratObject::Layers(seu_hf[["RNA"]])

  if (
    sum(grepl("^data", rna_layers)) > 1 ||
      sum(grepl("^counts", rna_layers)) > 1
  ) {
    seu_hf <- tryCatch(
      SeuratObject::JoinLayers(
        object = seu_hf,
        assay = "RNA"
      ),
      error = function(e) {
        warning(
          "RNA layers未能合并，将继续尝试使用现有data层：",
          conditionMessage(e)
        )
        seu_hf
      }
    )
  }
}

# 统一使用RNA LogNormalize表达量进行Feature UMAP和小提琴图。
seu_hf <- tryCatch(
  paper_use_existing_data(
    object = seu_hf,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  ),
  error = function(e) {
    warning(
      "NormalizeData未重新运行，将尝试使用对象已有RNA data层：",
      conditionMessage(e)
    )
    stop("RNA expression preparation failed: ", conditionMessage(e))
  }
)

# 只保留X、M且具有有效hf_subtype_label注释的细胞。
meta_all <- seu_hf@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::mutate(
    condition_raw = as.character(.data[[condition_col]]),
    lineage_raw = as.character(.data[[annotation_col]])
  )

keep_cells <- meta_all |>
  dplyr::filter(
    condition_raw %in% condition_levels,
    !is.na(lineage_raw),
    lineage_raw != ""
  ) |>
  dplyr::pull(cell_id)

if (length(keep_cells) == 0) {
  stop("没有同时满足condition为X/M且hf_subtype_label非空的细胞。")
}

seu_plot <- subset(seu_hf, cells = keep_cells)

lineage_levels <- present_factor_levels(
  seu_plot@meta.data[[annotation_col]]
)

seu_plot[[annotation_col]] <- factor(
  as.character(seu_plot@meta.data[[annotation_col]]),
  levels = lineage_levels
)

seu_plot[[condition_col]] <- factor(
  as.character(seu_plot@meta.data[[condition_col]]),
  levels = condition_levels
)

hf_palette <- read.csv("D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_HF_celltype_colors.csv")
lineage_colors <- stats::setNames(hf_palette$color, hf_palette$cell_type)[lineage_levels]
if (anyNA(lineage_colors)) stop("Secondary cell-type palette is incomplete")

#### 06.候选基因匹配 ####
object_genes <- rownames(seu_plot[["RNA"]])

matched_genes <- vapply(
  gene_aliases,
  match_gene_aliases,
  object_genes = object_genes,
  FUN.VALUE = character(1)
)

gene_match_table <- data.frame(
  gene_query = names(gene_aliases),
  aliases_checked = vapply(
    gene_aliases,
    paste,
    collapse = "; ",
    FUN.VALUE = character(1)
  ),
  matched_gene = unname(matched_genes),
  present = !is.na(matched_genes),
  stringsAsFactors = FALSE
)

write.csv(
  gene_match_table,
  file.path(plot_dirs$table, "01_gene_match_table.csv"),
  row.names = FALSE
)

if (any(!gene_match_table$present)) {
  warning(
    "以下候选基因未在RNA assay中匹配到，将跳过：",
    paste(
      gene_match_table$gene_query[!gene_match_table$present],
      collapse = ", "
    )
  )
}

gene_match_table_present <- gene_match_table |>
  dplyr::filter(present) |>
  dplyr::distinct(matched_gene, .keep_all = TRUE)

genes_use <- gene_match_table_present$matched_gene

if (length(genes_use) == 0) {
  stop("四个候选基因均未匹配到，无法继续绘图。")
}

gene_display_map <- stats::setNames(
  gene_match_table_present$matched_gene,
  gene_match_table_present$matched_gene
)

# 图中使用对象内的实际Gene symbol，例如Krt5。
gene_display_levels <- unname(gene_display_map[genes_use])

#### 07.构建统一绘图数据 ####
umap_embedding <- Seurat::Embeddings(
  object = seu_plot,
  reduction = umap_reduction
)[, 1:2, drop = FALSE] |>
  as.data.frame()

colnames(umap_embedding) <- c("UMAP_1", "UMAP_2")

umap_df <- umap_embedding |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::left_join(
    seu_plot@meta.data |>
      tibble::rownames_to_column("cell_id") |>
      dplyr::transmute(
        cell_id,
        condition = factor(
          as.character(.data[[condition_col]]),
          levels = condition_levels
        ),
        lineage = factor(
          as.character(.data[[annotation_col]]),
          levels = lineage_levels
        ),
        sample_id = if (sample_col %in% colnames(seu_plot@meta.data)) {
          as.character(.data[[sample_col]])
        } else {
          NA_character_
        }
      ),
    by = "cell_id"
  )

expression_wide <- fetch_rna_data(
  object = seu_plot,
  genes = genes_use
) |>
  tibble::rownames_to_column("cell_id")

expression_long <- expression_wide |>
  dplyr::left_join(
    umap_df |>
      dplyr::select(cell_id, condition, lineage, sample_id),
    by = "cell_id"
  ) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(genes_use),
    names_to = "gene",
    values_to = "expression"
  ) |>
  dplyr::mutate(
    gene = factor(gene, levels = genes_use),
    gene_display = factor(
      as.character(gene),
      levels = gene_display_levels
    ),
    condition = factor(condition, levels = condition_levels),
    lineage = factor(lineage, levels = lineage_levels)
  )

umap_xlim <- range_with_padding(umap_df$UMAP_1)
umap_ylim <- range_with_padding(umap_df$UMAP_2)

n_cells <- nrow(umap_df)
feature_point_size <- 0.75  # Editable vector dots for candidate expression UMAPs.

#### 08.二次注释按低、高密度分面 ####
p_lineage_split <- paper_atlas_umap(seu_plot, annotation_col, lineage_colors,
  split_by = condition_col, reduction = umap_reduction, point_size = 0.80)
save_plot_pair(p_lineage_split, plot_dirs$condition_umap, "01_X_M_lineage_UMAP",
               width = 175 / 25.4, height = 102 / 25.4)

#### 09.四个基因的X/M配对Feature UMAP ####
make_feature_umap_panel <- function(one_gene, color_cap, one_condition = NULL) {
  plot_data <- umap_df |>
    dplyr::select(cell_id, UMAP_1, UMAP_2, condition) |>
    dplyr::left_join(
      expression_long |>
        dplyr::filter(as.character(gene) == one_gene) |>
        dplyr::select(cell_id, expression),
      by = "cell_id"
    ) |>
    dplyr::mutate(
      expression_plot = pmin(expression, color_cap)
    ) |>
    dplyr::arrange(expression_plot)
  if (!is.null(one_condition)) plot_data <- dplyr::filter(plot_data, condition == one_condition)

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = UMAP_1, y = UMAP_2)
  ) +
    ggplot2::geom_point(
      data = plot_data |>
        dplyr::filter(expression_plot <= 0),
      color = feature_colors[1],
      size = feature_point_size,
      shape = 16, alpha = 0.9,
      stroke = 0
    ) +
    ggplot2::geom_point(
      data = plot_data |>
        dplyr::filter(expression_plot > 0),
      ggplot2::aes(color = expression_plot),
      size = feature_point_size,
      shape = 16, alpha = 1,
      stroke = 0
    ) +
    ggplot2::scale_color_gradientn(
      colors = feature_colors,
      limits = c(0, color_cap),
      oob = scales::squish,
      name = "RNA log-normalized\nexpression"
    ) +
    ggplot2::guides(color = ggplot2::guide_colourbar(
      barwidth = grid::unit(5, "mm"), barheight = grid::unit(18, "mm"))) +
    ggplot2::coord_equal(
      xlim = umap_xlim,
      ylim = umap_ylim,
      expand = FALSE, clip = "off"
    ) +
    ggplot2::labs(
      title = if (is.null(one_condition)) one_gene else paste(one_gene, density_labels[[one_condition]], sep = " | ")
    ) +
    ggplot2::theme_void(base_size = 7) +
    paper_umap_axis_layers(umap_xlim, umap_ylim) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = 7
      ),
      legend.title = ggplot2::element_text(
        face = "bold",
        size = 6
      ),
      legend.text = ggplot2::element_text(size = 6),
      plot.margin = ggplot2::margin(5, 5, 5, 5),
      plot.background = ggplot2::element_rect(
        fill = "white",
        color = NA
      )
    )
}

feature_all_panels <- list()
if_genes <- unname(matched_genes[c("K5", "K79", "IL11RA1", "NR4A1")])
if (anyNA(if_genes) || length(if_genes) != 4L) stop("An IF candidate is absent from the secondary RNA data")
if_panels <- list()

for (one_gene in genes_use) {
  one_gene_values <- expression_long |>
    dplyr::filter(as.character(gene) == one_gene) |>
    dplyr::pull(expression)

  positive_values <- one_gene_values[
    is.finite(one_gene_values) & one_gene_values > 0
  ]

  if (length(positive_values) > 0) {
    color_cap <- as.numeric(
      stats::quantile(
        positive_values,
        probs = 0.99,
        na.rm = TRUE,
        names = FALSE
      )
    )
  } else {
    color_cap <- 1
  }

  if (!is.finite(color_cap) || color_cap <= 0) {
    color_cap <- max(one_gene_values, na.rm = TRUE)
  }

  if (!is.finite(color_cap) || color_cap <= 0) {
    color_cap <- 1
  }

  one_gene_panels <- lapply(
    condition_levels,
    function(one_condition) {
      make_feature_umap_panel(
        one_gene = one_gene,
        one_condition = one_condition,
        color_cap = color_cap
      )
    }
  )

  one_gene_pair <- patchwork::wrap_plots(
    one_gene_panels,
    nrow = 1,
    guides = "collect"
  ) &
    ggplot2::theme(legend.position = "right")

  save_plot_pair(
    patchwork::patchworkGrob(one_gene_pair),
    plot_dirs$feature_umap,
    paste0(
      sprintf("%02d", match(one_gene, genes_use)),
      "_",
      safe_filename(one_gene),
      "_X_M_feature_UMAP"
    ),
    width = 155 / 25.4,
    height = 75 / 25.4
  )

  if (one_gene %in% if_genes) {
    # Reuse the same vector L/H panels and shared expression scale.
    save_plot_pair(patchwork::patchworkGrob(one_gene_pair), plot_dirs$if_expression,
      paste0("IF_", safe_filename(one_gene), "_L_H_expression_UMAP"),
      width = 155 / 25.4, height = 75 / 25.4)
    # Pooled Figure 6 uses the full observed normalized-expression range for each gene.
    full_max <- if (length(positive_values)) max(positive_values) else 1
    if_panels[[one_gene]] <- make_feature_umap_panel(one_gene, color_cap = full_max)
    save_plot_pair(ggplot2::ggplotGrob(if_panels[[one_gene]]),
      plot_dirs$if_expression, paste0("IF_", safe_filename(one_gene), "_expression_UMAP"),
      width = 89 / 25.4, height = 75 / 25.4)
  }
  feature_all_panels <- c(feature_all_panels, one_gene_panels)
}

p_feature_overview <- patchwork::wrap_plots(feature_all_panels, ncol = 2)
save_plot_pair(patchwork::patchworkGrob(p_feature_overview), plot_dirs$feature_umap,
  "00_four_genes_X_M_feature_UMAP_overview", width = 175 / 25.4,
  height = (length(genes_use) * 55) / 25.4)

p_if_overview <- patchwork::wrap_plots(if_panels[if_genes], ncol = 2)
save_plot_pair(patchwork::patchworkGrob(p_if_overview), plot_dirs$if_expression,
  "00_IF_four_genes_expression_UMAP", width = 175 / 25.4, height = 145 / 25.4)

#### 10.各lineage、两种condition的小提琴图 ####
make_gene_violin <- function(one_gene) {
  plot_data <- expression_long |>
    dplyr::filter(as.character(gene) == one_gene)

  # 小提琴图用于定量查看，因此保留完整表达范围，不做分位数截断。
  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = lineage,
      y = expression,
      fill = condition,
      group = interaction(lineage, condition)
    )
  ) +
    ggplot2::geom_violin(
      position = ggplot2::position_dodge(width = 0.82),
      scale = "width",
      trim = TRUE,
      width = 0.78,
      linewidth = 0.25,
      color = "grey35"
    ) +
    ggplot2::geom_boxplot(
      ggplot2::aes(color = condition),
      position = ggplot2::position_dodge(width = 0.82),
      width = 0.12,
      outlier.shape = NA,
      fill = "white",
      alpha = 1,
      linewidth = 0.3,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = condition_colors, labels = density_labels,
      drop = FALSE
    ) +
    ggplot2::scale_color_manual(
      values = condition_colors, labels = density_labels,
      drop = FALSE
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::labs(
      title = one_gene,
      x = NULL,
      y = "RNA log-normalized expression",
      fill = "Condition"
    ) +
    theme_T2(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      legend.position = "right"
    )
}

violin_plot_list <- lapply(
  genes_use,
  make_gene_violin
)

names(violin_plot_list) <- genes_use

for (one_gene in genes_use) {
  save_plot_pair(
    violin_plot_list[[one_gene]],
    plot_dirs$violin,
    paste0(
      sprintf("%02d", match(one_gene, genes_use)),
      "_",
      safe_filename(one_gene),
      "_lineage_condition_violin"
    ),
    width = max(9, length(lineage_levels) * 0.95 + 3),
    height = 5.8
  )
}

p_violin_overview <- ggplot2::ggplot(expression_long,
    ggplot2::aes(lineage, expression, fill = condition,
                 group = interaction(lineage, condition))) +
  ggplot2::geom_violin(position = ggplot2::position_dodge(width = 0.8),
    scale = "width", trim = TRUE, linewidth = 0.23, colour = "#475563", width = 0.75) +
  ggplot2::stat_summary(fun = median, geom = "point",
    position = ggplot2::position_dodge(width = 0.8), size = 0.65, colour = "#263442") +
  ggplot2::facet_wrap(ggplot2::vars(gene_display), ncol = 2, scales = "free_y") +
  ggplot2::scale_fill_manual(values = condition_colors, labels = density_labels) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.07))) +
  ggplot2::labs(x = NULL, y = "RNA log-normalized expression", fill = "Density") +
  ggplot2::theme_bw(base_size = 7) +
  ggplot2::theme(panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(fill = NA, colour = "#333333", linewidth = 0.35),
    strip.background = ggplot2::element_rect(fill = "#F1F3F5", colour = NA),
    strip.text = ggplot2::element_text(face = "italic", size = 7),
    axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 6),
    legend.position = "bottom", plot.margin = ggplot2::margin(5, 6, 5, 6))
save_plot_pair(p_violin_overview, plot_dirs$violin,
  "00_four_genes_lineage_condition_violin_overview",
  width = 175 / 25.4, height = 151 / 25.4)

#### 11.推荐补充：表达比例与平均表达DotPlot ####
expression_summary <- expression_long |>
  dplyr::group_by(gene, gene_display, lineage, condition) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    avg_expression = mean(expression, na.rm = TRUE),
    median_expression = stats::median(expression, na.rm = TRUE),
    pct_expressed = mean(expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  ) |>
  dplyr::group_by(gene) |>
  dplyr::mutate(
    avg_expression_scaled = scale_within_gene(avg_expression)
  ) |>
  dplyr::ungroup()

write.csv(
  expression_summary,
  file.path(
    plot_dirs$table,
    "02_gene_expression_summary_by_lineage_condition.csv"
  ),
  row.names = FALSE
)

cell_number_summary <- umap_df |>
  dplyr::count(condition, lineage, name = "n_cells") |>
  tidyr::complete(
    condition,
    lineage,
    fill = list(n_cells = 0)
  )

write.csv(
  cell_number_summary,
  file.path(
    plot_dirs$table,
    "03_cell_number_by_lineage_condition.csv"
  ),
  row.names = FALSE
)

p_dotplot <- expression_summary |>
  dplyr::mutate(
    lineage_plot = factor(
      as.character(lineage),
      levels = rev(lineage_levels)
    ),
    gene_plot = factor(
      as.character(gene_display),
      levels = gene_display_levels
    )
  ) |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = gene_plot,
      y = lineage_plot,
      size = pct_expressed,
      color = avg_expression_scaled
    )
  ) +
  ggplot2::geom_point() +
  ggplot2::facet_grid(
    cols = ggplot2::vars(condition),
    labeller = ggplot2::labeller(condition = ggplot2::as_labeller(density_labels))
  ) +
  ggplot2::scale_size(
    range = c(0, 7),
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
    name = "Average expression\nscaled within gene"
  ) +
  ggplot2::labs(
    x = NULL,
    y = NULL,
    title = "Candidate-gene summary by HF lineage and condition"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    ),
    strip.background = ggplot2::element_rect(
      fill = "grey96",
      color = "grey72"
    ),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 12
    ),
    panel.grid.major = ggplot2::element_line(
      linewidth = 0.22,
      color = "grey90"
    ),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "right"
  )

save_plot_pair(
  p_dotplot,
  plot_dirs$dotplot,
  "01_four_genes_lineage_condition_DotPlot",
  width = max(10, length(genes_use) * 0.75 + 6),
  height = max(5.5, length(lineage_levels) * 0.48 + 2.8)
)

#### 12.推荐补充：sample级平均表达重复点图 ####
if (sample_col %in% colnames(seu_plot@meta.data)) {
  sample_expression_summary <- expression_long |>
    dplyr::filter(!is.na(sample_id), sample_id != "") |>
    dplyr::group_by(
      gene,
      gene_display,
      lineage,
      condition,
      sample_id
    ) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      avg_expression = mean(expression, na.rm = TRUE),
      median_expression = stats::median(expression, na.rm = TRUE),
      pct_expressed = mean(expression > 0, na.rm = TRUE) * 100,
      .groups = "drop"
    )

  write.csv(
    sample_expression_summary,
    file.path(
      plot_dirs$table,
      "04_gene_expression_summary_by_sample_lineage.csv"
    ),
    row.names = FALSE
  )

  if (make_sample_level_plots) {
    sample_plot_list <- list()

    for (one_gene in genes_use) {
      plot_data <- sample_expression_summary |>
        dplyr::filter(as.character(gene) == one_gene)

      p_sample <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(
          x = lineage,
          y = avg_expression,
          color = condition,
          shape = factor(chartr("XM", "LH", sub("-", "", sample_id, fixed = TRUE)))
        )
      ) +
        ggplot2::geom_point(
          position = ggplot2::position_jitterdodge(
            jitter.width = 0.08,
            jitter.height = 0,
            dodge.width = 0.62
          ),
          size = 2.4,
          alpha = 0.9
        ) +
        ggplot2::stat_summary(
          data = plot_data,
          mapping = ggplot2::aes(
            x = lineage,
            y = avg_expression,
            group = condition,
            color = condition
          ),
          inherit.aes = FALSE,
          fun = mean,
          geom = "crossbar",
          position = ggplot2::position_dodge(width = 0.62),
          width = 0.42,
          linewidth = 0.42,
          show.legend = FALSE
        ) +
        ggplot2::scale_color_manual(
          values = condition_colors, labels = density_labels,
          drop = FALSE
        ) +
        ggplot2::labs(
          title = paste0(one_gene, ": sample-level mean expression"),
          x = NULL,
          y = "Mean RNA log-normalized expression",
          color = "Condition",
          shape = "Sample"
        ) +
        theme_T2(base_size = 11) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(
            angle = 45,
            hjust = 1,
            vjust = 1
          ),
          legend.position = "right"
        )

      sample_plot_list[[one_gene]] <- p_sample

      save_plot_pair(
        p_sample,
        plot_dirs$sample_level,
        paste0(
          sprintf("%02d", match(one_gene, genes_use)),
          "_",
          safe_filename(one_gene),
          "_sample_level_mean_expression"
        ),
        width = max(9.5, length(lineage_levels) * 0.95 + 3.5),
        height = 5.8
      )
    }
  }
} else {
  warning(
    "对象中缺少",
    sample_col,
    "列，已跳过sample级表达汇总和重复点图。"
  )
}

#### 13.保存运行信息 ####
writeLines(
  c(
    paste0("Input RDS: ", hf_rds),
    paste0("UMAP reduction: ", umap_reduction),
    paste0("Annotation column: ", annotation_col),
    paste0("Conditions: ", paste(condition_levels, collapse = ", ")),
    paste0("Matched genes: ", paste(genes_use, collapse = ", ")),
    paste0("Cells used: ", ncol(seu_plot)),
    paste0("Output root: ", plot_root)
  ),
  con = file.path(plot_dirs$table, "00_run_information.txt")
)

message("09.gene_explore完成。")
message("输入对象：", hf_rds)
message("使用注释层级：", annotation_col)
message("匹配到的基因：", paste(genes_use, collapse = ", "))
message("输出目录：", plot_root)
