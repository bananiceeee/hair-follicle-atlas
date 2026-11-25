source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#============================================================
# 01_plot_program_define.R
#
# 用途：
#   绘制第二章 Figure 2 中与 program 定义相关的图：
#   1. DEG-derived programs 的 effect-significance scatter
#   2. DEG-derived programs 的 rank-score 曲线与 top30/50/100/200 截线
#   3. WGCNA-derived programs 的 module membership ranking 图
#   4. WGCNA-derived programs 的 MM_R vs -log10(MM_pvalue) 散点图
#   5. Program size and ID mapping summary
#
# 注意：
#   - 本脚本只读取已生成的 CSV/TSV，不改分析结果
#   - 如果 00_plot_config.R 存在，则优先 source
#   - 所有输出统一保存在 05.figures/Figure2_program_define/
#============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(forcats)
  library(patchwork)
  library(scales)
  library(purrr)
})

#### 00.program_define path and global settings ####

project_dir <- "D:/Desktop/water"

progress_define_dir <- file.path(project_dir, "AROH_thesis_archive/results/program_definition_three_seed")
plot_script_dir <- file.path(project_dir, "AROH_thesis_archive/code/02_bulk_programs")
figure_dir <- file.path(project_dir, "AROH_thesis_archive/figures/Fig1/supplement/01_bulk_definition")
table_dir  <- file.path(project_dir, "AROH_thesis_archive/results/bulk/plot_data_regenerated")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir,  recursive = TRUE, showWarnings = FALSE)

# 如果你已经写了 00_plot_config.R，就优先用
plot_config_file <- "D:/Desktop/water/AROH_thesis_archive/code/00_shared/bulk_plot_config.R"

if (file.exists(plot_config_file)) {
  source(plot_config_file)
} else {
  message("未检测到 00_plot_config.R，使用脚本内部默认绘图参数。")
  
  FIG_WIDTH_SINGLE <- 85 / 25.4
  FIG_WIDTH_DOUBLE <- 180 / 25.4
  FONT_FAMILY <- "Arial"
  BASE_SIZE <- 8
  
  theme_cns <- function(base_size = BASE_SIZE,
                        base_family = FONT_FAMILY) {
    theme_classic(base_size = base_size, base_family = base_family) +
      theme(
        axis.title = element_text(size = base_size, colour = "black"),
        axis.text = element_text(size = base_size - 1, colour = "black"),
        plot.title = element_text(size = base_size + 1, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = base_size - 0.5, colour = "black"),
        legend.title = element_text(size = base_size - 1),
        legend.text = element_text(size = base_size - 1),
        strip.background = element_blank(),
        strip.text = element_text(size = base_size, face = "bold"),
        axis.line = element_line(linewidth = 0.35, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        plot.margin = margin(5, 5, 5, 5)
      )
  }
  
  save_figure <- function(plot, filename, width, height, dpi = 600, bg = "white") {
    dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
    paper_ggsave(
      filename = filename,
      plot = plot,
      width = width,
      height = height,
      units = "in",
      dpi = dpi,
      bg = bg,
      limitsize = FALSE
    )
  }
}

# 固定配色
deg_dir_colors <- c(
  "High-CHD up" = "#C44E52",
  "Low-CHD up"  = "#4C72B0"
)

wgcna_module_colors <- c(
  "CHD-positive darkgreen" = "#DD8452",
  "CHD-negative magenta"   = "#55A868"
)

# topN 嵌套层级配色
tier_colors <- c(
  "Top 1-30"    = "#B2182B",
  "Top 31-50"   = "#D6604D",
  "Top 51-100"  = "#F4A582",
  "Top 101-200" = "#FDDBC7",
  "Others"      = "grey82"
)

deg_tier_fill_colors <- c(
  "Low Top 1-30"    = "#2166AC",
  "Low Top 31-50"   = "#4393C3",
  "Low Top 51-100"  = "#92C5DE",
  "Low Top 101-200" = "#D1E5F0",
  "High Top 1-30"   = "#B2182B",
  "High Top 31-50"  = "#D6604D",
  "High Top 51-100" = "#F4A582",
  "High Top 101-200"= "#FDDBC7"
)

wgcna_tier_fill_colors <- c(
  "Negative Top 1-30"    = "#8E0152",
  "Negative Top 31-50"   = "#C51B7D",
  "Negative Top 51-100"  = "#DE77AE",
  "Negative Top 101-200" = "#F1B6DA",
  "Positive Top 1-30"    = "#1B7837",
  "Positive Top 31-50"   = "#5AAE61",
  "Positive Top 51-100"  = "#A6DBA0",
  "Positive Top 101-200" = "#D9F0D3"
)

wgcna_direction_colors <- c(
  "CHD-negative magenta"   = "#8E0152",
  "CHD-positive darkgreen" = "#1B7837"
)

# 为两类 DEG 提供更浅背景色
deg_bg_colors <- c(
  "High-CHD up" = alpha("#C44E52", 0.25),
  "Low-CHD up"  = alpha("#4C72B0", 0.25)
)

# topN 阈值
top_breaks <- c(30, 50, 100, 200)

#### 00.program_define helper functions ####

assign_tier <- function(rank_vec) {
  case_when(
    rank_vec <= 30  ~ "Top 1-30",
    rank_vec <= 50  ~ "Top 31-50",
    rank_vec <= 100 ~ "Top 51-100",
    rank_vec <= 200 ~ "Top 101-200",
    TRUE            ~ "Others"
  ) %>%
    factor(levels = c("Top 1-30", "Top 31-50", "Top 51-100", "Top 101-200", "Others"))
}

add_rank_info <- function(df, gene_col = "Gene.symbol", descending_score_col) {
  df %>%
    dplyr::arrange(desc(.data[[descending_score_col]])) %>%
    dplyr::mutate(
      rank = row_number(),
      tier = assign_tier(rank)
    )
}

read_if_exists <- function(path) {
  if (!file.exists(path)) {
    stop("文件不存在：", path)
  }
  readr::read_csv(path, show_col_types = FALSE)
}

make_top_label_df <- function(df, n_label = 10, score_col, gene_col = "Gene.symbol") {
  df %>%
    dplyr::arrange(desc(.data[[score_col]])) %>%
    slice_head(n = n_label) %>%
    dplyr::filter(!is.na(.data[[gene_col]]), .data[[gene_col]] != "")
}

extract_gene_vector_from_file <- function(path) {
  ext <- tolower(tools::file_ext(path))
  
  dat <- tryCatch({
    if (ext == "csv") {
      readr::read_csv(path, show_col_types = FALSE)
    } else if (ext %in% c("tsv", "txt")) {
      readr::read_tsv(path, show_col_types = FALSE, col_names = TRUE)
    } else {
      NULL
    }
  }, error = function(e) NULL)
  
  if (is.null(dat)) {
    lines <- tryCatch(readr::read_lines(path), error = function(e) character())
    lines <- stringr::str_trim(lines)
    lines <- lines[lines != ""]
    lines <- lines[!grepl("^#", lines)]
    lines <- lines[!lines %in% c("Gene.symbol", "Gene", "gene", "symbol")]
    return(unique(lines))
  }
  
  gene_cols <- intersect(
    names(dat),
    c("Gene.symbol", "Gene", "gene", "symbol", "gene_symbol", "V1")
  )
  
  if (length(gene_cols) == 0) {
    if (ncol(dat) >= 1) {
      genes <- as.character(dat[[1]])
    } else {
      genes <- character()
    }
  } else {
    genes <- as.character(dat[[gene_cols[1]]])
  }
  
  genes <- unique(genes)
  genes <- genes[!is.na(genes)]
  genes <- genes[genes != ""]
  genes <- genes[!genes %in% c("Gene.symbol", "Gene", "gene", "symbol")]
  
  return(genes)
}

# 给排名图添加 topN 截线
add_top_cut_lines <- function() {
  geom_vline(
    xintercept = top_breaks,
    linetype = "dashed",
    linewidth = 0.35,
    colour = "grey45"
  )
}

top_cut_label_df <- tibble(
  rank = top_breaks,
  label = paste0("top", top_breaks)
)

# 统一主题微调
theme_program <- function() {
  theme_cns() +
    theme(
      legend.position = "right",
      panel.grid = element_blank()
    )
}


# 数字标注热图的统一风格：
# 蓝-白-红连续色阶、细边框、方格内显示数值。
heatmap_diverging_colors <- c(
  low = "#6BAED6",
  mid = "#F7F7F7",
  high = "#D6604D"
)

heatmap_number_colour <- function(x, low_cut = 0.18, high_cut = 0.82) {
  ifelse(
    is.na(x),
    "grey50",
    ifelse(x <= low_cut | x >= high_cut, "white", "black")
  )
}

theme_number_heatmap <- function() {
  theme_cns() +
    theme(
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = BASE_SIZE
      ),
      legend.position = "bottom",
      legend.key.width = grid::unit(18, "mm"),
      legend.key.height = grid::unit(2.5, "mm"),
      plot.margin = margin(5, 5, 5, 5)
    )
}

#### 01.program_define read input tables ####

# DEG
deg_up_file <- file.path(
  progress_define_dir,
  "DEGup/tables/HighCHD_DEGup_ranked_symbol.csv"
)

deg_down_file <- file.path(
  progress_define_dir,
  "DEGdown/tables/LowCHD_DEGdown_ranked_symbol.csv"
)

# WGCNA
wgcna_pos_file <- file.path(
  progress_define_dir,
  "WGCNAdarkgreen/tables/CHDpos_WGCNAdarkgreen_ranked_by_absMM_symbol.csv"
)

wgcna_neg_file <- file.path(
  progress_define_dir,
  "WGCNAmagenta/tables/CHDneg_WGCNAmagenta_ranked_by_absMM_symbol.csv"
)

# summary
mapping_summary_file <- file.path(
  progress_define_dir,
  "00.shared_functions/id_mapping_summary_release115.csv"
)

program_summary_file <- file.path(
  progress_define_dir,
  "00.shared_functions/program_definition_summary.csv"
)

gene_set_index_file <- file.path(
  progress_define_dir,
  "00.shared_functions/all_fixed_gene_set_index.csv"
)

deg_up   <- read_if_exists(deg_up_file)
deg_down <- read_if_exists(deg_down_file)

wgcna_pos <- read_if_exists(wgcna_pos_file)
wgcna_neg <- read_if_exists(wgcna_neg_file)

mapping_summary <- read_if_exists(mapping_summary_file)
program_summary <- read_if_exists(program_summary_file)
gene_set_index  <- read_if_exists(gene_set_index_file)

# 统一基本信息
deg_up <- deg_up %>%
  dplyr::mutate(direction = factor("High-CHD up",
                            levels = c("Low-CHD up", "High-CHD up"))) %>%
  add_rank_info(descending_score_col = "rank_score")

deg_down <- deg_down %>%
  dplyr::mutate(direction = factor("Low-CHD up",
                            levels = c("Low-CHD up", "High-CHD up"))) %>%
  add_rank_info(descending_score_col = "rank_score")

wgcna_pos <- wgcna_pos %>%
  dplyr::mutate(module_group = "CHD-positive darkgreen") %>%
  add_rank_info(descending_score_col = "abs_MM_R")

wgcna_neg <- wgcna_neg %>%
  dplyr::mutate(module_group = "CHD-negative magenta") %>%
  add_rank_info(descending_score_col = "abs_MM_R")

# 供后续汇总
deg_all <- bind_rows(deg_up, deg_down) %>%
  dplyr::mutate(
    direction = factor(direction, levels = c("Low-CHD up", "High-CHD up")),
    tier_fill = case_when(
      direction == "Low-CHD up"  & tier == "Top 1-30"    ~ "Low Top 1-30",
      direction == "Low-CHD up"  & tier == "Top 31-50"   ~ "Low Top 31-50",
      direction == "Low-CHD up"  & tier == "Top 51-100"  ~ "Low Top 51-100",
      direction == "Low-CHD up"  & tier == "Top 101-200" ~ "Low Top 101-200",
      direction == "High-CHD up" & tier == "Top 1-30"    ~ "High Top 1-30",
      direction == "High-CHD up" & tier == "Top 31-50"   ~ "High Top 31-50",
      direction == "High-CHD up" & tier == "Top 51-100"  ~ "High Top 51-100",
      direction == "High-CHD up" & tier == "Top 101-200" ~ "High Top 101-200",
      TRUE ~ NA_character_
    )
  )
wgcna_all <- bind_rows(wgcna_pos, wgcna_neg) %>%
  dplyr::mutate(
    module_group = factor(
      module_group,
      levels = c(
        "CHD-negative magenta",
        "CHD-positive darkgreen"
      )
    ),
    tier_fill = case_when(
      module_group == "CHD-negative magenta" &
        tier == "Top 1-30" ~ "Negative Top 1-30",
      
      module_group == "CHD-negative magenta" &
        tier == "Top 31-50" ~ "Negative Top 31-50",
      
      module_group == "CHD-negative magenta" &
        tier == "Top 51-100" ~ "Negative Top 51-100",
      
      module_group == "CHD-negative magenta" &
        tier == "Top 101-200" ~ "Negative Top 101-200",
      
      module_group == "CHD-positive darkgreen" &
        tier == "Top 1-30" ~ "Positive Top 1-30",
      
      module_group == "CHD-positive darkgreen" &
        tier == "Top 31-50" ~ "Positive Top 31-50",
      
      module_group == "CHD-positive darkgreen" &
        tier == "Top 51-100" ~ "Positive Top 51-100",
      
      module_group == "CHD-positive darkgreen" &
        tier == "Top 101-200" ~ "Positive Top 101-200",
      
      TRUE ~ NA_character_
    )
  )

# 导出一个绘图用的总表，方便你后续查
write.csv(deg_all,
          file.path(table_dir, "plot_input_DEG_ranked_combined.csv"),
          row.names = FALSE)

write.csv(wgcna_all,
          file.path(table_dir, "plot_input_WGCNA_ranked_combined.csv"),
          row.names = FALSE)

#### 01.program_define DEG effect-significance scatter (tier color version) ####
# 图：全部 DEG effect-significance scatter
# 用途：展示 DEG-derived programs 的来源与方向，并突出 top30 / top50 / top100 / top200
# 
deg_label_df <- bind_rows(
  make_top_label_df(deg_up,   n_label = 5, score_col = "rank_score"),
  make_top_label_df(deg_down, n_label = 5, score_col = "rank_score")
)

p_deg_scatter_tier <- ggplot() +
  geom_point(
    data = deg_all %>% dplyr::filter(tier == "Others"),
    aes(x = log2FC, y = log10P_value, colour = direction),
    size = 1.2, alpha = 0.35
  ) +
  scale_colour_manual(values = deg_bg_colors, guide = "none") +
  geom_point(
    data = deg_all %>% dplyr::filter(tier != "Others"),
    aes(x = log2FC, y = log10P_value, fill = tier_fill),
    shape = 21, colour = "black", stroke = 0.2, size = 2.3, alpha = 0.95
  ) +
  geom_text_repel(
    data = deg_label_df,
    aes(x = log2FC, y = log10P_value, label = Gene.symbol),
    family = FONT_FAMILY,
    size = 2.3,
    box.padding = 0.25,
    point.padding = 0.15,
    segment.color = "grey50",
    min.segment.length = 0,
    max.overlaps = 100
  ) +
  facet_wrap(~ direction, scales = "free_x", nrow = 1) +
  scale_fill_manual(
    values = deg_tier_fill_colors,
    guide = "none"
  ) +
  labs(
    title = "DEG-derived programs: effect-significance scatter",
    subtitle = "Genes ranked by |log2FC| × -log10(P); Top30 / Top50 / Top100 / Top200 are highlighted by nested rank tiers",
    x = expression(log[2]~fold~change),
    y = expression(-log[10](italic(P)~value)),
    fill = "Rank tier"
  ) +
  theme_program()

save_figure(
  p_deg_scatter_tier,
  file.path(figure_dir, "F2A_DEG_effect_significance_scatter_tier.pdf"),
  width = 5, height = 3
)
save_figure(
  p_deg_scatter_tier,
  file.path(figure_dir, "F2A_DEG_effect_significance_scatter_tier.png"),
  width = 5, height = 3
)


#### 04.program_define WGCNA module-membership ranking ####
# 图：目标 WGCNA 模块中基因按照 |MM_R| 排名
# 用途：展示 top30、top50、top100、top200 的筛选位置
# 说明：
#   - CHD-negative 模块使用蓝色系
#   - CHD-positive 模块使用红色系
#   - 两个模块分别使用独立的 x 轴范围

wgcna_cutoff_df <- wgcna_all %>%
  dplyr::count(module_group, name = "module_size") %>%
  tidyr::crossing(cutoff = top_breaks) %>%
  dplyr::filter(cutoff <= module_size) %>%
  dplyr::mutate(label = paste0("Top", cutoff))

p_wgcna_rank <- ggplot() +
  
  # 全部基因的总体排名趋势
  geom_line(
    data = wgcna_all,
    aes(
      x = rank,
      y = abs_MM_R,
      group = module_group
    ),
    colour = "grey75",
    linewidth = 0.55
  ) +
  
  # Top200 之外的基因
  geom_point(
    data = wgcna_all %>% dplyr::filter(tier == "Others"),
    aes(
      x = rank,
      y = abs_MM_R
    ),
    colour = "grey78",
    size = 1.15,
    alpha = 0.75
  ) +
  
  # Top30 / 50 / 100 / 200
  geom_point(
    data = wgcna_all %>% dplyr::filter(tier != "Others"),
    aes(
      x = rank,
      y = abs_MM_R,
      fill = tier_fill
    ),
    shape = 21,
    colour = "white",
    stroke = 0.15,
    size = 1.9,
    alpha = 0.98
  ) +
  
  # TopN 截线
  geom_vline(
    data = wgcna_cutoff_df,
    aes(xintercept = cutoff),
    inherit.aes = FALSE,
    linetype = "dashed",
    linewidth = 0.35,
    colour = "grey45"
  ) +
  
  # TopN 标签
  geom_text(
    data = wgcna_cutoff_df,
    aes(
      x = cutoff,
      y = Inf,
      label = label
    ),
    inherit.aes = FALSE,
    angle = 90,
    hjust = 1.15,
    vjust = -0.25,
    size = 2.15,
    colour = "grey35",
    family = FONT_FAMILY
  ) +
  
  facet_wrap(
    ~ module_group,
    scales = "free_x",
    nrow = 1
  ) +
  
  scale_fill_manual(
    values = wgcna_tier_fill_colors,
    guide = "none"
  ) +
  
  scale_x_continuous(
    expand = expansion(mult = c(0.01, 0.035))
  ) +
  
  labs(
    title = "WGCNA-derived programs: module membership ranking",
    subtitle = paste0(
      "Genes ranked by |MM",
      "\u1D63",
      "|; darker shades indicate stronger module membership"
    ),
    x = "Rank within module",
    y = expression("|MM"["R"]*"|")
  ) +
  
  theme_program() +
  theme(
    strip.text = element_text(
      face = "bold",
      size = BASE_SIZE + 1
    ),
    legend.position = "none"
  )

# 保存图片
save_figure(
  p_wgcna_rank,
  file.path(
    figure_dir,
    "F2D_WGCNA_module_membership_ranking.pdf"
  ),
  width = 5,
  height = 3
)

save_figure(
  p_wgcna_rank,
  file.path(
    figure_dir,
    "F2D_WGCNA_module_membership_ranking.png"
  ),
  width = 5.5,
  height = 2.5,
  dpi = 600
)

#### 05.program_define WGCNA top hub genes ####
# 图：两个目标模块中 |MM_R| 最高的 hub genes
# 用途：展示构成 WGCNA-derived programs 的代表性核心基因

# 暂时用不上，但是先保留
# n_hub_label <- 15
# 
# wgcna_top_hubs <- wgcna_all %>%
#   group_by(module_group) %>%
#   arrange(desc(abs_MM_R), .by_group = TRUE) %>%
#   slice_head(n = n_hub_label) %>%
#   ungroup() %>%
#   mutate(
#     module_group = factor(
#       module_group,
#       levels = c(
#         "CHD-negative magenta",
#         "CHD-positive darkgreen"
#       )
#     )
#   )
# 
# # 为两个分面分别控制基因顺序
# wgcna_top_hubs <- wgcna_top_hubs %>%
#   arrange(module_group, abs_MM_R) %>%
#   mutate(
#     gene_plot = factor(
#       paste(module_group, Gene.symbol, sep = "___"),
#       levels = paste(module_group, Gene.symbol, sep = "___")
#     )
#   )
# 
# p_wgcna_hubs <- ggplot(
#   wgcna_top_hubs,
#   aes(
#     x = abs_MM_R,
#     y = gene_plot
#   )
# ) +
#   
#   geom_segment(
#     aes(
#       x = min(abs_MM_R) - 0.015,
#       xend = abs_MM_R,
#       yend = gene_plot,
#       colour = module_group
#     ),
#     linewidth = 0.65,
#     alpha = 0.75
#   ) +
#   
#   geom_point(
#     aes(fill = module_group),
#     shape = 21,
#     colour = "white",
#     stroke = 0.25,
#     size = 3.0
#   ) +
#   
#   facet_wrap(
#     ~ module_group,
#     scales = "free_y",
#     nrow = 1
#   ) +
#   
#   scale_y_discrete(
#     labels = function(x) {
#       sub("^.*___", "", x)
#     }
#   ) +
#   
#   scale_colour_manual(
#     values = wgcna_direction_colors,
#     guide = "none"
#   ) +
#   
#   scale_fill_manual(
#     values = wgcna_direction_colors,
#     guide = "none"
#   ) +
#   
#   scale_x_continuous(
#     expand = expansion(mult = c(0.03, 0.08))
#   ) +
#   
#   labs(
#     title = "Representative hub genes in CHD-associated WGCNA modules",
#     subtitle = paste0(
#       "Top ",
#       n_hub_label,
#       " genes ranked by |MM",
#       "\u1D63",
#       "| within each module"
#     ),
#     x = expression("|MM"["R"]*"|"),
#     y = NULL
#   ) +
#   
#   theme_program() +
#   theme(
#     strip.text = element_text(
#       face = "bold",
#       size = BASE_SIZE + 1
#     ),
#     axis.text.y = element_text(
#       face = "italic",
#       size = BASE_SIZE - 0.5
#     ),
#     panel.spacing.x = unit(1.2, "lines"),
#     legend.position = "none"
#   )
# 
# save_figure(
#   p_wgcna_hubs,
#   file.path(
#     figure_dir,
#     "F2E_WGCNA_representative_hub_genes.pdf"
#   ),
#   width = 7.2,
#   height = 4.7
# )
# 
# save_figure(
#   p_wgcna_hubs,
#   file.path(
#     figure_dir,
#     "F2E_WGCNA_representative_hub_genes.png"
#   ),
#   width = 7.2,
#   height = 4.7
# )
#### 06.program_define program size summary ####
# 图：不同 program 的 all gene 数量
# 用途：展示 DEG / WGCNA / single-gene 候选的基因集规模

program_size_df <- program_summary %>%
  transmute(
    program_name,
    biological_direction,
    n_all_symbol_genes
  ) %>%
  dplyr::mutate(
    program_name = factor(
      program_name,
      levels = c(
        "HighCHD_DEGup",
        "LowCHD_DEGdown",
        "CHDpos_WGCNAdarkgreen",
        "CHDneg_WGCNAmagenta",
        "single_gene_candidates"
      )
    )
  )

program_fill_colors <- c(
  "HighCHD_DEGup" = "#C44E52",
  "LowCHD_DEGdown" = "#4C72B0",
  "CHDpos_WGCNAdarkgreen" = "#DD8452",
  "CHDneg_WGCNAmagenta" = "#55A868",
  "single_gene_candidates" = "#8172B3"
)

p_program_size <- ggplot(program_size_df,
                         aes(x = fct_rev(program_name), y = n_all_symbol_genes, fill = program_name)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.25) +
  geom_text(aes(label = n_all_symbol_genes),
            hjust = -0.15, size = 2.5, family = FONT_FAMILY) +
  scale_fill_manual(values = program_fill_colors, guide = "none") +
  coord_flip(clip = "off") +
  labs(
    title = "Program size summary",
    subtitle = "Number of symbol-level genes retained for each program",
    x = NULL,
    y = "Number of genes"
  ) +
  theme_program() +
  theme(plot.margin = margin(5, 25, 5, 5))

save_figure(
  p_program_size,
  file.path(figure_dir, "F2F_program_size_summary.pdf"),
  width = 4.8, height = 3.6
)
save_figure(
  p_program_size,
  file.path(figure_dir, "F2F_program_size_summary.png"),
  width = 3, height = 3
)

#### 07.program_define ID mapping summary ####
# 图：Table S6 / Table S8 的 ID mapping 情况
# 用途：展示从原始 Ensembl ID 到最终 Gene symbol 的数据整理效果

mapping_long <- mapping_summary %>%
  transmute(
    source_table,
    raw_rows = n_raw_rows,
    mapped_rows = n_mapped_by_release115,
    final_symbol_rows = n_final_symbol_rows,
    unique_final_symbols = n_unique_final_symbols
  ) %>%
  pivot_longer(
    cols = c(raw_rows, mapped_rows, final_symbol_rows, unique_final_symbols),
    names_to = "metric",
    values_to = "value"
  ) %>%
  dplyr::mutate(
    metric = factor(
      metric,
      levels = c("raw_rows", "mapped_rows", "final_symbol_rows", "unique_final_symbols"),
      labels = c("Raw rows", "Mapped by release115", "Rows with final symbol", "Unique final symbols")
    )
  )

mapping_metric_colors <- c(
  "Raw rows" = "grey72",
  "Mapped by release115" = "#4C72B0",
  "Rows with final symbol" = "#55A868",
  "Unique final symbols" = "#C44E52"
)

p_mapping_summary <- ggplot(mapping_long,
                            aes(x = metric, y = value, fill = metric)) +
  geom_col(width = 0.72, colour = "black", linewidth = 0.22) +
  geom_text(aes(label = value),
            vjust = -0.2, size = 2.4, family = FONT_FAMILY) +
  facet_wrap(~ source_table, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = mapping_metric_colors, guide = "none") +
  labs(
    title = "ID mapping summary",
    subtitle = "From raw table rows to release115-mapped and final symbol-level entries",
    x = NULL,
    y = "Count"
  ) +
  theme_program() +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1)
  )

save_figure(
  p_mapping_summary,
  file.path(figure_dir, "F2G_ID_mapping_summary.pdf"),
  width = 7.0, height = 3.4
)
save_figure(
  p_mapping_summary,
  file.path(figure_dir, "F2G_ID_mapping_summary.png"),
  width = 7.0, height = 3.4
)

#### 08.program_define topN file summary ####
# 图：不同 program 已输出哪些 topN gene set
# 用途：方便检查 gene set 索引，并为后续映射选择主分析集合

topN_summary_df <- gene_set_index %>%
  dplyr::mutate(
    top_class = case_when(
      str_detect(gene_set_name, "top30")  ~ "Top30",
      str_detect(gene_set_name, "top50")  ~ "Top50",
      str_detect(gene_set_name, "top100") ~ "Top100",
      str_detect(gene_set_name, "top200") ~ "Top200",
      str_detect(gene_set_name, "_all_")  ~ "All",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::filter(top_class %in% c("All", "Top30", "Top50", "Top100", "Top200")) %>%
  dplyr::count(program_folder, top_class)

# 变成 presence/absence
topN_presence <- topN_summary_df %>%
  dplyr::mutate(present = 1) %>%
  complete(program_folder, top_class = c("All", "Top30", "Top50", "Top100", "Top200"),
           fill = list(n = 0, present = 0))

p_topN_presence <- ggplot(topN_presence,
                          aes(x = top_class, y = fct_rev(program_folder), fill = factor(present))) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(present == 1, "✓", "")),
            family = FONT_FAMILY, size = 4, colour = "black") +
  scale_fill_manual(values = c("0" = "grey92", "1" = "#8ABEB7"), guide = "none") +
  labs(
    title = "Exported gene-set index summary",
    subtitle = "Presence/absence of all/top30/top50/top100/top200 files for each program folder",
    x = NULL,
    y = NULL
  ) +
  theme_program()

save_figure(
  p_topN_presence,
  file.path(figure_dir, "F2H_gene_set_index_summary.pdf"),
  width = 5.8, height = 3.4
)
save_figure(
  p_topN_presence,
  file.path(figure_dir, "F2H_gene_set_index_summary.png"),
  width = 5.8, height = 3.4
)
# 08没什么用，但是实在可爱，先留着 

#### 09.program_define preview layout ####
# 图：把最核心的几张图先拼一个预览版
# 用途：方便快速看 Figure 2 program define 部分是否协调

# 拼图先手动拼，后续有需要的话再在R里拼。
# 9先不删，先保留

# p_preview <- (p_deg_scatter_tier | p_deg_rank_curve) /
#   (p_wgcna_rank | p_wgcna_scatter) /
#   (p_program_size | p_mapping_summary) +
#   plot_annotation(
#     title = "Preview: program definition figures",
#     theme = theme(plot.title = element_text(family = FONT_FAMILY, face = "bold", size = 10))
#   )
# 
# save_figure(
#   p_preview,
#   file.path(figure_dir, "F2_preview_program_define_layout.pdf"),
#   width = 11.0, height = 10.0
# )
# save_figure(
#   p_preview,
#   file.path(figure_dir, "F2_preview_program_define_layout.png"),
#   width = 11.0, height = 10.0
# )

#### 10.program_define seed gene evidence matrix ####
# 图：seed gene 的证据矩阵
# 用途：展示用于 metagene 构建的 seed genes 是否得到 DEG / WGCNA 结果支持
# 说明：
#   - seed genes 与冻结分析脚本
#     01_make_fixed_gene_sets_from_TableS6_TableS8.R 保持一致
#   - 实心点表示该 seed gene 出现在相应 program 中
#   - 空心点表示未出现在相应 program 中

# 1. 与冻结分析脚本保持一致的 seed gene 列表
single_genes <- c("ATP6V1B1", "GJA1", "GPRC5D")

seed_gene_vec <- unique(single_genes)

# 检查是否存在重复或缺失值
if (anyDuplicated(seed_gene_vec) > 0) {
  warning("single_genes 中存在重复基因，已自动去重。")
  seed_gene_vec <- unique(seed_gene_vec)
}

seed_gene_vec <- seed_gene_vec[
  !is.na(seed_gene_vec) &
    seed_gene_vec != ""
]

message("Seed genes used for evidence matrix: ", length(seed_gene_vec))
print(seed_gene_vec)

# 2. 定义 DEG / WGCNA 证据集合
# 这里使用 top200，与前面 program 定义图保持一致
high_deg_top_genes <- deg_up %>%
  dplyr::filter(rank <= 200) %>%
  pull(Gene.symbol) %>%
  unique()

low_deg_top_genes <- deg_down %>%
  dplyr::filter(rank <= 200) %>%
  pull(Gene.symbol) %>%
  unique()

chdpos_wgcna_genes <- wgcna_pos %>%
  dplyr::filter(rank <= 200) %>%
  pull(Gene.symbol) %>%
  unique()

chdneg_wgcna_genes <- wgcna_neg %>%
  dplyr::filter(rank <= 200) %>%
  pull(Gene.symbol) %>%
  unique()

# 3. 构建 seed gene evidence 表
seed_evidence_df <- tibble(
  gene = seed_gene_vec
) %>%
  dplyr::mutate(
    `High-CHD DEG` = gene %in% high_deg_top_genes,
    `Low-CHD DEG` = gene %in% low_deg_top_genes,
    `CHD-positive WGCNA` = gene %in% chdpos_wgcna_genes,
    `CHD-negative WGCNA` = gene %in% chdneg_wgcna_genes
  ) %>%
  dplyr::mutate(
    evidence_count = rowSums(
      across(
        c(
          `High-CHD DEG`,
          `Low-CHD DEG`,
          `CHD-positive WGCNA`,
          `CHD-negative WGCNA`
        )
      )
    )
  ) %>%
  dplyr::arrange(desc(evidence_count), gene)

# 保存矩阵数据，便于核查
write.csv(
  seed_evidence_df,
  file.path(
    table_dir,
    "seed_gene_DEG_WGCNA_evidence_matrix.csv"
  ),
  row.names = FALSE
)

# 4. 转成长表
seed_evidence_long <- seed_evidence_df %>%
  pivot_longer(
    cols = c(
      `High-CHD DEG`,
      `Low-CHD DEG`,
      `CHD-positive WGCNA`,
      `CHD-negative WGCNA`
    ),
    names_to = "evidence",
    values_to = "present"
  ) %>%
  dplyr::mutate(
    evidence = factor(
      evidence,
      levels = c(
        "Low-CHD DEG",
        "High-CHD DEG",
        "CHD-negative WGCNA",
        "CHD-positive WGCNA"
      )
    ),
    gene = factor(
      gene,
      levels = rev(seed_evidence_df$gene)
    )
  )

seed_evidence_fill_colors <- c(
  "Low-CHD DEG" = "#4C72B0",
  "High-CHD DEG" = "#C44E52",
  "CHD-negative WGCNA" = "#C51B7D",
  "CHD-positive WGCNA" = "#1B7837"
)

# 5. 绘制 seed gene evidence matrix
p_seed_evidence <- ggplot(
  seed_evidence_long,
  aes(x = evidence, y = gene)
) +
  geom_point(
    data = seed_evidence_long %>% dplyr::filter(!present),
    shape = 1,
    size = 1.8,
    stroke = 0.3,
    colour = "grey82"
  ) +
  geom_point(
    data = seed_evidence_long %>% dplyr::filter(present),
    aes(fill = evidence),
    shape = 21,
    size = 2.6,
    stroke = 0.22,
    colour = "black"
  ) +
  scale_fill_manual(
    values = seed_evidence_fill_colors,
    guide = "none"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_program() +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    ),
    axis.text.y = element_text(
      face = "italic"
    ),
    panel.grid.major = element_line(
      colour = "grey92",
      linewidth = 0.25
    ),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

# 6. 保存图片
save_figure(
  p_seed_evidence,
  file.path(
    figure_dir,
    "F2E_seed_gene_evidence_matrix.pdf"
  ),
  width = 3.5,
  height = 2.5
)

save_figure(
  p_seed_evidence,
  file.path(
    figure_dir,
    "F2E_seed_gene_evidence_matrix.png"
  ),
  width = 3.5,
  height = 2.5,
  dpi = 600
)

# Compact QC layouts use explicit final dimensions and readable type.
save_metagene_figure <- function(plot, filename, width, height, dpi = 600, bg = "white") {
  number <- substr(basename(filename), 1, 2)
  # Author selection: retain 11 and 13; send other diagnostics to the holding folder.
  if (number %in% c("12", "14", "15", "16")) {
    filename <- file.path(dirname(filename), "暂不使用", basename(filename))
  }
  dimensions <- list("11" = c(110, 62), "12" = c(170, 100),
    "13" = c(155, 65), "14" = c(175, 88),
    "15" = c(170, 95), "16" = c(175, 100))
  titles <- c("11" = "Seed detection across bulk contexts",
    "12" = "Metagene member stability after sample omission",
    "13" = "Correlation-rank stability after sample omission",
    "14" = "Metagene member overlap between contexts",
    "15" = "High-CHD and Low-CHD correlation concordance",
    "16" = "High-CHD and Low-CHD correlation-change classes")
  plot <- plot + labs(title = titles[[number]], subtitle = NULL) +
    theme(text = element_text(family = FONT_FAMILY, size = 8),
      axis.text = element_text(size = 8, colour = "#222222"),
      axis.text.y = element_text(size = 8, face = "italic"),
      axis.title = element_text(size = 8),
      strip.text = element_text(size = 8, face = "bold"),
      strip.text.y = element_text(angle = 0),
      plot.title = element_text(size = 9, face = "bold", hjust = 0),
      legend.title = element_text(size = 7), legend.text = element_text(size = 7),
      panel.spacing = grid::unit(3, "mm"),
      plot.margin = margin(6, 8, 6, 6))
  for (i in seq_along(plot$layers)) {
    if (inherits(plot$layers[[i]]$geom, "GeomText")) {
      plot$layers[[i]]$aes_params$size <- 8 / 2.845
    }
  }
  if (number %in% c("11", "12", "13", "14")) {
    plot <- plot + labs(x = NULL, y = NULL) +
      guides(fill = guide_colourbar(title.position = "top", title.hjust = 0,
        barwidth = grid::unit(50, "mm"), barheight = grid::unit(3, "mm")))
  }
  if (number == "13") {
    plot <- plot + scale_x_discrete(expand = expansion(add = 0),
      labels = c("Leave-one-out" = "Leave-one-\nout", "Leave-two-out" = "Leave-two-\nout"))
  }
  if (number == "14") {
    plot <- plot + scale_x_discrete(expand = expansion(add = 0),
      labels = c("All vs High-CHD" = "All vs\nHigh-CHD",
        "All vs Low-CHD" = "All vs\nLow-CHD",
        "High-CHD vs Low-CHD" = "High-CHD vs\nLow-CHD")) +
      theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
  }
  if (number == "15") {
    plot <- plot + labs(x = "Spearman correlation of High-CHD and Low-CHD rho values") +
      theme(legend.position = "right", legend.box = "vertical") +
      scale_size_continuous(range = c(2, 4), breaks = c(0.4, 0.5), name = "Median |delta rho|") +
      guides(size = guide_legend(ncol = 1), fill = guide_colourbar(
        title.position = "top", barwidth = grid::unit(3, "mm"), barheight = grid::unit(23, "mm")))
  }
  if (number == "16") {
    plot <- plot + scale_x_continuous(breaks = c(0, 5000, 10000),
      labels = c("0", "5,000", "10,000"), expand = expansion(mult = c(0.02, 0.08))) +
      guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
      theme(legend.position = "bottom", legend.box = "vertical")
  }
  dimensions <- dimensions[[number]] / 25.4
  save_figure(plot, filename, width = dimensions[1], height = dimensions[2], dpi = dpi, bg = bg)
}

#### 11.program_define metagene paths and input tables ####
# 图组用途：
#   读取 seed gene-centered metagene 的完整样本、子采样稳定性和网络重塑结果。
#   本节只读取既有 CSV/TSV，不重新计算相关性。

metagene_dir <- file.path(
  progress_define_dir,
  "seed_gene_to_metagene"
)

metagene_table_dir <- file.path(metagene_dir, "tables")
metagene_stability_dir <- file.path(metagene_table_dir, "stability")
metagene_rewiring_dir <- file.path(metagene_table_dir, "rewiring")
metagene_gene_set_dir <- file.path(metagene_dir, "gene_sets")

metagene_figure_dir <- file.path(project_dir, "AROH_thesis_archive/figures/Fig1/supplement/02_metagene_QC")
dir.create(metagene_figure_dir, recursive = TRUE, showWarnings = FALSE)

metagene_result_table_dir <- file.path(
  table_dir,
  "metagene"
)
dir.create(metagene_result_table_dir, recursive = TRUE, showWarnings = FALSE)

seed_context_qc_file <- file.path(
  metagene_table_dir,
  "seed_gene_context_QC.csv"
)

metagene_index_file <- file.path(
  metagene_table_dir,
  "metagene_gene_set_index.csv"
)

full_cor_long_file <- file.path(
  metagene_table_dir,
  "all_seed_context_full_correlations_long.csv"
)

stability_summary_file <- file.path(
  metagene_stability_dir,
  "metagene_subsample_metrics_summary.csv"
)

stability_long_file <- file.path(
  metagene_stability_dir,
  "metagene_subsample_metrics_long.csv"
)

inclusion_frequency_file <- file.path(
  metagene_stability_dir,
  "metagene_gene_inclusion_frequency.csv"
)

rewiring_all_file <- file.path(
  metagene_table_dir,
  "all_seed_High_vs_Low_correlation_rewiring.csv"
)

delta_stability_file <- file.path(
  metagene_rewiring_dir,
  "all_seed_rewiring_stability.csv"
)

metagene_required_files <- c(
  seed_context_qc_file,
  metagene_index_file,
  full_cor_long_file,
  stability_summary_file,
  inclusion_frequency_file,
  rewiring_all_file,
  delta_stability_file
)

missing_metagene_files <- metagene_required_files[
  !file.exists(metagene_required_files)
]

if (length(missing_metagene_files) > 0) {
  stop(
    "以下 metagene 输入文件不存在：\n",
    paste(missing_metagene_files, collapse = "\n")
  )
}

seed_context_qc <- readr::read_csv(
  seed_context_qc_file,
  show_col_types = FALSE
)

metagene_index <- readr::read_csv(
  metagene_index_file,
  show_col_types = FALSE
)

full_cor_long <- readr::read_csv(
  full_cor_long_file,
  show_col_types = FALSE
)

metagene_stability <- readr::read_csv(
  stability_summary_file,
  show_col_types = FALSE
)

metagene_inclusion <- readr::read_csv(
  inclusion_frequency_file,
  show_col_types = FALSE
)

rewiring_all <- readr::read_csv(
  rewiring_all_file,
  show_col_types = FALSE
)

delta_stability <- readr::read_csv(
  delta_stability_file,
  show_col_types = FALSE
)

# 保留分析脚本中的 seed 顺序；若当前绘图脚本没有覆盖全部 seed，
# 自动使用结果表中的顺序。
metagene_seed_order <- c("ATP6V1B1", "GJA1", "GPRC5D")
stopifnot(all(metagene_seed_order %in% metagene_index$seed_gene))
for (table_name in c("seed_context_qc", "metagene_index", "full_cor_long",
                     "metagene_stability", "metagene_inclusion", "rewiring_all", "delta_stability")) {
  one_table <- get(table_name)
  assign(table_name, one_table[one_table$seed_gene %in% metagene_seed_order, ])
}

message(
  "Metagene seed genes detected: ",
  length(metagene_seed_order)
)

#### 12.program_define metagene QC overview ####
# 图：seed gene 在 All / HighCHD / LowCHD context 中的表达与相关性可计算性
# 用途：
#   这是质量控制图，建议放补充图或论文附录，不作为主结论图。
#   重点检查：
#   1. correlation_calculable 是否全部为 TRUE；
#   2. detection rate 是否过低；
#   3. seed 在某一 context 中是否几乎没有表达变异。

seed_qc_plot_df <- seed_context_qc %>%
  dplyr::mutate(
    context = factor(
      context,
      levels = c("All", "HighCHD", "LowCHD")
    ),
    seed_gene = factor(
      seed_gene,
      levels = rev(metagene_seed_order)
    ),
    correlation_status = if_else(
      correlation_calculable,
      "Calculable",
      "Not calculable"
    )
  )

seed_qc_plot_df <- seed_qc_plot_df %>%
  dplyr::mutate(
    value_label = if_else(
      is.na(detection_rate_fpkm_gt_0),
      "NA",
      sprintf("%.2f", detection_rate_fpkm_gt_0)
    ),
    label_colour = heatmap_number_colour(
      detection_rate_fpkm_gt_0
    )
  )

p_seed_qc_detection <- ggplot(
  seed_qc_plot_df,
  aes(
    x = context,
    y = seed_gene,
    fill = detection_rate_fpkm_gt_0
  )
) +
  geom_tile(
    colour = "grey45",
    linewidth = 0.28,
    width = 0.96,
    height = 0.96
  ) +
  geom_text(
    aes(
      label = value_label,
      colour = label_colour
    ),
    family = FONT_FAMILY,
    size = 2.05,
    fontface = "plain"
  ) +
  geom_point(
    data = seed_qc_plot_df %>%
      dplyr::filter(!correlation_calculable),
    shape = 4,
    size = 2.8,
    stroke = 0.75,
    colour = "black",
    inherit.aes = FALSE,
    aes(x = context, y = seed_gene)
  ) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = heatmap_diverging_colors["low"],
    mid = heatmap_diverging_colors["mid"],
    high = heatmap_diverging_colors["high"],
    midpoint = 0.5,
    limits = c(0, 1),
    oob = scales::squish,
    name = "Detection rate"
  ) +
  scale_x_discrete(
    expand = expansion(add = 0)
  ) +
  scale_y_discrete(
    expand = expansion(add = 0)
  ) +
  labs(
    title = "Seed-gene expression quality across bulk contexts",
    subtitle = "Values show the fraction of samples with FPKM > 0; crosses indicate non-calculable correlations"
  ) +
  theme_number_heatmap() +
  theme(
    axis.text.y = element_text(
      face = "italic",
      size = BASE_SIZE - 0.5
    ),
    axis.text.x = element_text(
      size = BASE_SIZE - 0.5
    )
  )

save_metagene_figure(
  p_seed_qc_detection,
  file.path(
    metagene_figure_dir,
    "11_seed_gene_context_detection_QC.pdf"
  ),
  width = 4.8,
  height = 7.0
)

save_metagene_figure(
  p_seed_qc_detection,
  file.path(
    metagene_figure_dir,
    "11_seed_gene_context_detection_QC.png"
  ),
  width = 4.8,
  height = 7.0
)

#### 13.program_define metagene subsampling stability heatmap ####
# 图：leave-one-out / leave-two-out 后，top30 / top50 / top100 metagene
#     与完整样本 metagene 的 Jaccard 相似度。
# 用途：
#   这是 metagene 构建部分最重要的稳定性图。
#   建议正文展示 median Jaccard（排除 seed gene），
#   全基因 rho 排名稳定性可作为补充图。

stability_plot_df <- metagene_stability %>%
  dplyr::mutate(
    context = factor(
      context,
      levels = c("HighCHD", "LowCHD"),
      labels = c("High-CHD", "Low-CHD")
    ),
    subsampling_scheme = factor(
      subsampling_scheme,
      levels = c("leave1", "leave2"),
      labels = c("Leave-one-out", "Leave-two-out")
    ),
    top_n = factor(
      top_n,
      levels = c(30, 50, 100),
      labels = c("Top30", "Top50", "Top100")
    ),
    seed_gene = factor(
      seed_gene,
      levels = rev(metagene_seed_order)
    )
  )

stability_plot_df <- stability_plot_df %>%
  dplyr::mutate(
    jaccard_label = if_else(
      is.na(median_jaccard_excluding_seed),
      "NA",
      sprintf("%.2f", median_jaccard_excluding_seed)
    ),
    jaccard_label_colour = heatmap_number_colour(
      median_jaccard_excluding_seed
    ),
    rank_label = if_else(
      is.na(median_rho_rank_correlation_with_full),
      "NA",
      sprintf("%.2f", median_rho_rank_correlation_with_full)
    ),
    rank_label_colour = heatmap_number_colour(
      median_rho_rank_correlation_with_full
    )
  )

p_metagene_jaccard <- ggplot(
  stability_plot_df,
  aes(
    x = top_n,
    y = seed_gene,
    fill = median_jaccard_excluding_seed
  )
) +
  geom_tile(
    colour = "grey45",
    linewidth = 0.24,
    width = 0.96,
    height = 0.96
  ) +
  geom_text(
    aes(
      label = jaccard_label,
      colour = jaccard_label_colour
    ),
    family = FONT_FAMILY,
    size = 1.85
  ) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = heatmap_diverging_colors["low"],
    mid = heatmap_diverging_colors["mid"],
    high = heatmap_diverging_colors["high"],
    midpoint = 0.5,
    limits = c(0, 1),
    oob = scales::squish,
    name = "Median Jaccard"
  ) +
  facet_grid(
    context ~ subsampling_scheme
  ) +
  scale_x_discrete(
    expand = expansion(add = 0)
  ) +
  scale_y_discrete(
    expand = expansion(add = 0)
  ) +
  labs(
    title = "Subsampling stability of seed gene-centered metagenes",
    subtitle = "Numbers are median Jaccard similarities to the full-sample metagene; the seed gene is excluded"
  ) +
  theme_number_heatmap() +
  theme(
    axis.text.y = element_text(
      face = "italic",
      size = BASE_SIZE - 0.8
    ),
    axis.text.x = element_text(
      size = BASE_SIZE - 0.5
    ),
    panel.spacing = grid::unit(0.75, "lines")
  )

save_metagene_figure(
  p_metagene_jaccard,
  file.path(
    metagene_figure_dir,
    "12_metagene_subsampling_Jaccard_heatmap.pdf"
  ),
  width = 8.6,
  height = 9.2
)

save_metagene_figure(
  p_metagene_jaccard,
  file.path(
    metagene_figure_dir,
    "12_metagene_subsampling_Jaccard_heatmap.png"
  ),
  width = 8.6,
  height = 9.2
)

rank_stability_plot_df <- stability_plot_df %>%
  dplyr::select(
    seed_gene,
    context,
    subsampling_scheme,
    median_rho_rank_correlation_with_full,
    rank_label,
    rank_label_colour
  ) %>%
  distinct()

p_metagene_rank_stability <- ggplot(
  rank_stability_plot_df,
  aes(
    x = subsampling_scheme,
    y = seed_gene,
    fill = median_rho_rank_correlation_with_full
  )
) +
  geom_tile(
    colour = "grey45",
    linewidth = 0.24,
    width = 0.96,
    height = 0.96
  ) +
  geom_text(
    aes(
      label = rank_label,
      colour = rank_label_colour
    ),
    family = FONT_FAMILY,
    size = 1.85
  ) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = heatmap_diverging_colors["low"],
    mid = heatmap_diverging_colors["mid"],
    high = heatmap_diverging_colors["high"],
    midpoint = 0.5,
    limits = c(0, 1),
    oob = scales::squish,
    name = "Rank correlation"
  ) +
  facet_wrap(
    ~ context,
    nrow = 1
  ) +
  scale_x_discrete(
    expand = expansion(add = 0)
  ) +
  scale_y_discrete(
    expand = expansion(add = 0)
  ) +
  labs(
    title = "Global correlation-rank stability after subsampling",
    subtitle = "Numbers are Spearman correlations between the full-sample and subsampled genome-wide rho rankings"
  ) +
  theme_number_heatmap() +
  theme(
    axis.text.y = element_text(
      face = "italic",
      size = BASE_SIZE - 0.8
    ),
    axis.text.x = element_text(
      size = BASE_SIZE - 0.5
    ),
    panel.spacing = grid::unit(0.75, "lines")
  )

save_metagene_figure(
  p_metagene_rank_stability,
  file.path(
    metagene_figure_dir,
    "13_metagene_rho_rank_stability_heatmap.pdf"
  ),
  width = 8.6,
  height = 9.2
)

save_metagene_figure(
  p_metagene_rank_stability,
  file.path(
    metagene_figure_dir,
    "13_metagene_rho_rank_stability_heatmap.png"
  ),
  width = 8.6,
  height = 9.2
)

# 导出便于论文核查的稳定性总表
write.csv(
  stability_plot_df,
  file.path(
    metagene_result_table_dir,
    "metagene_stability_plot_data.csv"
  ),
  row.names = FALSE
)

#### 14.program_define All-High-Low metagene overlap ####
# 图：同一 seed gene 在 All / HighCHD / LowCHD 三个 context 中
#     top30 / top50 / top100 gene set 的两两 Jaccard 相似度。
# 用途：
#   展示 seed-centered network 的 context 一致性与差异。
#   该图不等于网络重塑显著性检验，只描述 gene-set overlap。

metagene_gene_set_files <- list.files(
  metagene_gene_set_dir,
  pattern = "\\.tsv$",
  full.names = TRUE
)

if (length(metagene_gene_set_files) == 0) {
  stop(
    "metagene gene_sets 目录中没有 TSV 文件：",
    metagene_gene_set_dir
  )
}

metagene_gene_set_long <- purrr::map_dfr(
  metagene_gene_set_files,
  function(one_file) {
    one <- readr::read_tsv(
      one_file,
      show_col_types = FALSE
    )

    required_cols <- c(
      "program_name",
      "gene"
    )

    if (!all(required_cols %in% names(one))) {
      stop(
        "Gene-set 文件缺少 program_name 或 gene 列：",
        one_file
      )
    }

    one %>%
      transmute(
        program_name,
        gene
      )
  }
)

program_info <- metagene_index %>%
  dplyr::select(
    program_name,
    seed_gene,
    context,
    top_n_requested
  ) %>%
  distinct()

metagene_gene_set_long <- metagene_gene_set_long %>%
  left_join(
    program_info,
    by = "program_name"
  )

jaccard_vec <- function(x, y) {
  x <- unique(x)
  y <- unique(y)

  n_union <- length(union(x, y))

  if (n_union == 0) {
    return(NA_real_)
  }

  length(intersect(x, y)) / n_union
}

context_pair_df <- tibble(
  context_1 = c(
    "All",
    "All",
    "HighCHD"
  ),
  context_2 = c(
    "HighCHD",
    "LowCHD",
    "LowCHD"
  ),
  comparison = c(
    "All vs High-CHD",
    "All vs Low-CHD",
    "High-CHD vs Low-CHD"
  )
)

overlap_grid <- tidyr::crossing(
  seed_gene = unique(
    metagene_gene_set_long$seed_gene
  ),
  top_n_requested = sort(
    unique(
      metagene_gene_set_long$top_n_requested
    )
  ),
  context_pair_df
)

metagene_context_overlap <- purrr::pmap_dfr(
  overlap_grid,
  function(
      seed_gene,
      top_n_requested,
      context_1,
      context_2,
      comparison
  ) {
    seed_i <- seed_gene
    top_n_i <- top_n_requested
    context_1_i <- context_1
    context_2_i <- context_2
    comparison_i <- comparison
    genes_1 <- metagene_gene_set_long %>%
      dplyr::filter(
        .data$seed_gene == .env$seed_i,
        .data$top_n_requested == .env$top_n_i,
        .data$context == .env$context_1_i
      ) %>%
      pull(gene)

    genes_2 <- metagene_gene_set_long %>%
      dplyr::filter(
        .data$seed_gene == .env$seed_i,
        .data$top_n_requested == .env$top_n_i,
        .data$context == .env$context_2_i
      ) %>%
      pull(gene)

    overlap_n_i <- length(intersect(genes_1, genes_2))

    tibble(
      seed_gene = seed_i,
      top_n_requested = top_n_i,
      comparison = comparison_i,
      overlap_n = overlap_n_i,
      overlap_fraction = overlap_n_i / top_n_i,
      jaccard = jaccard_vec(
        genes_1,
        genes_2
      )
    )
  }
) %>%
  dplyr::mutate(
    seed_gene = factor(
      seed_gene,
      levels = rev(metagene_seed_order)
    ),
    top_n_requested = factor(
      top_n_requested,
      levels = c(30, 50, 100),
      labels = c("Top30", "Top50", "Top100")
    ),
    comparison = factor(
      comparison,
      levels = c(
        "All vs High-CHD",
        "All vs Low-CHD",
        "High-CHD vs Low-CHD"
      )
    )
  )

metagene_context_overlap <- metagene_context_overlap %>%
  dplyr::mutate(
    jaccard_label = if_else(
      is.na(overlap_fraction),
      "NA",
      sprintf("%.2f", overlap_fraction)
    ),
    label_colour = heatmap_number_colour(overlap_fraction)
  )

p_metagene_context_overlap <- ggplot(
  metagene_context_overlap,
  aes(
    x = comparison,
    y = seed_gene,
    fill = overlap_fraction
  )
) +
  geom_tile(
    colour = "grey45",
    linewidth = 0.24,
    width = 0.96,
    height = 0.96
  ) +
  geom_text(
    aes(
      label = jaccard_label,
      colour = label_colour
    ),
    family = FONT_FAMILY,
    size = 1.85
  ) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = heatmap_diverging_colors["low"],
    mid = heatmap_diverging_colors["mid"],
    high = heatmap_diverging_colors["high"],
    midpoint = 0.5,
    limits = c(0, 1),
    oob = scales::squish,
    name = "Overlap fraction"
  ) +
  facet_wrap(
    ~ top_n_requested,
    nrow = 1
  ) +
  scale_x_discrete(
    expand = expansion(add = 0)
  ) +
  scale_y_discrete(
    expand = expansion(add = 0)
  ) +
  labs(
    title = "Context overlap of seed gene-centered metagenes",
    subtitle = "Numbers are shared-gene fractions (intersection / topN); Jaccard is retained in the output table"
  ) +
  theme_number_heatmap() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = BASE_SIZE - 0.8
    ),
    axis.text.y = element_text(
      face = "italic",
      size = BASE_SIZE - 0.8
    ),
    panel.spacing = grid::unit(0.8, "lines")
  )

save_metagene_figure(
  p_metagene_context_overlap,
  file.path(
    metagene_figure_dir,
    "14_metagene_context_overlap_heatmap.pdf"
  ),
  width = 8.6,
  height = 8.2
)

save_metagene_figure(
  p_metagene_context_overlap,
  file.path(
    metagene_figure_dir,
    "14_metagene_context_overlap_heatmap.png"
  ),
  width = 8.6,
  height = 8.2
)

write.csv(
  metagene_context_overlap,
  file.path(
    metagene_result_table_dir,
    "metagene_context_overlap_Jaccard.csv"
  ),
  row.names = FALSE
)

#### 15.program_define correlation-network rewiring summary ####
# 图：
#   A. High-CHD 与 Low-CHD 的全基因 rho 网络一致性；
#   B. 稳定 rewiring 类型构成：
#      - High-positive / Low-negative sign switch
#      - High-negative / Low-positive sign switch
#      - same-sign High stronger
#      - same-sign Low stronger
#      - suggestive
#
# 解释：
#   delta_rho     = rho_HighCHD - rho_LowCHD
#   delta_abs_rho = abs(rho_HighCHD) - abs(rho_LowCHD)
#
#   delta_rho 保留方向信息，对正负相关反转敏感；
#   delta_abs_rho 比较相关强度，不体现正负号反转。

network_concordance_df <- rewiring_all %>%
  dplyr::filter(
    is.finite(rho_HighCHD),
    is.finite(rho_LowCHD)
  ) %>%
  group_by(seed_gene) %>%
  dplyr::summarise(
    network_rho_concordance = suppressWarnings(
      cor(
        rho_HighCHD,
        rho_LowCHD,
        method = "spearman",
        use = "complete.obs"
      )
    ),
    median_abs_directional_shift = median(
      abs_delta_rho,
      na.rm = TRUE
    ),
    median_abs_strength_shift = median(
      abs_delta_abs_rho,
      na.rm = TRUE
    ),
    n_full_sign_switch = sum(
      rho_sign_switch %in% TRUE,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::arrange(network_rho_concordance) %>%
  dplyr::mutate(
    seed_gene = factor(
      seed_gene,
      levels = seed_gene
    )
  )

p_network_concordance <- ggplot(
  network_concordance_df,
  aes(
    x = network_rho_concordance,
    y = seed_gene
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    colour = "grey55"
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = network_rho_concordance,
      yend = seed_gene
    ),
    linewidth = 0.55,
    colour = "grey72"
  ) +
  geom_point(
    aes(
      size = median_abs_directional_shift,
      fill = median_abs_strength_shift
    ),
    shape = 21,
    colour = "black",
    stroke = 0.25
  ) +
  scale_size_continuous(
    range = c(1.8, 4.7),
    name = "Median\n|delta rho|"
  ) +
  scale_fill_gradient(
    low = "#F7FBFF",
    high = "#2166AC",
    name = "Median\n|delta |rho||"
  ) +
  labs(
    title = "High- versus Low-CHD seed-network concordance",
    subtitle = paste0(
      "Position shows genome-wide rho concordance; ",
      "point size shows directional change and fill shows ",
      "absolute-strength change"
    ),
    x = "Spearman concordance of High- and Low-CHD rho vectors",
    y = NULL
  ) +
  theme_program() +
  theme(
    axis.text.y = element_text(
      face = "italic"
    )
  )

save_metagene_figure(
  p_network_concordance,
  file.path(
    metagene_figure_dir,
    "15_seed_network_concordance.pdf"
  ),
  width = 5.5,
  height = 6.2
)

save_metagene_figure(
  p_network_concordance,
  file.path(
    metagene_figure_dir,
    "15_seed_network_concordance.png"
  ),
  width = 5.5,
  height = 6.2
)

rewiring_class_levels <- c(
  "Stable_sign_switch_High_positive_Low_negative",
  "Stable_sign_switch_High_negative_Low_positive",
  "Stable_strength_change_High_stronger",
  "Stable_strength_change_Low_stronger",
  "Suggestive_not_strictly_stable"
)

rewiring_class_labels <- c(
  "High + / Low -",
  "High - / Low +",
  "Same sign: High stronger",
  "Same sign: Low stronger",
  "Suggestive"
)

rewiring_class_colors <- c(
  "High + / Low -" = "#B2182B",
  "High - / Low +" = "#2166AC",
  "Same sign: High stronger" = "#EF8A62",
  "Same sign: Low stronger" = "#67A9CF",
  "Suggestive" = "grey75"
)

stable_rewiring_summary <- delta_stability %>%
  dplyr::filter(
    rewiring_stability_class %in%
      rewiring_class_levels
  ) %>%
  dplyr::mutate(
    subsampling_scheme = factor(
      subsampling_scheme,
      levels = c("leave1", "leave2"),
      labels = c(
        "Leave-one-out",
        "Leave-two-out"
      )
    ),
    rewiring_class = factor(
      rewiring_stability_class,
      levels = rewiring_class_levels,
      labels = rewiring_class_labels
    )
  ) %>%
  dplyr::count(
    seed_gene,
    subsampling_scheme,
    rewiring_class,
    name = "n_genes"
  ) %>%
  tidyr::complete(
    seed_gene,
    subsampling_scheme,
    rewiring_class,
    fill = list(
      n_genes = 0
    )
  ) %>%
  dplyr::mutate(
    seed_gene = factor(
      seed_gene,
      levels = rev(metagene_seed_order)
    )
  )

p_stable_rewiring_count <- ggplot(
  stable_rewiring_summary,
  aes(
    x = n_genes,
    y = seed_gene,
    fill = rewiring_class
  )
) +
  geom_col(
    width = 0.72,
    colour = "white",
    linewidth = 0.15
  ) +
  facet_wrap(
    ~ subsampling_scheme,
    nrow = 1,
    scales = "free_x"
  ) +
  scale_fill_manual(
    values = rewiring_class_colors,
    drop = FALSE
  ) +
  labs(
    title = "Composition of reproducible High–Low correlation rewiring",
    subtitle = paste0(
      "Sign switches are classified separately from ",
      "same-sign changes in absolute correlation strength"
    ),
    x = "Number of candidate genes",
    y = NULL,
    fill = "Rewiring class"
  ) +
  theme_program() +
  theme(
    axis.text.y = element_text(
      face = "italic"
    ),
    legend.position = "bottom",
    legend.box = "vertical"
  )

save_metagene_figure(
  p_stable_rewiring_count,
  file.path(
    metagene_figure_dir,
    "16_rewiring_type_composition.pdf"
  ),
  width = 8.2,
  height = 6.5
)

save_metagene_figure(
  p_stable_rewiring_count,
  file.path(
    metagene_figure_dir,
    "16_rewiring_type_composition.png"
  ),
  width = 8.2,
  height = 6.5
)

write.csv(
  network_concordance_df,
  file.path(
    metagene_result_table_dir,
    "seed_network_concordance_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  stable_rewiring_summary,
  file.path(
    metagene_result_table_dir,
    "rewiring_type_composition_summary.csv"
  ),
  row.names = FALSE
)

#### 16.program_define metagene figure guidance ####
# 论文中建议的优先级：
#
# 正文优先：
#   1. F2E_seed_gene_evidence_matrix
#   2. 12_metagene_subsampling_Jaccard_heatmap
#   3. 14_metagene_context_overlap_heatmap
#
# 补充图或附录：
#   1. 11_seed_gene_context_detection_QC
#   2. 13_metagene_rho_rank_stability_heatmap
#   3. 15_seed_network_concordance
#   4. 16_rewiring_type_composition
#
# 下一阶段完成单细胞映射后，再根据 top30/top50/top100 的
# UMAP / DotPlot 定位一致性决定后续主分析 metagene size。
#
message("============================================================")
message("Metagene definition and stability plots completed.")
message("Output directory: ", metagene_figure_dir)
message("Author-selected supplementary panels: 11 and 13; other diagnostics saved in 暂不使用")
message(" - 12_metagene_subsampling_Jaccard_heatmap")
message(" - 14_metagene_context_overlap_heatmap")
message("Supplementary candidates:")
message(" - 11_seed_gene_context_detection_QC")
message(" - 13_metagene_rho_rank_stability_heatmap")
message(" - 15_seed_network_concordance")
message(" - 16_rewiring_type_composition")
message("============================================================")

