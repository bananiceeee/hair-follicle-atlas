source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
# 00_plot_config.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggsci)
  library(patchwork)
  library(scales)
})

# ---------- 输出尺寸 ----------
FIG_WIDTH_SINGLE <- 85 / 25.4
FIG_WIDTH_DOUBLE <- 180 / 25.4

# ---------- 字体 ----------
FONT_FAMILY <- "Arial"
BASE_SIZE <- 8

# ---------- CNS 风格主题 ----------
theme_cns <- function(base_size = BASE_SIZE,
                      base_family = FONT_FAMILY) {
  theme_classic(
    base_size = base_size,
    base_family = base_family
  ) +
    theme(
      axis.title = element_text(
        size = base_size,
        colour = "black"
      ),
      axis.text = element_text(
        size = base_size - 1,
        colour = "black"
      ),
      plot.title = element_text(
        size = base_size + 1,
        face = "bold",
        hjust = 0
      ),
      legend.title = element_text(
        size = base_size - 1
      ),
      legend.text = element_text(
        size = base_size - 1
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        size = base_size,
        face = "bold"
      ),
      axis.line = element_line(
        linewidth = 0.35,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.3,
        colour = "black"
      ),
      plot.margin = margin(4, 4, 4, 4)
    )
}

# ---------- 主要离散色板 ----------
palette_npg <- ggsci::pal_npg("nrc")(10)

palette_iterm <- c(
  "#2E2E2E",
  "#CC6666",
  "#B5BD68",
  "#F0C674",
  "#81A2BE",
  "#B294BB",
  "#8ABEB7",
  "#C5C8C6"
)

# 密度方向固定颜色
density_colors <- c(
  "High" = "#C44E52",
  "Low"  = "#4C72B0"
)

# program 方向固定颜色
program_colors <- c(
  "High-CHD" = "#C44E52",
  "Low-CHD" = "#4C72B0",
  "CHD-positive" = "#DD8452",
  "CHD-negative" = "#55A868",
  "Metagene" = "#8172B3"
)

# ---------- 连续型配色 ----------
score_gradient <- c(
  low = "#3B6FB6",
  mid = "#F4F4F4",
  high = "#C74343"
)

# ---------- 统一保存函数 ----------
#### 04.plot_config save function ####

save_figure <- function(
    plot,
    filename,
    width,
    height,
    dpi = 600,
    bg = "white"
) {
  dir.create(
    dirname(filename),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  file_ext <- tolower(tools::file_ext(filename))
  
  if (file_ext == "pdf") {
    
    if (!capabilities("cairo")) {
      stop(
        "当前 R 环境不支持 Cairo 图形设备，无法稳定输出带系统字体的 PDF。"
      )
    }
    
    paper_ggsave(
      filename = filename,
      plot = plot,
      device = grDevices::cairo_pdf,
      width = width,
      height = height,
      units = "in",
      bg = bg,
      limitsize = FALSE
    )
    
  } else if (file_ext == "png") {
    
    if (requireNamespace("ragg", quietly = TRUE)) {
      paper_ggsave(
        filename = filename,
        plot = plot,
        device = ragg::agg_png,
        width = width,
        height = height,
        units = "in",
        dpi = dpi,
        bg = bg,
        limitsize = FALSE
      )
    } else {
      paper_ggsave(
        filename = filename,
        plot = plot,
        device = "png",
        width = width,
        height = height,
        units = "in",
        dpi = dpi,
        bg = bg,
        limitsize = FALSE
      )
    }
    
  } else {
    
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