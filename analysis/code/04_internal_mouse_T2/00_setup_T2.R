source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### T2小鼠单细胞分析：全局设置 ####

#### 01.项目路径 ####
project_dir <- "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39"
data_dir <- file.path(project_dir, "data")
script_dir <- file.path(project_dir, "scripts")
rds_dir <- file.path(project_dir, "rds")
result_dir <- file.path(project_dir, "results")
diagnostic_plot_dir <- file.path(project_dir, "plots_diagnostic")
figure_dir <- "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/supplement/07_analysis_diagnostics"

dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(diagnostic_plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

#### 02.样本信息 ####
sample_info <- data.frame(
  sample_id = c("M-1", "M-2", "M-3", "X-1", "X-2", "X-3"),
  condition = c("M", "M", "M", "X", "X", "X"),
  replicate = c(1, 2, 3, 1, 2, 3),
  data_path = file.path(
    data_dir,
    c("M-1", "M-2", "M-3", "X-1", "X-2", "X-3")
  ),
  stringsAsFactors = FALSE
)

#### 03.随机种子 ####
set.seed(123)

#### 04.通用函数 ####
get_counts <- function(object, assay = "RNA") {
  tryCatch(
    Seurat::GetAssayData(object, assay = assay, layer = "counts"),
    error = function(e) {
      Seurat::GetAssayData(object, assay = assay, slot = "counts")
    }
  )
}

save_png <- function(plot_object, filename, width = 8, height = 6, dpi = 300) {
  paper_ggsave(
    filename = filename,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
}

message("项目目录：", project_dir)
