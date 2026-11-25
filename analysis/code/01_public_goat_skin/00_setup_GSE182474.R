#==================================================
# GSE182474 Liaoning cashmere goat skin scRNA-seq
# Step00: setup
#==================================================

project_dir <- "D:/Desktop/water/01.data/public/SingleCell_Skin"

dir.create(file.path(project_dir, "data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "script"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "rds"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "results/qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "results/umap"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "results/markers"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "results/annotation"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "plots/qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "plots/umap"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "plots/markers"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "plots/annotation"), recursive = TRUE, showWarnings = FALSE)

setwd(project_dir)

message("当前工作目录: ", getwd())
