# Read-only prerequisite check. Run from line 1.
archive <- "D:/Desktop/water/AROH_thesis_archive"
inputs <- c(
 "D:/Desktop/water/01.data/public/SingleCell_Skin/rds/04_GSE182474_custom_annotated_final.rds",
 "D:/Desktop/water/02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/rds/goat_skin_with_AddModuleScore.rds",
 "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04_T2_annotated_final.rds",
 "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds",
 file.path(archive, "results/mouse_T2/analysis/05b_pseudobulk_DESeq2_HF_subtypes/05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv"),
 "D:/Desktop/water/AROH_thesis_archive/results/program_definition_three_seed/seed_gene_to_metagene/tables/metagene_gene_set_index.csv",
 "D:/Desktop/water/02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/results/goat_skin_program_matching_summary.csv")
print(data.frame(file = inputs, exists = file.exists(inputs)), row.names = FALSE)
packages <- c("ggplot2", "ggrastr", "Seurat", "SeuratObject", "dplyr", "tidyr",
              "tibble", "readr", "stringr", "ggrepel", "forcats", "patchwork",
              "scales", "purrr", "ggsci", "VennDiagram", "gtable", "CellChat")
print(data.frame(package = packages,
 available = vapply(packages, requireNamespace, logical(1), quietly = TRUE)), row.names = FALSE)
