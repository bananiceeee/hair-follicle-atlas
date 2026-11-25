#### 00. AddModuleScore projection configuration ####

project_dir <- "D:/Desktop/water"
selected_seed_genes <- c("ATP6V1B1", "GJA1", "GPRC5D")
define_dir <- file.path(project_dir, "AROH_thesis_archive/results/program_definition_three_seed")
projection_root <- file.path(
  project_dir, "AROH_thesis_archive/results/projection_three_seed"
)
figure_root <- file.path(project_dir, "AROH_thesis_archive/figures/Fig2/supplement/08_pipeline_preview")

scrna_datasets <- list(
  goat_skin = list(
    species = "goat",
    rds = file.path(
      project_dir,
      "01.data/public/SingleCell_Skin/rds/04_GSE182474_custom_annotated_final.rds"
    ),
    output_folder = "01.goat_skin",
    figure_folder = "02_skin_projection",
    primary_group_candidates = c(
      "cell_type", "custom_celltype_label", "custom_celltype",
      "cell_subtype", "major_cell_type", "seurat_clusters"
    ),
    secondary_group_candidates = c("major_cell_type", "cell_subtype", "seurat_clusters"),
    condition_col_candidates = character(0),
    sample_col_candidates = c("batch")
  )
)

# Only GSE182474 goat skin is part of the public projection pipeline.
run_program_class <- c(DEG = TRUE, WGCNA = TRUE, metagene = TRUE)
program_top_n <- list(
  DEG = c(50L, 100L),
  WGCNA = c(50L, 100L),
  metagene = c(50L, 100L)
)

metagene_contexts <- c("All")
use_metagene_first_mapping_whitelist <- TRUE
exclude_seed_from_metagene <- FALSE

metagene_dir <- file.path(define_dir, "seed_gene_to_metagene")
metagene_gene_set_dir <- file.path(metagene_dir, "gene_sets")
metagene_first_mapping_index <- file.path(
  metagene_dir, "tables", "metagene_gene_set_index_first_mapping.csv"
)
metagene_full_index <- file.path(
  metagene_dir, "tables", "metagene_gene_set_index.csv"
)

projection_assay <- "RNA"
projection_layer <- "data"
reduction_name <- "umap"
module_seed <- 37L
module_nbin <- 24L
module_ctrl <- 100L
min_matched_genes <- 5L
case_insensitive_symbol_matching <- TRUE

plot_dpi <- 600L
plot_point_size <- 0.22
plot_point_alpha <- 0.90
plot_quantile_limits <- c(0.01, 0.99)
min_cells_for_group_plot <- 10L

output_dirs <- c(
  projection_root,
  file.path(projection_root, "00.manifest"),
  file.path(projection_root, "04.cross_dataset_summary"),
  figure_root,
  unlist(lapply(scrna_datasets, function(x) c(
    file.path(projection_root, x$output_folder, "results"),
    file.path(projection_root, x$output_folder, "rds"),
    file.path(figure_root, x$figure_folder)
  )))
)
invisible(lapply(output_dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
