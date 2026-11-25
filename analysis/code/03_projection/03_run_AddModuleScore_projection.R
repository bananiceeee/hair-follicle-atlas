source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
#### 03. Match genes, run AddModuleScore, and export results ####

.get_script_dir <- function() {
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(ofile) || !nzchar(ofile)) return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  dirname(normalizePath(ofile, winslash = "/", mustWork = TRUE))
}
.script_dir <- .get_script_dir()

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
})
source(file.path(.script_dir, "00_config.R"), local = FALSE)
source(file.path(.script_dir, "01_shared_functions.R"), local = FALSE)

manifest_file <- file.path(projection_root, "00.manifest", "selected_program_manifest.csv")
manifest <- read.csv(manifest_file, stringsAsFactors = FALSE, check.names = FALSE)
manifest$top_n <- as.integer(manifest$top_n)
manifest$score_name <- paste0(
  "AMS__", safe_name(manifest$program_class), "__top", manifest$top_n, "__",
  safe_name(manifest$program_id)
)
if (anyDuplicated(manifest$score_name)) stop("Duplicated score names")

all_program_summary <- list()
all_gene_mapping <- list()
all_group_summary <- list()

for (dataset in names(scrna_datasets)) {
  cfg <- scrna_datasets[[dataset]]
  message("Processing: ", dataset)

  seu <- readRDS(cfg$rds)
  if (dataset == "goat_skin") seu <- paper_apply_annotation(seu, "goat")
  if (!inherits(seu, "Seurat")) stop(cfg$rds, " is not a Seurat object")
  if (!projection_assay %in% names(seu@assays)) stop("Missing assay: ", projection_assay)
  if (!reduction_name %in% names(seu@reductions)) stop("Missing reduction: ", reduction_name)
  DefaultAssay(seu) <- projection_assay

  # Confirm that the normalized data layer exists.
  expr <- tryCatch(
    GetAssayData(seu, assay = projection_assay, layer = projection_layer),
    error = function(e) GetAssayData(seu, assay = projection_assay, slot = projection_layer)
  )
  if (nrow(expr) == 0 || ncol(expr) == 0) stop(dataset, ": empty RNA data layer")

  meta <- resolve_dataset_metadata(seu, cfg)
  group_cols <- meta$group_cols

  # Only build cell-type-by-condition groups when a true condition column exists.
  if (!is.na(meta$condition_col)) {
    cell_cols <- group_cols[group_cols != "seurat_clusters"]
    for (cell_col in cell_cols) {
      new_col <- paste0(cell_col, "__by__", meta$condition_col)
      seu[[new_col]] <- interaction(
        seu@meta.data[[cell_col]],
        seu@meta.data[[meta$condition_col]],
        sep = " | ", drop = TRUE
      )
      group_cols <- unique(c(group_cols, new_col))
    }
  }

  program_rows <- vector("list", nrow(manifest))
  mapping_rows <- vector("list", nrow(manifest))
  group_rows <- vector("list", nrow(manifest))

  for (i in seq_len(nrow(manifest))) {
    m <- manifest[i, , drop = FALSE]
    gs <- read_gene_set_file(m$gene_set_file)
    genes <- gs$gene

    if (
      isTRUE(exclude_seed_from_metagene) &&
        m$program_class == "metagene" &&
        !is.na(m$seed_gene) && nzchar(m$seed_gene)
    ) {
      genes <- setdiff(genes, m$seed_gene)
    }

    score_name <- manifest$score_name[i]
    res <- add_module_score_simple(
      seu = seu,
      genes = genes,
      score_name = score_name,
      assay = projection_assay,
      nbin = module_nbin,
      ctrl = module_ctrl,
      seed = module_seed,
      min_genes = min_matched_genes,
      ignore_case = case_insensitive_symbol_matching
    )
    seu <- res$seu

    map_i <- res$mapping |>
      mutate(
        dataset = dataset,
        species = cfg$species,
        program_id = m$program_id,
        program_class = m$program_class,
        seed_gene = m$seed_gene,
        context = m$context,
        top_n = m$top_n,
        score_name = score_name,
        gene_set_file = m$gene_set_file,
        query_rank = match(.data$query_gene, genes),
        .before = 1
      ) |>
      arrange(.data$query_rank)

    n_requested <- nrow(map_i)
    n_matched <- sum(map_i$match_type != "missing")
    n_missing <- sum(map_i$match_type == "missing")

    program_rows[[i]] <- tibble(
      dataset = dataset,
      species = cfg$species,
      program_id = m$program_id,
      program_class = m$program_class,
      program_direction = m$program_direction,
      seed_gene = m$seed_gene,
      context = m$context,
      top_n = m$top_n,
      score_name = score_name,
      status = res$status,
      n_genes_requested = n_requested,
      n_genes_matched = n_matched,
      n_genes_missing = n_missing,
      match_rate = n_matched / n_requested,
      gene_set_file = m$gene_set_file
    )

    mapping_rows[[i]] <- map_i

    if (res$status == "scored_AddModuleScore") {
      group_rows[[i]] <- bind_rows(lapply(group_cols, function(group_col) {
        summarize_score_by_group(seu, score_name, group_col, dataset, m)
      }))
    }
  }

  program_df <- bind_rows(program_rows)
  mapping_df <- bind_rows(mapping_rows)
  group_df <- bind_rows(group_rows)

  # Internal consistency check: summary counts must equal the detailed mapping table.
  mapping_check <- mapping_df |>
    group_by(.data$dataset, .data$program_id, .data$top_n, .data$score_name) |>
    summarise(
      check_requested = n(),
      check_matched = sum(.data$match_type != "missing"),
      check_missing = sum(.data$match_type == "missing"),
      .groups = "drop"
    )
  check_join <- left_join(
    program_df, mapping_check,
    by = c("dataset", "program_id", "top_n", "score_name")
  )
  if (any(
    check_join$n_genes_requested != check_join$check_requested |
      check_join$n_genes_matched != check_join$check_matched |
      check_join$n_genes_missing != check_join$check_missing
  )) stop(dataset, ": mapping count inconsistency")

  result_dir <- file.path(projection_root, cfg$output_folder, "results")
  rds_dir <- file.path(projection_root, cfg$output_folder, "rds")

  write.csv(
    program_df,
    file.path(result_dir, paste0(dataset, "_program_matching_summary.csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
  write.csv(
    mapping_df,
    file.path(result_dir, paste0(dataset, "_gene_mapping_full.csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
  write.csv(
    mapping_df |> filter(.data$match_type == "missing"),
    file.path(result_dir, paste0(dataset, "_missing_genes_only.csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
  write.csv(
    group_df,
    file.path(result_dir, paste0(dataset, "_program_group_summary.csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
  saveRDS(
    seu,
    file.path(rds_dir, paste0(dataset, "_with_AddModuleScore.rds"))
  )

  all_program_summary[[dataset]] <- program_df
  all_gene_mapping[[dataset]] <- mapping_df
  all_group_summary[[dataset]] <- group_df
}

cross_dir <- file.path(projection_root, "04.cross_dataset_summary")
write.csv(bind_rows(all_program_summary), file.path(cross_dir, "all_program_matching_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(bind_rows(all_gene_mapping), file.path(cross_dir, "all_gene_mapping_full.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(bind_rows(all_gene_mapping) |> filter(.data$match_type == "missing"), file.path(cross_dir, "all_missing_genes_only.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(bind_rows(all_group_summary), file.path(cross_dir, "all_program_group_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
message("Finished all datasets")
