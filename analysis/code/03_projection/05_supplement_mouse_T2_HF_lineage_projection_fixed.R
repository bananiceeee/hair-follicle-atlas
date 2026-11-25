#### 05. Supplement: map programs to the secondary-annotated mouse T2 HF-related object ####

.get_script_dir <- function() {
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(ofile) || !nzchar(ofile)) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  dirname(normalizePath(ofile, winslash = "/", mustWork = TRUE))
}
.script_dir <- .get_script_dir()

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

source(file.path(.script_dir, "00_config.R"), local = FALSE)
source(file.path(.script_dir, "01_shared_functions.R"), local = FALSE)

#### 05.1 Input and output ####

dataset <- "mouse_T2_HF_related"
rds_file <- "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds"

out_root <- file.path(projection_root, "05.mouse_T2_HF_related_supplement")
result_dir <- file.path(out_root, "results")
rds_dir <- file.path(out_root, "rds")
figure_dir <- file.path(figure_root, "07_mouse_T2_HF_related_supplement")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

manifest_file <- file.path(
  projection_root,
  "00.manifest",
  "selected_program_manifest.csv"
)

if (!file.exists(manifest_file)) {
  stop("Manifest not found: ", manifest_file, "\nRun 02_build_program_manifest.R first.")
}
if (!file.exists(rds_file)) stop("RDS not found: ", rds_file)

manifest <- read.csv(
  manifest_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
manifest$top_n <- as.integer(manifest$top_n)
manifest$score_name <- paste0(
  "AMS__", safe_name(manifest$program_class),
  "__top", manifest$top_n,
  "__", safe_name(manifest$program_id)
)

#### 05.2 Load the secondary-annotated object ####

seu <- readRDS(rds_file)
if (!inherits(seu, "Seurat")) stop("Input is not a Seurat object")
if (!projection_assay %in% names(seu@assays)) {
  stop("Missing assay: ", projection_assay)
}
if (!reduction_name %in% names(seu@reductions)) {
  stop("Missing reduction: ", reduction_name)
}
DefaultAssay(seu) <- projection_assay

# Confirm that normalized RNA data exist.
expr <- tryCatch(
  GetAssayData(seu, assay = projection_assay, layer = projection_layer),
  error = function(e) GetAssayData(seu, assay = projection_assay, slot = projection_layer)
)
if (nrow(expr) == 0 || ncol(expr) == 0) stop("RNA data layer is empty")
rm(expr)

#### 05.3 Use only hf_lineage_final ####

annotation_col <- "hf_lineage_final"

if (!annotation_col %in% colnames(seu@meta.data)) {
  stop(
    "Metadata column not found: ", annotation_col,
    "
Available metadata columns:
",
    paste(colnames(seu@meta.data), collapse = ", ")
  )
}

condition_col <- if ("condition" %in% colnames(seu@meta.data)) "condition" else NA_character_
sample_col <- if ("sample_id" %in% colnames(seu@meta.data)) "sample_id" else NA_character_

message("Annotation column used: ", annotation_col)
message("Condition column: ", condition_col)
message("Sample column: ", sample_col)

group_cols <- annotation_col

interaction_col <- NA_character_
if (!is.na(condition_col)) {
  interaction_col <- paste0(annotation_col, "__by__", condition_col)
  seu[[interaction_col]] <- interaction(
    seu@meta.data[[annotation_col]],
    seu@meta.data[[condition_col]],
    sep = " | ",
    drop = TRUE
  )
  group_cols <- c(group_cols, interaction_col)
}


#### 05.4 Local sample-level summary function ####

# Defined locally so this supplementary script does not depend on
# summarize_score_by_sample_celltype() being present in 01_shared_functions.R.
summarize_sample_level <- function(
    seu, score_name, annotation_col, condition_col, sample_col,
    dataset, program_row
) {
  required_cols <- c(
    score_name, annotation_col, condition_col, sample_col
  )

  if (!all(required_cols %in% colnames(seu@meta.data))) {
    return(NULL)
  }

  meta <- seu@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::filter(
      !is.na(.data[[score_name]]),
      !is.na(.data[[annotation_col]]),
      !is.na(.data[[condition_col]]),
      !is.na(.data[[sample_col]])
    )

  if (nrow(meta) == 0) return(NULL)

  meta |>
    dplyr::group_by(
      sample_id = .data[[sample_col]],
      condition = .data[[condition_col]],
      hf_lineage_final = .data[[annotation_col]]
    ) |>
    dplyr::summarise(
      dataset = dataset,
      program_id = program_row$program_id,
      program_class = program_row$program_class,
      program_direction = program_row$program_direction,
      seed_gene = program_row$seed_gene,
      context = program_row$context,
      top_n = as.integer(program_row$top_n),
      score_name = score_name,
      n_cells = dplyr::n(),
      mean_score = mean(.data[[score_name]], na.rm = TRUE),
      median_score = stats::median(.data[[score_name]], na.rm = TRUE),
      sd_score = stats::sd(.data[[score_name]], na.rm = TRUE),
      .groups = "drop"
    )
}

#### 05.5 Match genes and run AddModuleScore ####


program_rows <- vector("list", nrow(manifest))
mapping_rows <- vector("list", nrow(manifest))
group_rows <- vector("list", nrow(manifest))
sample_rows <- vector("list", nrow(manifest))

for (i in seq_len(nrow(manifest))) {
  m <- manifest[i, , drop = FALSE]
  gs <- read_gene_set_file(m$gene_set_file)
  genes <- gs$gene

  if (
    isTRUE(exclude_seed_from_metagene) &&
      m$program_class == "metagene" &&
      !is.na(m$seed_gene) && nzchar(m$seed_gene)
  ) {
    genes <- genes[genes != m$seed_gene]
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
      species = "mouse",
      program_id = m$program_id,
      program_class = m$program_class,
      program_direction = m$program_direction,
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
    species = "mouse",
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
      summarize_score_by_group(
        seu = seu,
        score_name = score_name,
        group_col = group_col,
        dataset = dataset,
        program_row = m
      )
    }))

    # Sample-level summaries are produced only when sample and condition exist.
    if (!is.na(sample_col) && !is.na(condition_col)) {
      sample_rows[[i]] <- summarize_sample_level(
        seu = seu,
        score_name = score_name,
        annotation_col = annotation_col,
        condition_col = condition_col,
        sample_col = sample_col,
        dataset = dataset,
        program_row = m
      )
    }
  }
}

program_df <- bind_rows(program_rows)
mapping_df <- bind_rows(mapping_rows)
group_df <- bind_rows(group_rows)
sample_df <- bind_rows(sample_rows)

# Ensure the program-level counts exactly match the detailed mapping table.
mapping_check <- mapping_df |>
  group_by(.data$dataset, .data$program_id, .data$top_n, .data$score_name) |>
  summarise(
    check_requested = n(),
    check_matched = sum(.data$match_type != "missing"),
    check_missing = sum(.data$match_type == "missing"),
    .groups = "drop"
  )

check_df <- left_join(
  program_df,
  mapping_check,
  by = c("dataset", "program_id", "top_n", "score_name")
)

if (any(
  check_df$n_genes_requested != check_df$check_requested |
    check_df$n_genes_matched != check_df$check_matched |
    check_df$n_genes_missing != check_df$check_missing
)) {
  stop("Mapping count inconsistency")
}

#### 05.6 Export supplementary tables and scored RDS ####

write.csv(
  program_df,
  file.path(result_dir, paste0(dataset, "_program_matching_summary.csv")),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(
  mapping_df,
  file.path(result_dir, paste0(dataset, "_gene_mapping_full.csv")),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(
  mapping_df |> filter(.data$match_type == "missing"),
  file.path(result_dir, paste0(dataset, "_missing_genes_only.csv")),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(
  group_df,
  file.path(result_dir, paste0(dataset, "_program_group_summary.csv")),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
if (nrow(sample_df) > 0) {
  write.csv(
    sample_df,
    file.path(result_dir, paste0(dataset, "_sample_level_program_summary.csv")),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
}
write.csv(
  data.frame(
    annotation_col = annotation_col,
    condition_col = condition_col,
    sample_col = sample_col,
    stringsAsFactors = FALSE
  ),
  file.path(result_dir, paste0(dataset, "_annotation_column_used.csv")),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

scored_rds <- file.path(rds_dir, paste0(dataset, "_with_AddModuleScore.rds"))
saveRDS(seu, scored_rds)

#### 05.6 Supplementary UMAP panels ####

plot_score_umap_supp <- function(seu, score_name, title) {
  emb <- as.data.frame(
    Embeddings(seu, reduction = reduction_name)[, 1:2, drop = FALSE]
  )
  colnames(emb) <- c("UMAP_1", "UMAP_2")
  emb$score <- seu@meta.data[[score_name]]

  lim <- quantile(
    emb$score,
    probs = plot_quantile_limits,
    na.rm = TRUE,
    names = FALSE
  )
  if (!all(is.finite(lim)) || diff(lim) == 0) {
    lim <- range(emb$score, na.rm = TRUE)
  }

  emb$score_plot <- pmin(pmax(emb$score, lim[1]), lim[2])
  emb <- emb[order(emb$score_plot), , drop = FALSE]

  ggplot(emb, aes(.data$UMAP_1, .data$UMAP_2, color = .data$score_plot)) +
    geom_point(size = plot_point_size, alpha = plot_point_alpha) +
    scale_color_gradient2(
      low = "#4575B4",
      mid = "#F7F7F7",
      high = "#D73027",
      midpoint = 0,
      limits = lim,
      name = "Module score"
    ) +
    coord_equal() +
    labs(title = title, x = NULL, y = NULL) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
}

scored_rows <- program_df |>
  filter(.data$status == "scored_AddModuleScore")

panel_keys <- scored_rows |>
  distinct(.data$program_class, .data$top_n)

plots_per_page <- 20L
panel_ncol <- 4L

for (k in seq_len(nrow(panel_keys))) {
  z <- scored_rows |>
    filter(
      .data$program_class == panel_keys$program_class[k],
      .data$top_n == panel_keys$top_n[k]
    ) |>
    arrange(.data$program_id)

  pages <- split(seq_len(nrow(z)), ceiling(seq_len(nrow(z)) / plots_per_page))

  for (page_id in seq_along(pages)) {
    idx <- pages[[page_id]]
    plist <- lapply(idx, function(i) {
      plot_score_umap_supp(
        seu,
        z$score_name[i],
        paste0(z$program_id[i], " | top", z$top_n[i])
      )
    })

    p_panel <- wrap_plots(plist, ncol = panel_ncol)
    panel_height <- min(45, max(4.2, ceiling(length(plist) / panel_ncol) * 4.0))

    save_plot_pair(
      p_panel,
      file.path(
        figure_dir,
        paste0(
          "UMAP_", safe_name(panel_keys$program_class[k]),
          "_top", panel_keys$top_n[k],
          "_page", page_id
        )
      ),
      width = 16,
      height = panel_height,
      dpi = plot_dpi
    )
  }
}

#### 05.8 Bubble plots for hf_lineage_final only ####

z_all <- group_df |>
  filter(
    .data$group_col == annotation_col,
    .data$n_cells >= min_cells_for_group_plot
  )

if (nrow(z_all) > 0) {
  keys <- z_all |>
    distinct(.data$program_class, .data$top_n)

  for (k in seq_len(nrow(keys))) {
    z <- z_all |>
      filter(
        .data$program_class == keys$program_class[k],
        .data$top_n == keys$top_n[k]
      ) |>
      mutate(label = .data$program_id)

    if (nrow(z) == 0) next

    max_abs <- max(abs(z$mean_score), na.rm = TRUE)
    if (!is.finite(max_abs) || max_abs == 0) max_abs <- 1

    p <- ggplot(
      z,
      aes(
        x = .data$group,
        y = .data$label,
        size = .data$pct_top25,
        color = .data$mean_score
      )
    ) +
      geom_point(alpha = 0.9) +
      scale_color_gradient2(
        low = "#4575B4",
        mid = "#F7F7F7",
        high = "#D73027",
        midpoint = 0,
        limits = c(-max_abs, max_abs)
      ) +
      scale_size(range = c(0.5, 6)) +
      labs(
        title = paste0(
          dataset, " | ", annotation_col,
          " | ", keys$program_class[k],
          " | top", keys$top_n[k]
        ),
        x = NULL,
        y = NULL,
        color = "Mean score",
        size = "Top 25% cells"
      ) +
      theme_classic(base_size = 9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    plot_width <- min(45, max(10, 0.5 * length(unique(z$group))))
    plot_height <- min(45, max(7, 0.18 * length(unique(z$label))))

    save_plot_pair(
      p,
      file.path(
        figure_dir,
        paste0(
          "bubble_", safe_name(annotation_col),
          "_", safe_name(keys$program_class[k]),
          "_top", keys$top_n[k]
        )
      ),
      width = plot_width,
      height = plot_height,
      dpi = plot_dpi
    )
  }
}

message("Supplementary mouse T2 HF-related projection finished")
message("Scored RDS: ", scored_rds)
message("Results: ", result_dir)
message("Figures: ", figure_dir)
