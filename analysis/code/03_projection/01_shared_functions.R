source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#### 01. Shared functions ####

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

read_gene_set_file <- function(file) {
  x <- read.delim(file, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"gene" %in% colnames(x)) stop("Missing gene column: ", file)
  if (!"rank" %in% colnames(x)) x$rank <- seq_len(nrow(x))
  if (!"program_name" %in% colnames(x)) {
    x$program_name <- tools::file_path_sans_ext(basename(file))
  }
  x$gene <- trimws(as.character(x$gene))
  x$rank <- suppressWarnings(as.integer(x$rank))
  x$program_name <- as.character(x$program_name)
  x <- x[!is.na(x$gene) & nzchar(x$gene) & x$gene != "NA", , drop = FALSE]
  x <- x[order(x$rank), , drop = FALSE]
  x[!duplicated(x$gene), , drop = FALSE]
}

resolve_first_existing_col <- function(meta_cols, candidates, required = FALSE, label = "metadata") {
  candidates <- unique(as.character(candidates))
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  hit <- candidates[candidates %in% meta_cols]
  if (length(hit) > 0) return(hit[1])
  if (required) stop("Cannot find ", label, ". Candidates: ", paste(candidates, collapse = ", "))
  NA_character_
}

resolve_dataset_metadata <- function(seu, cfg) {
  meta_cols <- colnames(seu@meta.data)
  primary_group <- resolve_first_existing_col(
    meta_cols, cfg$primary_group_candidates, TRUE, "primary cell annotation"
  )
  secondary <- cfg$secondary_group_candidates
  secondary <- secondary[secondary %in% meta_cols]
  condition_col <- resolve_first_existing_col(
    meta_cols, cfg$condition_col_candidates, FALSE, "condition"
  )
  sample_col <- resolve_first_existing_col(
    meta_cols, cfg$sample_col_candidates, FALSE, "sample"
  )
  list(
    primary_group = primary_group,
    condition_col = condition_col,
    sample_col = sample_col,
    group_cols = unique(c(primary_group, secondary))
  )
}

# One output row for every query gene, including missing genes.
match_gene_symbols <- function(query_genes, object_genes, ignore_case = TRUE) {
  query_genes <- trimws(as.character(query_genes))
  query_genes <- unique(query_genes[!is.na(query_genes) & nzchar(query_genes)])
  object_genes <- trimws(as.character(object_genes))

  object_upper <- toupper(object_genes)
  upper_first <- !duplicated(object_upper)
  upper_lookup <- setNames(object_genes[upper_first], object_upper[upper_first])

  mapping <- data.frame(
    query_gene = query_genes,
    matched_gene = NA_character_,
    match_type = "missing",
    stringsAsFactors = FALSE
  )

  exact_idx <- match(query_genes, object_genes)
  exact_ok <- !is.na(exact_idx)
  mapping$matched_gene[exact_ok] <- object_genes[exact_idx[exact_ok]]
  mapping$match_type[exact_ok] <- "exact"

  if (ignore_case) {
    remaining <- which(!exact_ok)
    upper_hit <- unname(upper_lookup[toupper(query_genes[remaining])])
    case_ok <- !is.na(upper_hit)
    mapping$matched_gene[remaining[case_ok]] <- upper_hit[case_ok]
    mapping$match_type[remaining[case_ok]] <- "case_insensitive"
  }

  list(
    mapping = mapping,
    matched = unique(mapping$matched_gene[!is.na(mapping$matched_gene)]),
    missing = mapping$query_gene[mapping$match_type == "missing"]
  )
}

add_module_score_simple <- function(
    seu, genes, score_name, assay = "RNA",
    nbin = 24, ctrl = 100, seed = 37,
    min_genes = 5, ignore_case = TRUE
) {
  Seurat::DefaultAssay(seu) <- assay
  object_genes <- rownames(seu[[assay]])
  matched_result <- match_gene_symbols(genes, object_genes, ignore_case)
  matched <- matched_result$matched

  if (length(matched) < min_genes) {
    return(list(
      seu = seu,
      mapping = matched_result$mapping,
      status = "skipped_too_few_matched_genes"
    ))
  }

  tmp_name <- paste0("tmp_", safe_name(score_name), "_")
  seu <- Seurat::AddModuleScore(
    object = seu,
    features = list(matched),
    assay = assay,
    name = tmp_name,
    nbin = nbin,
    ctrl = ctrl,
    seed = seed,
    search = FALSE
  )
  tmp_col <- paste0(tmp_name, "1")
  seu[[score_name]] <- seu@meta.data[[tmp_col]]
  seu@meta.data[[tmp_col]] <- NULL

  list(
    seu = seu,
    mapping = matched_result$mapping,
    status = "scored_AddModuleScore"
  )
}

summarize_score_by_group <- function(seu, score_name, group_col, dataset, program_row) {
  x <- seu@meta.data
  keep <- !is.na(x[[group_col]]) & !is.na(x[[score_name]])
  x <- x[keep, , drop = FALSE]
  q75 <- stats::quantile(x[[score_name]], 0.75, na.rm = TRUE, names = FALSE)
  q90 <- stats::quantile(x[[score_name]], 0.90, na.rm = TRUE, names = FALSE)

  dplyr::as_tibble(x) |>
    dplyr::mutate(group = as.character(.data[[group_col]])) |>
    dplyr::group_by(.data$group) |>
    dplyr::summarise(
      dataset = dataset,
      program_id = program_row$program_id,
      program_class = program_row$program_class,
      program_direction = program_row$program_direction,
      seed_gene = program_row$seed_gene,
      context = program_row$context,
      top_n = program_row$top_n,
      score_name = score_name,
      group_col = group_col,
      n_cells = dplyr::n(),
      mean_score = mean(.data[[score_name]], na.rm = TRUE),
      median_score = stats::median(.data[[score_name]], na.rm = TRUE),
      pct_top25 = mean(.data[[score_name]] >= q75) * 100,
      pct_top10 = mean(.data[[score_name]] >= q90) * 100,
      .groups = "drop"
    )
}

resolve_fixed_file <- function(define_dir, folder, stub, top_n) {
  d <- file.path(define_dir, folder, "gene_sets")
  files <- list.files(d, pattern = paste0("^", stub, "_top", top_n, "(?:_|\\.)"),
                      full.names = TRUE, perl = TRUE)
  if (length(files) != 1) stop("Expected one gene-set file for ", stub, " top", top_n)
  normalizePath(files, winslash = "/", mustWork = TRUE)
}

resolve_metagene_file <- function(path_value, gene_set_dir, program_name) {
  candidates <- unique(c(
    path_value,
    file.path(gene_set_dir, basename(path_value)),
    file.path(gene_set_dir, paste0(safe_name(program_name), ".tsv"))
  ))
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) stop("Cannot find gene set for ", program_name)
  normalizePath(hit[1], winslash = "/", mustWork = TRUE)
}

save_plot_pair <- function(p, path_no_ext, width, height, dpi = 600) {
  dir.create(dirname(path_no_ext), recursive = TRUE, showWarnings = FALSE)
  paper_ggsave(paste0(path_no_ext, ".pdf"), p, width = width, height = height, bg = "white")
  paper_ggsave(paste0(path_no_ext, ".png"), p, width = width, height = height, dpi = dpi, bg = "white")
}
