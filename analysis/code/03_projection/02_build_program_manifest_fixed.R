#### 02. Build selected program manifest ####

.get_script_dir <- function() {
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(ofile) || !nzchar(ofile)) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  dirname(normalizePath(ofile, winslash = "/", mustWork = TRUE))
}
.script_dir <- .get_script_dir()

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

source(file.path(.script_dir, "00_config.R"), local = FALSE)
source(file.path(.script_dir, "01_shared_functions.R"), local = FALSE)

# Find exactly one fixed DEG/WGCNA gene-set file.
# list.files() only lists TSV files; grepl() performs the filename filtering.
find_fixed_gene_set <- function(define_dir, folder, stub, top_n) {
  gene_set_dir <- file.path(define_dir, folder, "gene_sets")
  if (!dir.exists(gene_set_dir)) stop("Gene-set directory does not exist: ", gene_set_dir)

  files <- list.files(
    gene_set_dir,
    pattern = "\\.tsv$",
    full.names = TRUE
  )

  pattern <- paste0("^", stub, "_top", as.integer(top_n), "(_|\\.)")
  hits <- files[grepl(pattern, basename(files))]

  if (length(hits) != 1) {
    stop(
      "Expected exactly one file for ", stub, " top", top_n,
      ", but found ", length(hits), ":\n",
      paste(hits, collapse = "\n")
    )
  }

  normalizePath(hits[1], winslash = "/", mustWork = TRUE)
}

program_parts <- list()

#### 02.1 DEG programs ####
if (isTRUE(run_program_class[["DEG"]])) {
  deg_specs <- tribble(
    ~program_direction, ~folder,  ~stub,
    "HighCHD",         "DEGup",   "HighCHD_DEGup",
    "LowCHD",          "DEGdown", "LowCHD_DEGdown"
  )

  program_parts$DEG <- bind_rows(lapply(as.integer(program_top_n$DEG), function(top_n) {
    bind_rows(lapply(seq_len(nrow(deg_specs)), function(i) {
      gene_set_file <- find_fixed_gene_set(
        define_dir = define_dir,
        folder = deg_specs$folder[i],
        stub = deg_specs$stub[i],
        top_n = top_n
      )
      gene_set <- read_gene_set_file(gene_set_file)

      tibble(
        program_id = unique(gene_set$program_name)[1],
        program_class = "DEG",
        program_direction = deg_specs$program_direction[i],
        seed_gene = NA_character_,
        context = NA_character_,
        top_n = top_n,
        n_genes_exported = nrow(gene_set),
        gene_set_file = gene_set_file
      )
    }))
  }))
}

#### 02.2 WGCNA programs ####
if (isTRUE(run_program_class[["WGCNA"]])) {
  wgcna_specs <- tribble(
    ~program_direction, ~folder,          ~stub,
    "CHD_positive",     "WGCNAdarkgreen", "CHDpos_WGCNAdarkgreen",
    "CHD_negative",     "WGCNAmagenta",   "CHDneg_WGCNAmagenta"
  )

  program_parts$WGCNA <- bind_rows(lapply(as.integer(program_top_n$WGCNA), function(top_n) {
    bind_rows(lapply(seq_len(nrow(wgcna_specs)), function(i) {
      gene_set_file <- find_fixed_gene_set(
        define_dir = define_dir,
        folder = wgcna_specs$folder[i],
        stub = wgcna_specs$stub[i],
        top_n = top_n
      )
      gene_set <- read_gene_set_file(gene_set_file)

      tibble(
        program_id = unique(gene_set$program_name)[1],
        program_class = "WGCNA",
        program_direction = wgcna_specs$program_direction[i],
        seed_gene = NA_character_,
        context = NA_character_,
        top_n = top_n,
        n_genes_exported = nrow(gene_set),
        gene_set_file = gene_set_file
      )
    }))
  }))
}

#### 02.3 Metagene programs ####
if (isTRUE(run_program_class[["metagene"]])) {
  index_file <- if (
    isTRUE(use_metagene_first_mapping_whitelist) &&
      file.exists(metagene_first_mapping_index)
  ) {
    metagene_first_mapping_index
  } else {
    metagene_full_index
  }

  if (!file.exists(index_file)) stop("Metagene index does not exist: ", index_file)

  metagene_index <- read.csv(
    index_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required_cols <- c("program_name", "seed_gene", "context", "gene_set_file")
  missing_cols <- setdiff(required_cols, colnames(metagene_index))
  if (length(missing_cols) > 0) {
    stop("Metagene index is missing columns: ", paste(missing_cols, collapse = ", "))
  }

  top_col <- intersect(
    c("top_n_requested", "top_n", "requested_top_n"),
    colnames(metagene_index)
  )
  if (length(top_col) == 0) stop("Metagene index has no top_n column")

  metagene_index <- metagene_index |>
    mutate(
      program_name = trimws(as.character(.data$program_name)),
      seed_gene = trimws(as.character(.data$seed_gene)),
      context = trimws(as.character(.data$context)),
      top_n_use = as.integer(.data[[top_col[1]]])
    ) |>
    filter(
      .data$top_n_use %in% as.integer(program_top_n$metagene),
      .data$context %in% metagene_contexts,
      .data$seed_gene %in% selected_seed_genes
    )

  if (nrow(metagene_index) == 0) {
    stop("No metagene programs remain after topN/context filtering")
  }

  program_parts$metagene <- bind_rows(lapply(seq_len(nrow(metagene_index)), function(i) {
    gene_set_file <- resolve_metagene_file(
      path_value = metagene_index$gene_set_file[i],
      gene_set_dir = metagene_gene_set_dir,
      program_name = metagene_index$program_name[i]
    )
    gene_set <- read_gene_set_file(gene_set_file)

    tibble(
      program_id = metagene_index$program_name[i],
      program_class = "metagene",
      program_direction = "positive_correlation",
      seed_gene = metagene_index$seed_gene[i],
      context = metagene_index$context[i],
      top_n = metagene_index$top_n_use[i],
      n_genes_exported = nrow(gene_set),
      gene_set_file = gene_set_file
    )
  }))
}

#### 02.4 Combine and export ####
manifest <- bind_rows(program_parts) |>
  mutate(
    program_id = as.character(.data$program_id),
    top_n = as.integer(.data$top_n),
    manifest_key = paste(
      .data$program_class,
      .data$program_id,
      ifelse(is.na(.data$seed_gene), "NA", .data$seed_gene),
      ifelse(is.na(.data$context), "NA", .data$context),
      .data$top_n,
      sep = "__"
    )
  ) |>
  arrange(
    factor(.data$program_class, levels = c("DEG", "WGCNA", "metagene")),
    .data$top_n,
    .data$seed_gene,
    .data$context,
    .data$program_id
  )

if (nrow(manifest) == 0) stop("No programs were selected")
if (anyDuplicated(manifest$manifest_key)) {
  duplicated_keys <- unique(manifest$manifest_key[duplicated(manifest$manifest_key)])
  stop("Duplicated program definitions:\n", paste(duplicated_keys, collapse = "\n"))
}
if (any(!file.exists(manifest$gene_set_file))) stop("One or more gene-set files do not exist")
if (any(manifest$n_genes_exported < 1)) stop("One or more gene sets are empty")

out_dir <- file.path(projection_root, "00.manifest")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, "selected_program_manifest.csv")

write.csv(
  manifest,
  out_file,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

message("Manifest written: ", out_file)
print(table(manifest$program_class, manifest$top_n))
