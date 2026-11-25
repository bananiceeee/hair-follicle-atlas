#============================================================
# 01_build_seed_gene_centered_metagenes.R
#
# Project: goat CHD / hair-density metagene analysis
#
# Purpose
#   Construct seed gene-centered metagenes from the published goat dorsal-skin
#   bulk FPKM matrix (Table S5), following the Taylor et al. strategy:
#   genes are ranked by their Spearman correlation with each seed gene within
#   a defined bulk-tissue context.
#
# Final analysis design
#   1. Convert Ensembl IDs to Gene symbols using Capra hircus Ensembl release 115.
#   2. Resolve duplicated Gene symbols before correlation analysis.
#   3. Define one common eligible-gene universe using all 33 samples.
#   4. Calculate seed-to-gene Spearman correlations in:
#        - All samples (n = 33)
#        - High-CHD samples (n = 11)
#        - Low-CHD samples (n = 12)
#   5. Retain the seed gene itself, consistent with the original metagene script.
#   6. Export positively ranked top30, top50 and top100 metagenes only.
#   7. Calculate complementary correlation-network rewiring metrics:
#        delta_rho     = rho_HighCHD - rho_LowCHD
#        delta_abs_rho = abs(rho_HighCHD) - abs(rho_LowCHD)
#      and classify same-sign strength changes versus sign switches.
#      Negative-correlation metagenes are NOT constructed.
#   8. Evaluate metagene stability within each CHD context using:
#        - the complete context-specific sample set
#        - exhaustive leave-one-out subsets
#        - exhaustive leave-two-out subsets
#      Thus, High-CHD uses 11/10/9 samples and Low-CHD uses 12/11/10 samples.
#   9. Evaluate delta-rho stability by pairing High- and Low-CHD subsets
#      generated under the same perturbation scheme (leave-one-out or
#      leave-two-out).
#  10. Save tables/logs only. All plots belong in 01_plot_program_define.R.
#
# Important interpretation
#   - A metagene is an extended seed-associated coexpression network.
#   - It does not imply direct regulation or causality.
#   - delta_rho retains correlation direction and is sensitive to sign switches.
#   - delta_abs_rho compares correlation strength while ignoring sign.
#   - Neither metric is differential expression or a causal density effect.
#============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(tidyr)
  library(purrr)
})

#============================================================
# 0. Paths and parameters
#============================================================

project_dir <- "D:/Desktop/water"

work_dir <- file.path(
  project_dir,
  "AROH_thesis_archive/results/program_definition_three_seed/seed_gene_to_metagene"
)

output_dirs <- c(
  "gene_sets",
  "tables",
  "tables/per_seed",
  "tables/stability",
  "tables/rewiring",
  "logs",
  "scripts"
)

for (subdir in output_dirs) {
  dir.create(file.path(work_dir, subdir), recursive = TRUE, showWarnings = FALSE)
}

bulk_xlsx <- file.path(
  project_dir,
  "01.data/public/density_RNAseq/ZR-2025-034-Supplementary_Table S1-S14.xlsx"
)

bulk_sheet <- "Table_S5"

id_map_file <- file.path(
  project_dir,
  "01.data/reference/Capra_hircus_ARS1_release115_EnsemblID_to_symbol.tsv"
)

seed_genes <- c("ATP6V1B1", "GJA1", "GPRC5D")

# All three sizes are exported. The primary size is not pre-specified.
metagene_sizes <- c(30, 50, 100)

cor_method <- "spearman"
include_seed_gene <- TRUE

# One common eligible-gene universe is defined using all 33 samples.
min_mean_fpkm_all <- 1
min_detection_rate_all <- 0.20   # proportion of samples with FPKM > 0
min_unique_values_context <- 3

# delta-rho stability settings.
# Leave-one-out uses all 11 x 12 = 132 High-vs-Low subset pairs.
# Leave-two-out has 55 x 66 = 3630 possible pairs; sample reproducibly
# to reduce output size and memory use.
n_delta_pairs_leave2 <- 1000
delta_random_seed <- 37

# Numerical tolerance used when classifying near-zero correlations.
rho_zero_tolerance <- 1e-12

#============================================================
# 1. Utility functions
#============================================================

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("__+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

find_sheet <- function(xlsx_file, target) {
  sheets <- readxl::excel_sheets(xlsx_file)
  if (target %in% sheets) return(target)

  target_clean <- tolower(gsub("[^a-zA-Z0-9]", "", target))
  sheets_clean <- tolower(gsub("[^a-zA-Z0-9]", "", sheets))

  hit <- sheets[which(sheets_clean == target_clean)]
  if (length(hit) == 0) hit <- sheets[grepl(target_clean, sheets_clean)]

  if (length(hit) == 0) {
    stop(
      "Cannot find sheet: ", target,
      "\nAvailable sheets:\n", paste(sheets, collapse = "\n")
    )
  }

  hit[1]
}

write_tsv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.table(
    x,
    file = file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}

write_csv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, file = file, row.names = FALSE, na = "NA")
}

write_gene_set <- function(gene_tbl, out_file, program_name) {
  required_cols <- c("Gene.symbol", "rho", "p_value", "FDR", "rank_rho", "is_seed_gene")
  missing_cols <- setdiff(required_cols, colnames(gene_tbl))
  if (length(missing_cols) > 0) {
    stop("write_gene_set missing columns: ", paste(missing_cols, collapse = ", "))
  }

  out_tbl <- gene_tbl %>%
    transmute(
      program_name = program_name,
      rank = seq_len(n()),
      gene = Gene.symbol,
      rho = rho,
      p_value = p_value,
      FDR = FDR,
      rank_rho = rank_rho,
      is_seed_gene = is_seed_gene
    )

  write_tsv(out_tbl, out_file)
  invisible(out_tbl)
}

read_id_map <- function(id_map_file) {
  if (!file.exists(id_map_file)) stop("ID map does not exist: ", id_map_file)

  id_map <- read.delim(
    id_map_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required_cols <- c("Ensembl_ID", "Gene.symbol")
  missing_cols <- setdiff(required_cols, colnames(id_map))
  if (length(missing_cols) > 0) {
    stop(
      "ID map is missing columns: ", paste(missing_cols, collapse = ", "),
      "\nCurrent columns: ", paste(colnames(id_map), collapse = ", ")
    )
  }

  id_map %>%
    mutate(
      Ensembl_ID = as.character(Ensembl_ID),
      Gene.symbol = as.character(Gene.symbol),
      gene_biotype = if ("gene_biotype" %in% colnames(.)) {
        as.character(gene_biotype)
      } else {
        NA_character_
      }
    ) %>%
    filter(
      !is.na(Ensembl_ID), Ensembl_ID != "",
      !is.na(Gene.symbol), Gene.symbol != "", Gene.symbol != "NA"
    ) %>%
    distinct(Ensembl_ID, .keep_all = TRUE)
}

#============================================================
# 2. Read Table S5 FPKM matrix
#============================================================

read_table_s5_fpkm <- function(xlsx_file, sheet) {
  sheet_use <- find_sheet(xlsx_file, sheet)

  raw <- readxl::read_excel(
    path = xlsx_file,
    sheet = sheet_use,
    col_names = FALSE
  ) %>%
    as.data.frame()

  header_row <- which(trimws(as.character(raw[[1]])) == "Ensembl_ID")[1]
  if (is.na(header_row)) {
    stop("The Ensembl_ID header row was not found in Table S5.")
  }

  group_row <- header_row
  sample_row <- header_row + 1
  data_start <- header_row + 2

  sample_groups <- as.character(unlist(raw[group_row, -1])) %>% str_trim()
  sample_ids <- as.character(unlist(raw[sample_row, -1])) %>% str_trim()

  if (any(is.na(sample_ids) | sample_ids == "")) {
    stop("Empty sample IDs were found in Table S5.")
  }
  if (anyDuplicated(sample_ids)) {
    stop("Duplicated sample IDs were found: ", paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", "))
  }

  expr_df <- raw[data_start:nrow(raw), , drop = FALSE]
  colnames(expr_df) <- c("Ensembl_ID", sample_ids)

  expr_df <- expr_df %>%
    mutate(Ensembl_ID = as.character(Ensembl_ID)) %>%
    filter(!is.na(Ensembl_ID), Ensembl_ID != "")

  expr_mat <- expr_df %>%
    select(-Ensembl_ID) %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(as.character(.x))))) %>%
    as.matrix()

  rownames(expr_mat) <- expr_df$Ensembl_ID

  if (anyNA(expr_mat)) {
    warning("NA values were introduced or present in the FPKM matrix.")
  }

  sample_info <- tibble(
    sample_id = sample_ids,
    CHD_group = sample_groups,
    CHD_ordinal = case_when(
      CHD_group == "Low-CHD" ~ 1,
      CHD_group == "Med-CHD" ~ 2,
      CHD_group == "High-CHD" ~ 3,
      TRUE ~ NA_real_
    )
  )

  expected_groups <- c("Low-CHD", "Med-CHD", "High-CHD")
  unexpected_groups <- setdiff(unique(sample_info$CHD_group), expected_groups)
  if (length(unexpected_groups) > 0) {
    warning("Unexpected CHD group labels: ", paste(unexpected_groups, collapse = ", "))
  }

  if (ncol(expr_mat) != nrow(sample_info)) {
    stop("Expression matrix columns do not match sample_info rows.")
  }

  list(
    expr_mat = expr_mat,
    sample_info = sample_info,
    sheet = sheet_use
  )
}

bulk_data <- read_table_s5_fpkm(bulk_xlsx, bulk_sheet)
fpkm_ensembl <- bulk_data$expr_mat
sample_info <- bulk_data$sample_info

write_csv(sample_info, file.path(work_dir, "tables", "Table_S5_sample_info_parsed.csv"))

message("Table S5 loaded: ", nrow(fpkm_ensembl), " Ensembl rows x ", ncol(fpkm_ensembl), " samples")
print(table(sample_info$CHD_group, useNA = "ifany"))

#============================================================
# 3. Ensembl ID -> Gene symbol and symbol-level deduplication
#============================================================

id_map <- read_id_map(id_map_file)

ensembl_gene_info <- tibble(
  Ensembl_ID = rownames(fpkm_ensembl),
  mean_fpkm_all = rowMeans(fpkm_ensembl, na.rm = TRUE),
  detection_rate_all = rowMeans(fpkm_ensembl > 0, na.rm = TRUE)
) %>%
  left_join(
    id_map %>% select(Ensembl_ID, Gene.symbol, gene_biotype),
    by = "Ensembl_ID"
  )

# One representative Ensembl ID per Gene symbol:
# retain the record with the highest mean FPKM across all 33 samples.
symbol_representatives <- ensembl_gene_info %>%
  filter(!is.na(Gene.symbol), Gene.symbol != "", Gene.symbol != "NA") %>%
  arrange(Gene.symbol, desc(mean_fpkm_all), Ensembl_ID) %>%
  group_by(Gene.symbol) %>%
  mutate(
    n_ensembl_per_symbol = n(),
    symbol_record_rank = row_number()
  ) %>%
  ungroup()

symbol_dedup_audit <- symbol_representatives
symbol_representatives <- symbol_representatives %>%
  filter(symbol_record_rank == 1)

selected_ensembl <- symbol_representatives$Ensembl_ID
fpkm_symbol <- fpkm_ensembl[selected_ensembl, , drop = FALSE]
rownames(fpkm_symbol) <- symbol_representatives$Gene.symbol

# Keep the same order between matrix and annotation.
symbol_representatives <- symbol_representatives %>%
  slice(match(rownames(fpkm_symbol), Gene.symbol))

mapping_summary <- tibble(
  source_table = "Table_S5_FPKM",
  n_raw_ensembl_rows = nrow(fpkm_ensembl),
  n_mapped_ensembl_rows = sum(!is.na(ensembl_gene_info$Gene.symbol) & ensembl_gene_info$Gene.symbol != ""),
  mapping_rate_percent = round(100 * n_mapped_ensembl_rows / n_raw_ensembl_rows, 2),
  n_unique_gene_symbols_before_dedup = n_distinct(na.omit(ensembl_gene_info$Gene.symbol)),
  n_symbol_rows_after_dedup = nrow(fpkm_symbol),
  n_symbols_with_multiple_ensembl_ids = sum(symbol_dedup_audit$n_ensembl_per_symbol > 1 & symbol_dedup_audit$symbol_record_rank == 1),
  id_map_file = id_map_file
)

write_csv(ensembl_gene_info, file.path(work_dir, "tables", "Table_S5_gene_id_mapping_release115.csv"))
write_csv(symbol_dedup_audit, file.path(work_dir, "tables", "Gene_symbol_deduplication_audit.csv"))
write_csv(symbol_representatives, file.path(work_dir, "tables", "Gene_symbol_representatives.csv"))
write_csv(mapping_summary, file.path(work_dir, "tables", "Table_S5_id_mapping_summary_release115.csv"))

print(mapping_summary)

#============================================================
# 4. Define one common eligible-gene universe
#============================================================

symbol_qc <- tibble(
  Gene.symbol = rownames(fpkm_symbol),
  mean_fpkm_all = rowMeans(fpkm_symbol, na.rm = TRUE),
  median_fpkm_all = apply(fpkm_symbol, 1, median, na.rm = TRUE),
  detection_rate_all = rowMeans(fpkm_symbol > 0, na.rm = TRUE),
  detection_rate_fpkm_ge_1_all = rowMeans(fpkm_symbol >= 1, na.rm = TRUE),
  sd_log2_fpkm_all = apply(log2(fpkm_symbol + 1), 1, sd, na.rm = TRUE),
  n_unique_values_all = apply(fpkm_symbol, 1, function(x) length(unique(x[is.finite(x)])))
) %>%
  left_join(
    symbol_representatives %>%
      select(Gene.symbol, Ensembl_ID, gene_biotype, n_ensembl_per_symbol),
    by = "Gene.symbol"
  ) %>%
  mutate(
    is_seed_gene = Gene.symbol %in% seed_genes,
    passes_mean_filter = mean_fpkm_all >= min_mean_fpkm_all,
    passes_detection_filter = detection_rate_all >= min_detection_rate_all,
    eligible_by_filter = passes_mean_filter & passes_detection_filter,
    forced_seed_inclusion = is_seed_gene & !eligible_by_filter,
    eligible_gene = eligible_by_filter | is_seed_gene
  )

# Frozen background preserves the adopted metagene ranks/FDR when selecting
# three seeds from the historical run. Seed identity itself is now only three.
frozen_background_file <- file.path(project_dir,
  "02.progress/01.progress_define/seed_gene_to_metagene/tables/eligible_gene_universe_with_QC.csv")
if (!file.exists(frozen_background_file)) stop("Missing frozen metagene background")
frozen_background <- read.csv(frozen_background_file, check.names = FALSE)
frozen_background_genes <- frozen_background$Gene.symbol[as.logical(frozen_background$eligible_gene)]
if (!all(frozen_background_genes %in% symbol_qc$Gene.symbol)) stop("Frozen background genes missing after mapping")
symbol_qc$eligible_gene <- symbol_qc$Gene.symbol %in% frozen_background_genes
symbol_qc$frozen_background_retained <- symbol_qc$eligible_gene & !symbol_qc$eligible_by_filter

missing_seed_symbols <- setdiff(seed_genes, rownames(fpkm_symbol))
if (length(missing_seed_symbols) > 0) {
  stop(
    "The following seed genes are absent after release115 mapping and symbol deduplication:\n",
    paste(missing_seed_symbols, collapse = ", ")
  )
}

eligible_genes <- symbol_qc %>%
  filter(eligible_gene) %>%
  pull(Gene.symbol)

fpkm_eligible <- fpkm_symbol[eligible_genes, , drop = FALSE]
log2_fpkm_eligible <- log2(fpkm_eligible + 1)

eligible_summary <- tibble(
  n_symbol_rows = nrow(fpkm_symbol),
  n_eligible_genes = length(eligible_genes),
  min_mean_fpkm_all = min_mean_fpkm_all,
  min_detection_rate_all = min_detection_rate_all,
  n_forced_seed_inclusions = sum(symbol_qc$forced_seed_inclusion),
  n_frozen_background_exceptions = sum(symbol_qc$frozen_background_retained),
  all_seed_genes_present = all(seed_genes %in% eligible_genes)
)

write_csv(symbol_qc, file.path(work_dir, "tables", "eligible_gene_universe_with_QC.csv"))
write_csv(eligible_summary, file.path(work_dir, "tables", "eligible_gene_universe_summary.csv"))

message("Eligible gene universe: ", length(eligible_genes), " Gene symbols")
print(eligible_summary)

#============================================================
# 5. Correlation and QC functions
#============================================================

context_sample_ids <- list(
  All = sample_info$sample_id,
  HighCHD = sample_info$sample_id[sample_info$CHD_group == "High-CHD"],
  LowCHD = sample_info$sample_id[sample_info$CHD_group == "Low-CHD"]
)

expected_group_counts <- c(
  "High-CHD" = 11,
  "Low-CHD" = 12,
  "Med-CHD" = 10
)

observed_group_counts <- table(sample_info$CHD_group)
missing_expected_groups <- setdiff(names(expected_group_counts), names(observed_group_counts))

if (length(missing_expected_groups) > 0) {
  stop(
    "Missing expected CHD groups: ",
    paste(missing_expected_groups, collapse = ", ")
  )
}

observed_expected_order <- as.numeric(observed_group_counts[names(expected_group_counts)])
names(observed_expected_order) <- names(expected_group_counts)

if (!all(unname(observed_expected_order) == unname(expected_group_counts))) {
  stop(
    "Unexpected CHD sample counts. Expected: ",
    paste(names(expected_group_counts), expected_group_counts, sep = "=", collapse = ", "),
    "; observed: ",
    paste(names(observed_expected_order), observed_expected_order, sep = "=", collapse = ", "),
    "."
  )
}

if (sum(observed_group_counts) != 33) {
  stop("Expected 33 total samples, observed ", sum(observed_group_counts), ".")
}

message("Confirmed CHD sample counts:")
print(observed_group_counts)

# Vectorized seed-to-all-gene Spearman correlations.
# stats::cor ranks each variable internally when method = "spearman".
calc_seed_cor_vector <- function(expr_mat, seed_gene, samples_use) {
  samples_use <- intersect(samples_use, colnames(expr_mat))
  if (length(samples_use) < 3) {
    return(rep(NA_real_, nrow(expr_mat)) %>% setNames(rownames(expr_mat)))
  }

  x <- expr_mat[, samples_use, drop = FALSE]
  seed_x <- as.numeric(x[seed_gene, , drop = TRUE])

  if (length(unique(seed_x[is.finite(seed_x)])) < min_unique_values_context || sd(seed_x, na.rm = TRUE) == 0) {
    return(rep(NA_real_, nrow(expr_mat)) %>% setNames(rownames(expr_mat)))
  }

  rho <- suppressWarnings(
    as.numeric(cor(t(x), seed_x, method = cor_method, use = "pairwise.complete.obs"))
  )
  names(rho) <- rownames(expr_mat)
  rho
}

# Approximate two-sided p value for a correlation coefficient.
# For small n and ties this is a quality-control approximation, not an exact test.
approx_cor_p_value <- function(rho, n) {
  out <- rep(NA_real_, length(rho))
  ok <- is.finite(rho) & n > 2
  r <- pmin(pmax(rho[ok], -1 + 1e-15), 1 - 1e-15)
  t_stat <- r * sqrt((n - 2) / pmax(1 - r^2, .Machine$double.eps))
  out[ok] <- 2 * pt(-abs(t_stat), df = n - 2)
  out[is.finite(rho) & abs(rho) >= 1 - 1e-15] <- 0
  out
}

calc_context_gene_qc <- function(raw_fpkm_mat, log_expr_mat, samples_use, context_name) {
  samples_use <- intersect(samples_use, colnames(raw_fpkm_mat))
  raw_x <- raw_fpkm_mat[, samples_use, drop = FALSE]
  log_x <- log_expr_mat[, samples_use, drop = FALSE]

  tibble(
    Gene.symbol = rownames(raw_x),
    context = context_name,
    n_samples = length(samples_use),
    mean_fpkm_context = rowMeans(raw_x, na.rm = TRUE),
    median_fpkm_context = apply(raw_x, 1, median, na.rm = TRUE),
    detection_rate_context = rowMeans(raw_x > 0, na.rm = TRUE),
    detection_rate_fpkm_ge_1_context = rowMeans(raw_x >= 1, na.rm = TRUE),
    sd_log2_fpkm_context = apply(log_x, 1, sd, na.rm = TRUE),
    n_unique_values_context = apply(log_x, 1, function(z) length(unique(z[is.finite(z)])))
  )
}

calc_seed_context_result <- function(seed_gene, context_name, samples_use) {
  rho <- calc_seed_cor_vector(log2_fpkm_eligible, seed_gene, samples_use)
  n_samples <- length(intersect(samples_use, colnames(log2_fpkm_eligible)))
  p_value <- approx_cor_p_value(rho, n_samples)
  FDR <- p.adjust(p_value, method = "BH")

  context_qc <- calc_context_gene_qc(
    raw_fpkm_mat = fpkm_eligible,
    log_expr_mat = log2_fpkm_eligible,
    samples_use = samples_use,
    context_name = context_name
  )

  result <- tibble(
    seed_gene = seed_gene,
    context = context_name,
    candidate_gene = names(rho),
    rho = as.numeric(rho),
    p_value = p_value,
    FDR = FDR,
    n_samples = n_samples
  ) %>%
    left_join(
      context_qc %>% rename(candidate_gene = Gene.symbol),
      by = c("candidate_gene", "context", "n_samples")
    ) %>%
    left_join(
      symbol_qc %>%
        select(
          candidate_gene = Gene.symbol,
          mean_fpkm_all,
          detection_rate_all,
          sd_log2_fpkm_all,
          Ensembl_ID,
          gene_biotype
        ),
      by = "candidate_gene"
    ) %>%
    mutate(
      is_seed_gene = candidate_gene == seed_gene,
      correlation_calculable = is.finite(rho)
    ) %>%
    arrange(desc(rho), candidate_gene) %>%
    mutate(
      rank_rho = if_else(is.finite(rho), row_number(), NA_integer_)
    ) %>%
    rename(Gene.symbol = candidate_gene)

  seed_qc <- result %>%
    filter(Gene.symbol == seed_gene) %>%
    transmute(
      seed_gene = seed_gene,
      context = context,
      n_samples = n_samples,
      mean_fpkm = mean_fpkm_context,
      median_fpkm = median_fpkm_context,
      detection_rate_fpkm_gt_0 = detection_rate_context,
      detection_rate_fpkm_ge_1 = detection_rate_fpkm_ge_1_context,
      sd_log2_fpkm = sd_log2_fpkm_context,
      n_unique_expression_values = n_unique_values_context,
      seed_self_rho = rho,
      correlation_calculable = correlation_calculable
    )

  list(result = result, seed_qc = seed_qc)
}

extract_top_metagene <- function(cor_tbl, top_n) {
  tbl <- cor_tbl %>%
    filter(is.finite(rho)) %>%
    arrange(desc(rho), Gene.symbol)

  if (!include_seed_gene) {
    tbl <- tbl %>% filter(!is_seed_gene)
  }

  # Positive metagenes only. The seed itself has rho = 1 and is retained.
  tbl %>%
    filter(rho > 0 | is_seed_gene) %>%
    slice_head(n = top_n)
}

#============================================================
# 6. Full-sample correlations and top30/top50/top100 metagenes
#============================================================

full_correlation_results <- list()
seed_qc_results <- list()
metagene_gene_sets <- list()
metagene_index <- list()

for (seed_gene in seed_genes) {
  message("Full correlation analysis: ", seed_gene)

  seed_context_results <- list()

  for (context_name in names(context_sample_ids)) {
    one <- calc_seed_context_result(
      seed_gene = seed_gene,
      context_name = context_name,
      samples_use = context_sample_ids[[context_name]]
    )

    cor_tbl <- one$result
    seed_context_results[[context_name]] <- cor_tbl
    full_correlation_results[[paste(seed_gene, context_name, sep = "__")]] <- cor_tbl
    seed_qc_results[[paste(seed_gene, context_name, sep = "__")]] <- one$seed_qc

    per_seed_file <- file.path(
      work_dir, "tables", "per_seed",
      paste0(safe_name(seed_gene), "_", context_name, "_full_correlations.csv")
    )
    write_csv(cor_tbl, per_seed_file)

    for (top_n in metagene_sizes) {
      top_tbl <- extract_top_metagene(cor_tbl, top_n)
      program_name <- paste(seed_gene, context_name, paste0("top", top_n), sep = "_")

      gene_set_file <- file.path(
        work_dir, "gene_sets",
        paste0(safe_name(program_name), ".tsv")
      )
      write_gene_set(top_tbl, gene_set_file, program_name)

      metagene_gene_sets[[program_name]] <- top_tbl$Gene.symbol
      metagene_index[[program_name]] <- tibble(
        program_name = program_name,
        seed_gene = seed_gene,
        context = context_name,
        top_n_requested = top_n,
        actual_n_genes = nrow(top_tbl),
        contains_seed = seed_gene %in% top_tbl$Gene.symbol,
        seed_rank = match(seed_gene, top_tbl$Gene.symbol),
        min_rho = ifelse(nrow(top_tbl) > 0, min(top_tbl$rho, na.rm = TRUE), NA_real_),
        median_rho = ifelse(nrow(top_tbl) > 0, median(top_tbl$rho, na.rm = TRUE), NA_real_),
        max_rho = ifelse(nrow(top_tbl) > 0, max(top_tbl$rho, na.rm = TRUE), NA_real_),
        n_FDR_lt_0_05 = sum(top_tbl$FDR < 0.05, na.rm = TRUE),
        n_FDR_lt_0_10 = sum(top_tbl$FDR < 0.10, na.rm = TRUE),
        gene_set_file = gene_set_file
      )
    }
  }
}

all_full_correlations <- bind_rows(full_correlation_results)
all_seed_qc <- bind_rows(seed_qc_results)
metagene_index_tbl <- bind_rows(metagene_index)

write_csv(all_full_correlations, file.path(work_dir, "tables", "all_seed_context_full_correlations_long.csv"))
write_csv(all_seed_qc, file.path(work_dir, "tables", "seed_gene_context_QC.csv"))
write_csv(metagene_index_tbl, file.path(work_dir, "tables", "metagene_gene_set_index.csv"))

#============================================================
# 7. High-vs-Low correlation-network rewiring
#============================================================

classify_rewiring_pattern <- function(
    rho_high,
    rho_low,
    tol = rho_zero_tolerance
) {
  high_sign <- case_when(
    !is.finite(rho_high) ~ NA_character_,
    rho_high > tol ~ "positive",
    rho_high < -tol ~ "negative",
    TRUE ~ "near_zero"
  )

  low_sign <- case_when(
    !is.finite(rho_low) ~ NA_character_,
    rho_low > tol ~ "positive",
    rho_low < -tol ~ "negative",
    TRUE ~ "near_zero"
  )

  delta_abs <- abs(rho_high) - abs(rho_low)

  case_when(
    is.na(high_sign) | is.na(low_sign) ~ "not_calculable",

    high_sign == "positive" & low_sign == "negative" ~
      "High_positive_Low_negative",

    high_sign == "negative" & low_sign == "positive" ~
      "High_negative_Low_positive",

    high_sign == "positive" & low_sign == "positive" &
      delta_abs > tol ~
      "Positive_both_High_stronger",

    high_sign == "positive" & low_sign == "positive" &
      delta_abs < -tol ~
      "Positive_both_Low_stronger",

    high_sign == "negative" & low_sign == "negative" &
      delta_abs > tol ~
      "Negative_both_High_stronger",

    high_sign == "negative" & low_sign == "negative" &
      delta_abs < -tol ~
      "Negative_both_Low_stronger",

    high_sign == "near_zero" & low_sign == "near_zero" ~
      "Near_zero_both",

    abs(delta_abs) <= tol ~
      "Similar_absolute_strength",

    delta_abs > tol ~
      "High_stronger_with_near_zero",

    delta_abs < -tol ~
      "Low_stronger_with_near_zero",

    TRUE ~ "Unclassified"
  )
}

rewiring_results <- list()

for (seed_gene in seed_genes) {
  high_tbl <- full_correlation_results[[paste(seed_gene, "HighCHD", sep = "__")]] %>%
    select(
      Gene.symbol,
      rho_HighCHD = rho,
      p_HighCHD = p_value,
      FDR_HighCHD = FDR,
      rank_HighCHD = rank_rho
    )

  low_tbl <- full_correlation_results[[paste(seed_gene, "LowCHD", sep = "__")]] %>%
    select(
      Gene.symbol,
      rho_LowCHD = rho,
      p_LowCHD = p_value,
      FDR_LowCHD = FDR,
      rank_LowCHD = rank_rho
    )

  rewiring_tbl <- full_join(
    high_tbl,
    low_tbl,
    by = "Gene.symbol"
  ) %>%
    mutate(
      seed_gene = seed_gene,
      is_seed_gene = Gene.symbol == seed_gene,

      # Direction-sensitive difference.
      delta_rho = rho_HighCHD - rho_LowCHD,
      abs_delta_rho = abs(delta_rho),

      # Difference in correlation strength after ignoring the sign.
      delta_abs_rho =
        abs(rho_HighCHD) - abs(rho_LowCHD),
      abs_delta_abs_rho = abs(delta_abs_rho),

      rho_sign_switch = case_when(
        !is.finite(rho_HighCHD) |
          !is.finite(rho_LowCHD) ~ NA,
        rho_HighCHD > rho_zero_tolerance &
          rho_LowCHD < -rho_zero_tolerance ~ TRUE,
        rho_HighCHD < -rho_zero_tolerance &
          rho_LowCHD > rho_zero_tolerance ~ TRUE,
        TRUE ~ FALSE
      ),

      directional_shift = case_when(
        !is.finite(delta_rho) ~ "not_calculable",
        delta_rho > rho_zero_tolerance ~
          "Shift_toward_High_positive_direction",
        delta_rho < -rho_zero_tolerance ~
          "Shift_toward_Low_positive_direction",
        TRUE ~ "similar_directional_position"
      ),

      stronger_absolute_context = case_when(
        !is.finite(delta_abs_rho) ~ "not_calculable",
        delta_abs_rho > rho_zero_tolerance ~ "HighCHD",
        delta_abs_rho < -rho_zero_tolerance ~ "LowCHD",
        TRUE ~ "similar_absolute_strength"
      ),

      rewiring_pattern = classify_rewiring_pattern(
        rho_HighCHD,
        rho_LowCHD
      )
    ) %>%
    arrange(
      desc(rho_sign_switch),
      desc(abs_delta_rho),
      desc(abs_delta_abs_rho),
      Gene.symbol
    ) %>%
    select(
      seed_gene,
      Gene.symbol,
      is_seed_gene,
      rho_HighCHD,
      rho_LowCHD,
      delta_rho,
      delta_abs_rho,
      abs_delta_rho,
      abs_delta_abs_rho,
      rho_sign_switch,
      rewiring_pattern,
      directional_shift,
      stronger_absolute_context,
      everything()
    )

  rewiring_results[[seed_gene]] <- rewiring_tbl

  write_csv(
    rewiring_tbl,
    file.path(
      work_dir,
      "tables",
      "rewiring",
      paste0(
        safe_name(seed_gene),
        "_High_vs_Low_correlation_rewiring.csv"
      )
    )
  )
}

all_rewiring <- bind_rows(rewiring_results)

write_csv(
  all_rewiring,
  file.path(
    work_dir,
    "tables",
    "all_seed_High_vs_Low_correlation_rewiring.csv"
  )
)

#============================================================
# 8. Subsampling functions for metagene stability
#============================================================

make_sample_subsets <- function(sample_ids, n_omit) {
  n_full <- length(sample_ids)
  subset_size <- n_full - n_omit

  if (n_omit < 1) stop("n_omit must be at least 1")
  if (subset_size < 3) stop("Too few samples remain after omission")

  combn(sample_ids, subset_size, simplify = FALSE)
}

jaccard_index <- function(a, b) {
  a <- unique(a)
  b <- unique(b)
  union_n <- length(union(a, b))
  if (union_n == 0) return(NA_real_)
  length(intersect(a, b)) / union_n
}

safe_rank_correlation <- function(rho_subset, rho_full) {
  common <- intersect(names(rho_subset), names(rho_full))
  x <- rho_subset[common]
  y <- rho_full[common]
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

analyse_context_subsets <- function(seed_gene, context_name, sample_ids, n_omit, full_cor_tbl) {
  n_full <- length(sample_ids)
  subset_size <- n_full - n_omit
  scheme <- paste0("leave", n_omit)
  subsets <- make_sample_subsets(sample_ids, n_omit = n_omit)

  full_rho <- full_cor_tbl$rho
  names(full_rho) <- full_cor_tbl$Gene.symbol

  full_sets <- setNames(
    lapply(metagene_sizes, function(n) extract_top_metagene(full_cor_tbl, n)$Gene.symbol),
    paste0("top", metagene_sizes)
  )

  subset_rho_list <- vector("list", length(subsets))
  subset_metrics <- list()
  inclusion_records <- list()

  for (i in seq_along(subsets)) {
    samples_use <- subsets[[i]]
    subset_id <- paste0(context_name, "_", scheme, "_n", subset_size, "_", sprintf("%03d", i))

    rho_subset <- calc_seed_cor_vector(log2_fpkm_eligible, seed_gene, samples_use)
    subset_rho_list[[i]] <- rho_subset

    rank_cor <- safe_rank_correlation(rho_subset, full_rho)

    subset_tbl <- tibble(
      Gene.symbol = names(rho_subset),
      rho = as.numeric(rho_subset),
      is_seed_gene = names(rho_subset) == seed_gene
    ) %>%
      arrange(desc(rho), Gene.symbol)

    for (top_n in metagene_sizes) {
      set_full <- full_sets[[paste0("top", top_n)]]
      set_subset <- subset_tbl %>%
        filter(is.finite(rho), rho > 0 | is_seed_gene) %>%
        slice_head(n = top_n) %>%
        pull(Gene.symbol)

      set_full_no_seed <- setdiff(set_full, seed_gene)
      set_subset_no_seed <- setdiff(set_subset, seed_gene)

      subset_metrics[[length(subset_metrics) + 1]] <- tibble(
        seed_gene = seed_gene,
        context = context_name,
        subsampling_scheme = scheme,
        n_full = n_full,
        n_omitted = n_omit,
        subset_size = subset_size,
        subset_id = subset_id,
        omitted_samples = paste(setdiff(sample_ids, samples_use), collapse = ";"),
        top_n = top_n,
        actual_n_subset = length(set_subset),
        jaccard_including_seed = jaccard_index(set_full, set_subset),
        jaccard_excluding_seed = jaccard_index(set_full_no_seed, set_subset_no_seed),
        overlap_n_including_seed = length(intersect(set_full, set_subset)),
        overlap_n_excluding_seed = length(intersect(set_full_no_seed, set_subset_no_seed)),
        rho_rank_correlation_with_full = rank_cor
      )

      inclusion_records[[length(inclusion_records) + 1]] <- tibble(
        seed_gene = seed_gene,
        context = context_name,
        subsampling_scheme = scheme,
        n_full = n_full,
        n_omitted = n_omit,
        subset_size = subset_size,
        subset_id = subset_id,
        top_n = top_n,
        Gene.symbol = set_subset,
        is_seed_gene = set_subset == seed_gene
      )
    }
  }

  names(subset_rho_list) <- paste0(
    context_name, "_", scheme, "_n", subset_size, "_",
    sprintf("%03d", seq_along(subsets))
  )

  metrics_tbl <- bind_rows(subset_metrics)
  inclusion_long <- bind_rows(inclusion_records)

  inclusion_frequency <- inclusion_long %>%
    count(
      seed_gene, context, subsampling_scheme, n_full, n_omitted, subset_size,
      top_n, Gene.symbol, is_seed_gene, name = "n_selected"
    ) %>%
    mutate(
      n_subsets = length(subsets),
      inclusion_frequency = n_selected / n_subsets
    ) %>%
    arrange(
      seed_gene, context, subsampling_scheme, top_n,
      desc(inclusion_frequency), Gene.symbol
    )

  list(
    subset_definitions = tibble(
      context = context_name,
      subsampling_scheme = scheme,
      n_full = n_full,
      n_omitted = n_omit,
      subset_size = subset_size,
      subset_id = names(subset_rho_list),
      samples_used = vapply(subsets, paste, collapse = ";", FUN.VALUE = character(1)),
      omitted_samples = vapply(
        subsets,
        function(z) paste(setdiff(sample_ids, z), collapse = ";"),
        FUN.VALUE = character(1)
      )
    ),
    rho_list = subset_rho_list,
    metrics = metrics_tbl,
    inclusion_frequency = inclusion_frequency
  )
}

summarise_subset_metrics <- function(metrics_tbl) {
  metrics_tbl %>%
    group_by(
      seed_gene, context, subsampling_scheme, n_full, n_omitted, subset_size, top_n
    ) %>%
    summarise(
      n_subsets = n(),
      median_jaccard_including_seed = median(jaccard_including_seed, na.rm = TRUE),
      min_jaccard_including_seed = min(jaccard_including_seed, na.rm = TRUE),
      median_jaccard_excluding_seed = median(jaccard_excluding_seed, na.rm = TRUE),
      min_jaccard_excluding_seed = min(jaccard_excluding_seed, na.rm = TRUE),
      median_overlap_n_excluding_seed = median(overlap_n_excluding_seed, na.rm = TRUE),
      median_rho_rank_correlation_with_full = median(rho_rank_correlation_with_full, na.rm = TRUE),
      min_rho_rank_correlation_with_full = min(rho_rank_correlation_with_full, na.rm = TRUE),
      .groups = "drop"
    )
}

#============================================================
# 9. Exhaustive leave-one-out and leave-two-out stability
#============================================================

all_subset_metrics <- list()
all_inclusion_frequency <- list()
all_subset_definitions <- list()
subset_rho_cache <- list()

for (seed_gene in seed_genes) {
  message("Subsampling stability: ", seed_gene)

  for (context_name in c("HighCHD", "LowCHD")) {
    samples_context <- context_sample_ids[[context_name]]
    full_cor_tbl <- full_correlation_results[[paste(seed_gene, context_name, sep = "__")]]

    for (n_omit in c(1, 2)) {
      scheme <- paste0("leave", n_omit)
      result_subset <- analyse_context_subsets(
        seed_gene = seed_gene,
        context_name = context_name,
        sample_ids = samples_context,
        n_omit = n_omit,
        full_cor_tbl = full_cor_tbl
      )

      key <- paste(seed_gene, context_name, scheme, sep = "__")

      all_subset_metrics[[key]] <- result_subset$metrics
      all_inclusion_frequency[[key]] <- result_subset$inclusion_frequency
      all_subset_definitions[[key]] <- result_subset$subset_definitions %>%
        mutate(seed_gene = seed_gene, .before = 1)

      # Cache rho vectors temporarily for delta-rho stability.
      subset_rho_cache[[key]] <- result_subset$rho_list
    }
  }
}

subset_metrics_long <- bind_rows(all_subset_metrics)
inclusion_frequency_long <- bind_rows(all_inclusion_frequency)
subset_definitions_long <- bind_rows(all_subset_definitions)
subset_metrics_summary <- summarise_subset_metrics(subset_metrics_long)

write_csv(subset_definitions_long, file.path(work_dir, "tables", "stability", "subsample_definitions.csv"))
write_csv(subset_metrics_long, file.path(work_dir, "tables", "stability", "metagene_subsample_metrics_long.csv"))
write_csv(subset_metrics_summary, file.path(work_dir, "tables", "stability", "metagene_subsample_metrics_summary.csv"))
write_csv(inclusion_frequency_long, file.path(work_dir, "tables", "stability", "metagene_gene_inclusion_frequency.csv"))

#============================================================
# 10. Rewiring stability across High-vs-Low subset pairs
#============================================================

row_quantiles <- function(mat, probs) {
  t(
    apply(
      mat,
      1,
      quantile,
      probs = probs,
      na.rm = TRUE,
      names = FALSE,
      type = 7
    )
  )
}

classify_pair_pattern <- function(
    rho_high_mat,
    rho_low_mat,
    tol = rho_zero_tolerance
) {
  high_pos <- rho_high_mat > tol
  high_neg <- rho_high_mat < -tol
  low_pos <- rho_low_mat > tol
  low_neg <- rho_low_mat < -tol

  list(
    high_positive_low_negative =
      high_pos & low_neg,
    high_negative_low_positive =
      high_neg & low_pos,
    same_sign_positive =
      high_pos & low_pos,
    same_sign_negative =
      high_neg & low_neg,
    any_sign_switch =
      (high_pos & low_neg) |
      (high_neg & low_pos)
  )
}

summarise_rewiring_matrices <- function(
    high_mat,
    low_mat,
    seed_gene,
    subsampling_scheme,
    high_subset_size,
    low_subset_size,
    full_rewiring_tbl
) {
  delta_mat <- high_mat - low_mat
  delta_abs_mat <- abs(high_mat) - abs(low_mat)

  delta_q <- row_quantiles(
    delta_mat,
    probs = c(0.025, 0.50, 0.975)
  )

  delta_abs_q <- row_quantiles(
    delta_abs_mat,
    probs = c(0.025, 0.50, 0.975)
  )

  delta_positive_rate <- rowMeans(
    delta_mat > 0,
    na.rm = TRUE
  )

  delta_negative_rate <- rowMeans(
    delta_mat < 0,
    na.rm = TRUE
  )

  delta_abs_positive_rate <- rowMeans(
    delta_abs_mat > 0,
    na.rm = TRUE
  )

  delta_abs_negative_rate <- rowMeans(
    delta_abs_mat < 0,
    na.rm = TRUE
  )

  rho_high_positive_rate <- rowMeans(
    high_mat > rho_zero_tolerance,
    na.rm = TRUE
  )

  rho_high_negative_rate <- rowMeans(
    high_mat < -rho_zero_tolerance,
    na.rm = TRUE
  )

  rho_low_positive_rate <- rowMeans(
    low_mat > rho_zero_tolerance,
    na.rm = TRUE
  )

  rho_low_negative_rate <- rowMeans(
    low_mat < -rho_zero_tolerance,
    na.rm = TRUE
  )

  pair_pattern <- classify_pair_pattern(
    high_mat,
    low_mat
  )

  high_positive_low_negative_rate <- rowMeans(
    pair_pattern$high_positive_low_negative,
    na.rm = TRUE
  )

  high_negative_low_positive_rate <- rowMeans(
    pair_pattern$high_negative_low_positive,
    na.rm = TRUE
  )

  sign_switch_rate <- rowMeans(
    pair_pattern$any_sign_switch,
    na.rm = TRUE
  )

  tibble(
    seed_gene = seed_gene,
    Gene.symbol = rownames(delta_mat),
    subsampling_scheme = subsampling_scheme,
    high_subset_size = high_subset_size,
    low_subset_size = low_subset_size,
    n_subset_pairs = ncol(delta_mat),

    delta_rho_median = delta_q[, 2],
    delta_rho_ci_low = delta_q[, 1],
    delta_rho_ci_high = delta_q[, 3],
    delta_rho_positive_rate = delta_positive_rate,
    delta_rho_negative_rate = delta_negative_rate,

    delta_abs_rho_median = delta_abs_q[, 2],
    delta_abs_rho_ci_low = delta_abs_q[, 1],
    delta_abs_rho_ci_high = delta_abs_q[, 3],
    delta_abs_rho_positive_rate =
      delta_abs_positive_rate,
    delta_abs_rho_negative_rate =
      delta_abs_negative_rate,

    rho_high_positive_rate =
      rho_high_positive_rate,
    rho_high_negative_rate =
      rho_high_negative_rate,
    rho_low_positive_rate =
      rho_low_positive_rate,
    rho_low_negative_rate =
      rho_low_negative_rate,

    high_positive_low_negative_rate =
      high_positive_low_negative_rate,
    high_negative_low_positive_rate =
      high_negative_low_positive_rate,
    sign_switch_rate = sign_switch_rate
  ) %>%
    left_join(
      full_rewiring_tbl %>%
        select(
          Gene.symbol,
          rho_HighCHD,
          rho_LowCHD,
          delta_rho_full = delta_rho,
          delta_abs_rho_full = delta_abs_rho,
          rho_sign_switch_full = rho_sign_switch,
          rewiring_pattern_full = rewiring_pattern
        ),
      by = "Gene.symbol"
    ) %>%
    mutate(
      delta_rho_full_direction_reproduced_rate =
        case_when(
          delta_rho_full > 0 ~
            delta_rho_positive_rate,
          delta_rho_full < 0 ~
            delta_rho_negative_rate,
          TRUE ~ NA_real_
        ),

      delta_abs_rho_full_direction_reproduced_rate =
        case_when(
          delta_abs_rho_full > 0 ~
            delta_abs_rho_positive_rate,
          delta_abs_rho_full < 0 ~
            delta_abs_rho_negative_rate,
          TRUE ~ NA_real_
        ),

      full_sign_pattern_reproduced_rate =
        case_when(
          rewiring_pattern_full ==
            "High_positive_Low_negative" ~
            high_positive_low_negative_rate,

          rewiring_pattern_full ==
            "High_negative_Low_positive" ~
            high_negative_low_positive_rate,

          TRUE ~ NA_real_
        ),

      delta_rho_CI_excludes_zero =
        (delta_rho_ci_low > 0) |
        (delta_rho_ci_high < 0),

      delta_abs_rho_CI_excludes_zero =
        (delta_abs_rho_ci_low > 0) |
        (delta_abs_rho_ci_high < 0),

      stable_sign_switch =
        rho_sign_switch_full %in% TRUE &
        full_sign_pattern_reproduced_rate >= 0.80,

      stable_same_sign_strength_change =
        !(rho_sign_switch_full %in% TRUE) &
        delta_abs_rho_CI_excludes_zero &
        delta_abs_rho_full_direction_reproduced_rate >=
          0.80,

      suggestive_rewiring =
        (
          delta_rho_full_direction_reproduced_rate >=
            0.80 |
          delta_abs_rho_full_direction_reproduced_rate >=
            0.80 |
          sign_switch_rate >= 0.80
        ) &
        !stable_sign_switch &
        !stable_same_sign_strength_change,

      rewiring_stability_class = case_when(
        stable_sign_switch &
          rewiring_pattern_full ==
            "High_positive_Low_negative" ~
          "Stable_sign_switch_High_positive_Low_negative",

        stable_sign_switch &
          rewiring_pattern_full ==
            "High_negative_Low_positive" ~
          "Stable_sign_switch_High_negative_Low_positive",

        stable_same_sign_strength_change &
          delta_abs_rho_full > 0 ~
          "Stable_strength_change_High_stronger",

        stable_same_sign_strength_change &
          delta_abs_rho_full < 0 ~
          "Stable_strength_change_Low_stronger",

        suggestive_rewiring ~
          "Suggestive_not_strictly_stable",

        TRUE ~ "Unstable_or_little_change"
      )
    ) %>%
    arrange(
      desc(stable_sign_switch),
      desc(stable_same_sign_strength_change),
      desc(abs(delta_rho_full)),
      desc(abs(delta_abs_rho_full)),
      Gene.symbol
    )
}

build_rewiring_pair_matrices <- function(
    high_rho_list,
    low_rho_list,
    subsampling_scheme,
    high_subset_size,
    low_subset_size,
    n_sample_pairs = NULL,
    random_seed = NULL
) {
  high_mat <- do.call(
    cbind,
    high_rho_list
  )

  low_mat <- do.call(
    cbind,
    low_rho_list
  )

  if (!identical(
    rownames(high_mat),
    rownames(low_mat)
  )) {
    common <- intersect(
      rownames(high_mat),
      rownames(low_mat)
    )

    high_mat <- high_mat[
      common,
      ,
      drop = FALSE
    ]

    low_mat <- low_mat[
      common,
      ,
      drop = FALSE
    ]
  }

  all_pairs <- expand.grid(
    high_index = seq_len(ncol(high_mat)),
    low_index = seq_len(ncol(low_mat)),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  if (
    !is.null(n_sample_pairs) &&
      nrow(all_pairs) > n_sample_pairs
  ) {
    if (!is.null(random_seed)) {
      set.seed(random_seed)
    }

    all_pairs <- all_pairs[
      sample(
        seq_len(nrow(all_pairs)),
        n_sample_pairs,
        replace = FALSE
      ),
      ,
      drop = FALSE
    ]
  }

  high_pair_mat <- vapply(
    seq_len(nrow(all_pairs)),
    function(i) {
      high_mat[, all_pairs$high_index[i]]
    },
    FUN.VALUE = numeric(nrow(high_mat))
  )

  low_pair_mat <- vapply(
    seq_len(nrow(all_pairs)),
    function(i) {
      low_mat[, all_pairs$low_index[i]]
    },
    FUN.VALUE = numeric(nrow(low_mat))
  )

  rownames(high_pair_mat) <- rownames(high_mat)
  rownames(low_pair_mat) <- rownames(low_mat)

  pair_names <- paste0(
    subsampling_scheme,
    "_Hn",
    high_subset_size,
    "_",
    all_pairs$high_index,
    "_Ln",
    low_subset_size,
    "_",
    all_pairs$low_index
  )

  colnames(high_pair_mat) <- pair_names
  colnames(low_pair_mat) <- pair_names

  list(
    high_mat = high_pair_mat,
    low_mat = low_pair_mat,
    pair_index = all_pairs
  )
}

rewiring_stability_results <- list()
rewiring_pair_indices <- list()

for (seed_i in seq_along(seed_genes)) {
  seed_gene <- seed_genes[seed_i]

  message(
    "Rewiring stability: ",
    seed_gene
  )

  full_rewiring_tbl <- rewiring_results[[seed_gene]]

  for (n_omit in c(1, 2)) {
    scheme <- paste0(
      "leave",
      n_omit
    )

    high_subset_size <-
      length(
        context_sample_ids$HighCHD
      ) - n_omit

    low_subset_size <-
      length(
        context_sample_ids$LowCHD
      ) - n_omit

    n_sample_pairs <- if (
      n_omit == 2
    ) {
      n_delta_pairs_leave2
    } else {
      NULL
    }

    random_seed <- if (
      n_omit == 2
    ) {
      delta_random_seed + seed_i
    } else {
      NULL
    }

    pair_obj <- build_rewiring_pair_matrices(
      high_rho_list = subset_rho_cache[[
        paste(
          seed_gene,
          "HighCHD",
          scheme,
          sep = "__"
        )
      ]],
      low_rho_list = subset_rho_cache[[
        paste(
          seed_gene,
          "LowCHD",
          scheme,
          sep = "__"
        )
      ]],
      subsampling_scheme = scheme,
      high_subset_size = high_subset_size,
      low_subset_size = low_subset_size,
      n_sample_pairs = n_sample_pairs,
      random_seed = random_seed
    )

    stability_summary <-
      summarise_rewiring_matrices(
        high_mat = pair_obj$high_mat,
        low_mat = pair_obj$low_mat,
        seed_gene = seed_gene,
        subsampling_scheme = scheme,
        high_subset_size =
          high_subset_size,
        low_subset_size =
          low_subset_size,
        full_rewiring_tbl =
          full_rewiring_tbl
      )

    result_key <- paste(
      seed_gene,
      scheme,
      sep = "__"
    )

    rewiring_stability_results[[result_key]] <- stability_summary

    rewiring_pair_indices[[result_key]] <- pair_obj$pair_index %>%
      mutate(
        seed_gene = seed_gene,
        subsampling_scheme = scheme,
        high_subset_size =
          high_subset_size,
        low_subset_size =
          low_subset_size,
        .before = 1
      )
  }

  write_csv(
    bind_rows(
      rewiring_stability_results[[
        paste(
          seed_gene,
          "leave1",
          sep = "__"
        )
      ]],
      rewiring_stability_results[[
        paste(
          seed_gene,
          "leave2",
          sep = "__"
        )
      ]]
    ),
    file.path(
      work_dir,
      "tables",
      "rewiring",
      paste0(
        safe_name(seed_gene),
        "_rewiring_stability.csv"
      )
    )
  )

  invisible(gc())
}

all_rewiring_stability <- bind_rows(
  rewiring_stability_results
)

all_rewiring_pair_indices <- bind_rows(
  rewiring_pair_indices
)

write_csv(
  all_rewiring_stability,
  file.path(
    work_dir,
    "tables",
    "rewiring",
    "all_seed_rewiring_stability.csv"
  )
)

write_csv(
  all_rewiring_pair_indices,
  file.path(
    work_dir,
    "tables",
    "rewiring",
    "rewiring_subset_pair_index.csv"
  )
)

rm(subset_rho_cache)
invisible(gc())

#============================================================
# 11. Compact combined stability table for downstream plotting
#============================================================

metagene_stability_wide <- subset_metrics_summary %>%
  select(
    seed_gene, context, subsampling_scheme, n_full, n_omitted,
    subset_size, top_n, n_subsets,
    median_jaccard_including_seed,
    min_jaccard_including_seed,
    median_jaccard_excluding_seed,
    min_jaccard_excluding_seed,
    median_overlap_n_excluding_seed,
    median_rho_rank_correlation_with_full,
    min_rho_rank_correlation_with_full
  ) %>%
  pivot_wider(
    names_from = subsampling_scheme,
    values_from = c(
      n_full,
      n_omitted,
      subset_size,
      n_subsets,
      median_jaccard_including_seed,
      min_jaccard_including_seed,
      median_jaccard_excluding_seed,
      min_jaccard_excluding_seed,
      median_overlap_n_excluding_seed,
      median_rho_rank_correlation_with_full,
      min_rho_rank_correlation_with_full
    ),
    names_sep = "_"
  )

write_csv(
  metagene_stability_wide,
  file.path(work_dir, "tables", "stability", "metagene_stability_summary_wide.csv")
)

#============================================================
# 12. Stability-based screening table for downstream mapping
#============================================================

# Screening rule agreed for the first-pass single-cell mapping:
#   - All-sample metagenes are retained because they are based on 33 samples.
#   - For HighCHD and LowCHD context metagenes, inspect leave-one-out
#     median Jaccard similarity after excluding the seed gene.
#   - If top30, top50 and top100 are ALL below 0.50, exclude that
#     seed-context from the first-pass UMAP mapping.
#
# Important:
#   This step does NOT delete the original gene-set files. It creates a
#   screening/whitelist table so that the complete results remain traceable.

leave1_screening <- subset_metrics_summary %>%
  filter(subsampling_scheme == "leave1") %>%
  select(
    seed_gene,
    context,
    top_n,
    leave1_median_jaccard = median_jaccard_excluding_seed
  ) %>%
  pivot_wider(
    names_from = top_n,
    values_from = leave1_median_jaccard,
    names_prefix = "leave1_jaccard_top"
  ) %>%
  mutate(
    max_leave1_jaccard = pmax(
      leave1_jaccard_top30,
      leave1_jaccard_top50,
      leave1_jaccard_top100,
      na.rm = TRUE
    ),
    all_three_below_0_50 =
      leave1_jaccard_top30 < 0.50 &
      leave1_jaccard_top50 < 0.50 &
      leave1_jaccard_top100 < 0.50,
    context_pass_first_mapping = !all_three_below_0_50,
    screening_reason = if_else(
      context_pass_first_mapping,
      "Retained: at least one topN leave-one-out median Jaccard >= 0.50",
      "Excluded from first mapping: top30/top50/top100 all < 0.50"
    )
  )

all_context_screening <- tibble(
  seed_gene = seed_genes,
  context = "All",
  leave1_jaccard_top30 = NA_real_,
  leave1_jaccard_top50 = NA_real_,
  leave1_jaccard_top100 = NA_real_,
  max_leave1_jaccard = NA_real_,
  all_three_below_0_50 = FALSE,
  context_pass_first_mapping = TRUE,
  screening_reason = "Retained: All context uses all 33 samples"
)

metagene_context_screening <- bind_rows(
  all_context_screening,
  leave1_screening
) %>%
  arrange(
    factor(context, levels = c("All", "HighCHD", "LowCHD")),
    match(seed_gene, seed_genes)
  )

write_csv(
  metagene_context_screening,
  file.path(
    work_dir,
    "tables",
    "metagene_context_first_mapping_screening.csv"
  )
)

metagene_index_first_mapping <- metagene_index_tbl %>%
  left_join(
    metagene_context_screening %>%
      select(
        seed_gene,
        context,
        context_pass_first_mapping,
        screening_reason,
        starts_with("leave1_jaccard_top"),
        max_leave1_jaccard
      ),
    by = c("seed_gene", "context")
  ) %>%
  filter(context_pass_first_mapping)

write_csv(
  metagene_index_first_mapping,
  file.path(
    work_dir,
    "tables",
    "metagene_gene_set_index_first_mapping.csv"
  )
)

message(
  "First-mapping screening retained ",
  n_distinct(
    metagene_index_first_mapping$seed_gene,
    metagene_index_first_mapping$context
  ),
  " seed-context combinations."
)

#============================================================
# 13. Run parameters, session information and script copy
#============================================================

run_parameters <- tibble(
  parameter = c(
    "project_dir",
    "bulk_xlsx",
    "bulk_sheet",
    "id_map_file",
    "cor_method",
    "include_seed_gene",
    "metagene_sizes",
    "min_mean_fpkm_all",
    "min_detection_rate_all",
    "min_unique_values_context",
    "n_delta_pairs_leave2",
    "delta_random_seed",
    "expected_HighCHD_n",
    "expected_LowCHD_n",
    "expected_MedCHD_n",
    "n_seed_genes",
    "n_eligible_genes"
  ),
  value = c(
    project_dir,
    bulk_xlsx,
    bulk_sheet,
    id_map_file,
    cor_method,
    as.character(include_seed_gene),
    paste(metagene_sizes, collapse = ","),
    as.character(min_mean_fpkm_all),
    as.character(min_detection_rate_all),
    as.character(min_unique_values_context),
    as.character(n_delta_pairs_leave2),
    as.character(delta_random_seed),
    as.character(expected_group_counts[["High-CHD"]]),
    as.character(expected_group_counts[["Low-CHD"]]),
    as.character(expected_group_counts[["Med-CHD"]]),
    as.character(length(seed_genes)),
    as.character(length(eligible_genes))
  )
)

write_tsv(run_parameters, file.path(work_dir, "logs", "run_parameters.tsv"))
writeLines(capture.output(sessionInfo()), file.path(work_dir, "logs", "sessionInfo.txt"))

current_script <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA_character_)
if (!is.na(current_script) && file.exists(current_script)) {
  file.copy(
    current_script,
    file.path(work_dir, "scripts", basename(current_script)),
    overwrite = TRUE
  )
}

#============================================================
# 14. Final messages
#============================================================

message("============================================================")
message("Seed gene-centered metagene construction completed.")
message("Output directory: ", work_dir)
message("Metagene sizes: ", paste(metagene_sizes, collapse = ", "))
message("Seed retained in metagene: ", include_seed_gene)
message("Eligible gene universe: ", length(eligible_genes))
message("Negative-correlation metagenes: not generated")
message("direction- and strength-aware rewiring analysis: generated")
message("Context-specific full/leave-one-out/leave-two-out stability analysis: generated")
message("Plots: not generated here; use 01_plot_program_define.R")
message("============================================================")
