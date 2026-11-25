#============================================================
# 01_make_fixed_gene_sets_from_TableS6_TableS8.R
#
# 目的：
#   从 Supplementary Excel 中提取 fixed gene sets：
#   1. single genes
#   2. HighCHD_DEGup
#   3. LowCHD_DEGdown
#   4. CHDpos_WGCNAdarkgreen
#   5. CHDneg_WGCNAmagenta
#
# 关键逻辑：
#   - Table S6 / Table S8 原始 ID 为 ENSCHIG...
#   - 先使用 Ensembl release115 映射表转为 Gene.symbol
#   - 再按排序指标提取 top30 / top50 / top100 / top200
#
# 输出：
#   - 每类 program 的 gene_set TSV
#   - 每类 program 的 cleaned / ranked CSV
#   - ID 映射率 summary
#   - 所有 gene set 的索引表
#
# 注意：
#   - Table S6: Regulate == "up" 表示 High-CHD up
#   - Table S6: Regulate == "down" 表示 Low-CHD up
#   - WGCNA darkgreen 与 CHD 正相关
#   - WGCNA magenta 与 CHD 负相关
#   - WGCNA 模块内基因按 abs(MM_R) 选择 hub genes
#============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(purrr)
})

#============================================================
# 0. 路径设置
#============================================================

project_dir <- "D:/Desktop/water"

progress_dir <- file.path(project_dir, "AROH_thesis_archive/results/program_definition_three_seed")

xlsx_file <- file.path(
  project_dir,
  "01.data/public/density_RNAseq/ZR-2025-034-Supplementary_Table S1-S14.xlsx"
)

# 你从服务器生成并放回本地的 Ensembl release115 映射表
id_map_file <- file.path(
  project_dir,
  "01.data/reference/Capra_hircus_ARS1_release115_EnsemblID_to_symbol.tsv"
)

# 如果 sheet 名不是 Table_S6 / Table_S8，脚本会自动模糊匹配。
target_s6 <- "Table_S6"
target_s8 <- "Table_S8"

program_dirs <- list(
  singlegene      = file.path(progress_dir, "singlegene"),
  DEGup           = file.path(progress_dir, "DEGup"),
  DEGdown         = file.path(progress_dir, "DEGdown"),
  WGCNAmagenta    = file.path(progress_dir, "WGCNAmagenta"),
  WGCNAdarkgreen  = file.path(progress_dir, "WGCNAdarkgreen")
)

# 共享输出目录
shared_dir <- file.path(progress_dir, "00.shared_functions")
dir.create(shared_dir, recursive = TRUE, showWarnings = FALSE)

# 创建各 program 子目录
for (d in program_dirs) {
  dir.create(file.path(d, "gene_sets"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "tables"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "plots"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "rds"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "scripts"), recursive = TRUE, showWarnings = FALSE)
}

#============================================================
# 1. 参数设置
#============================================================

# 单基因投影的候选基因

single_genes <- c("ATP6V1B1", "GJA1", "GPRC5D")

# DEG gene set 输出大小
# 主分析建议优先看 top100；top30/top50/top200 用于稳健性检查。
deg_top_n <- c(30, 50, 100, 200)

# WGCNA gene set 输出大小
# darkgreen 模块较小，top50/top100 都值得看；
# magenta 模块较大，top100 更适合作为主网络支持。
wgcna_top_n <- c(30, 50, 100, 200)

# WGCNA 模块方向
# 根据原文：darkgreen 与 CHD 正相关，magenta 与 CHD 负相关。
wgcna_chd_positive_module <- "darkgreen"
wgcna_chd_negative_module <- "magenta"

#============================================================
# 2. 通用函数
#============================================================

find_sheet <- function(xlsx_file, target) {
  sheets <- readxl::excel_sheets(xlsx_file)
  
  if (target %in% sheets) {
    return(target)
  }
  
  # 兼容 "Table S6" / "Table_S6" / "S6" 等格式
  target_clean <- tolower(gsub("[^a-zA-Z0-9]", "", target))
  sheets_clean <- tolower(gsub("[^a-zA-Z0-9]", "", sheets))
  
  hit <- sheets[which(sheets_clean == target_clean)]
  
  if (length(hit) == 0) {
    hit <- sheets[grepl(target_clean, sheets_clean)]
  }
  
  if (length(hit) == 0) {
    stop(
      "没有找到 sheet: ", target,
      "\n当前 Excel sheets 为：\n",
      paste(sheets, collapse = "\n")
    )
  }
  
  hit[1]
}

clean_colnames <- function(x) {
  x <- gsub("\n", "_", x)
  x <- gsub("\\s+", "_", x)
  x <- gsub("\"", "", x)
  x <- gsub("\\(|\\)|,", "", x)
  x <- gsub("-", "_", x)
  x <- gsub("__+", "_", x)
  x
}

read_excel_with_header_row <- function(xlsx_file, sheet, header_keyword) {
  raw0 <- readxl::read_excel(
    path = xlsx_file,
    sheet = sheet,
    col_names = FALSE
  )
  
  raw0 <- as.data.frame(raw0)
  
  header_row <- which(apply(raw0, 1, function(z) {
    any(trimws(as.character(z)) == header_keyword, na.rm = TRUE)
  }))[1]
  
  if (is.na(header_row)) {
    stop(
      "没有在 sheet 中找到表头关键词：", header_keyword,
      "\n请检查 sheet: ", sheet
    )
  }
  
  df <- readxl::read_excel(
    path = xlsx_file,
    sheet = sheet,
    skip = header_row - 1
  )
  
  df <- as.data.frame(df)
  colnames(df) <- clean_colnames(colnames(df))
  
  df
}

write_gene_set <- function(gene_vec, out_file, program_name) {
  gene_vec <- unique(na.omit(as.character(gene_vec)))
  gene_vec <- gene_vec[gene_vec != "" & gene_vec != "NA"]
  
  if (length(gene_vec) == 0) {
    warning("gene set 为空：", program_name)
  }
  
  out_tbl <- tibble(
    program_name = program_name,
    rank = seq_along(gene_vec),
    gene = gene_vec
  )
  
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  
  write.table(
    out_tbl,
    file = out_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  invisible(out_tbl)
}

read_id_map <- function(id_map_file) {
  if (!file.exists(id_map_file)) {
    stop("ID 映射表不存在：", id_map_file)
  }
  
  id_map <- read.delim(
    id_map_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  required_cols <- c("Ensembl_ID", "Gene.symbol")
  missing_cols <- setdiff(required_cols, colnames(id_map))
  
  if (length(missing_cols) > 0) {
    stop(
      "ID 映射表缺少列：",
      paste(missing_cols, collapse = ", "),
      "\n当前列名为：",
      paste(colnames(id_map), collapse = ", ")
    )
  }
  
  id_map <- id_map %>%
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
      !is.na(Ensembl_ID),
      Ensembl_ID != "",
      !is.na(Gene.symbol),
      Gene.symbol != "",
      Gene.symbol != "NA"
    ) %>%
    distinct(Ensembl_ID, .keep_all = TRUE)
  
  id_map
}

# 给任意表增加 Gene.symbol
# - id_col: 原表中的 Ensembl ID 列名
# - original_symbol_col: 原表已有 symbol 列名，如果没有可传 NULL
add_symbol_mapping <- function(
    df,
    id_col,
    id_map,
    original_symbol_col = NULL
) {
  if (!id_col %in% colnames(df)) {
    stop("输入表中没有 ID 列：", id_col)
  }
  
  df <- df %>%
    mutate(.input_ensembl_id = as.character(.data[[id_col]]))
  
  if (!is.null(original_symbol_col) && original_symbol_col %in% colnames(df)) {
    df <- df %>%
      mutate(.original_symbol = as.character(.data[[original_symbol_col]]))
  } else {
    df <- df %>%
      mutate(.original_symbol = NA_character_)
  }
  
  map_use <- id_map %>%
    select(
      Ensembl_ID,
      Gene.symbol.map = Gene.symbol,
      gene_biotype
    )
  
  df_mapped <- df %>%
    left_join(
      map_use,
      by = c(".input_ensembl_id" = "Ensembl_ID")
    ) %>%
    mutate(
      Gene.symbol.final = coalesce(Gene.symbol.map, .original_symbol),
      mapped_by_release115 = !is.na(Gene.symbol.map)
    )
  
  df_mapped
}

deduplicate_by_symbol <- function(df, score_col) {
  if (!"Gene.symbol.final" %in% colnames(df)) {
    stop("缺少 Gene.symbol.final 列。")
  }
  
  if (!score_col %in% colnames(df)) {
    stop("缺少排序列：", score_col)
  }
  
  df %>%
    filter(
      !is.na(Gene.symbol.final),
      Gene.symbol.final != "",
      Gene.symbol.final != "NA"
    ) %>%
    arrange(desc(.data[[score_col]])) %>%
    group_by(Gene.symbol.final) %>%
    slice_max(order_by = .data[[score_col]], n = 1, with_ties = FALSE) %>%
    ungroup()
}

make_mapping_summary <- function(df_raw, df_mapped, source_table) {
  tibble(
    source_table = source_table,
    n_raw_rows = nrow(df_raw),
    n_raw_unique_ensembl = length(unique(na.omit(as.character(df_mapped$.input_ensembl_id)))),
    n_mapped_by_release115 = sum(df_mapped$mapped_by_release115, na.rm = TRUE),
    mapping_rate_by_rows = round(n_mapped_by_release115 / n_raw_rows * 100, 2),
    n_final_symbol_rows = sum(
      !is.na(df_mapped$Gene.symbol.final) &
        df_mapped$Gene.symbol.final != "" &
        df_mapped$Gene.symbol.final != "NA"
    ),
    final_symbol_rate_by_rows = round(n_final_symbol_rows / n_raw_rows * 100, 2),
    n_unique_final_symbols = length(unique(
      df_mapped$Gene.symbol.final[
        !is.na(df_mapped$Gene.symbol.final) &
          df_mapped$Gene.symbol.final != "" &
          df_mapped$Gene.symbol.final != "NA"
      ]
    )),
    id_map_file = id_map_file
  )
}

#============================================================
# 3. 读取 ID map
#============================================================

id_map <- read_id_map(id_map_file)

write.csv(
  id_map,
  file = file.path(shared_dir, "release115_EnsemblID_to_symbol_map_used.csv"),
  row.names = FALSE
)

message("ID map loaded: ", nrow(id_map), " Ensembl IDs with gene symbols.")
message("ID map file: ", id_map_file)

#============================================================
# 4. 读取 Table_S6：HighCHD_DEGup / LowCHD_DEGdown
#============================================================

s6_sheet <- find_sheet(xlsx_file, target_s6)

deg_raw <- read_excel_with_header_row(
  xlsx_file = xlsx_file,
  sheet = s6_sheet,
  header_keyword = "Ensembl_ID"
)

# print(colnames(deg_raw))
# head(deg_raw)

# 修正常见列名
# 期望列：
#   Ensembl_ID
#   Gene.symbol
#   log2FC
#   log10P_value
#   Regulate

if (!"Gene.symbol" %in% colnames(deg_raw)) {
  symbol_col <- grep("Gene.*symbol|Gene_symbol", colnames(deg_raw), value = TRUE)[1]
  if (!is.na(symbol_col)) {
    colnames(deg_raw)[colnames(deg_raw) == symbol_col] <- "Gene.symbol"
  }
}

log10p_col <- grep("log10P", colnames(deg_raw), value = TRUE)[1]
if (!is.na(log10p_col)) {
  colnames(deg_raw)[colnames(deg_raw) == log10p_col] <- "log10P_value"
}

required_deg_cols <- c("Ensembl_ID", "log2FC", "log10P_value", "Regulate")
missing_deg_cols <- setdiff(required_deg_cols, colnames(deg_raw))

if (length(missing_deg_cols) > 0) {
  stop(
    "Table_S6 缺少列：",
    paste(missing_deg_cols, collapse = ", "),
    "\n当前列名为：",
    paste(colnames(deg_raw), collapse = ", ")
  )
}

deg_df0 <- deg_raw %>%
  mutate(
    Ensembl_ID = as.character(Ensembl_ID),
    Gene.symbol = if ("Gene.symbol" %in% colnames(.)) {
      as.character(Gene.symbol)
    } else {
      NA_character_
    },
    log2FC = as.numeric(log2FC),
    log10P_value = as.numeric(log10P_value),
    Regulate = tolower(str_trim(as.character(Regulate))),
    rank_score = abs(log2FC) * log10P_value
  ) %>%
  filter(!is.na(Ensembl_ID), Ensembl_ID != "")

deg_df_mapped <- add_symbol_mapping(
  df = deg_df0,
  id_col = "Ensembl_ID",
  id_map = id_map,
  original_symbol_col = "Gene.symbol"
)

deg_mapping_summary <- make_mapping_summary(
  df_raw = deg_df0,
  df_mapped = deg_df_mapped,
  source_table = "Table_S6_DEG"
)

deg_df_symbol <- deduplicate_by_symbol(
  df = deg_df_mapped,
  score_col = "rank_score"
) %>%
  select(-any_of("Gene.symbol")) %>%
  rename(
    Gene.symbol = Gene.symbol.final
  )

deg_up <- deg_df_symbol %>%
  filter(Regulate == "up") %>%
  arrange(desc(rank_score))

deg_down <- deg_df_symbol %>%
  filter(Regulate == "down") %>%
  arrange(desc(rank_score))

# 保存清洗表
write.csv(
  deg_df_mapped,
  file = file.path(program_dirs$DEGup, "tables", "Table_S6_DEG_mapped_release115.csv"),
  row.names = FALSE
)

write.csv(
  deg_df_mapped,
  file = file.path(program_dirs$DEGdown, "tables", "Table_S6_DEG_mapped_release115.csv"),
  row.names = FALSE
)

write.csv(
  deg_up,
  file.path(program_dirs$DEGup, "tables", "HighCHD_DEGup_ranked_symbol.csv"),
  row.names = FALSE
)

write.csv(
  deg_down,
  file.path(program_dirs$DEGdown, "tables", "LowCHD_DEGdown_ranked_symbol.csv"),
  row.names = FALSE
)

# 输出 DEG all
write_gene_set(
  deg_up$Gene.symbol,
  file.path(program_dirs$DEGup, "gene_sets", "HighCHD_DEGup_all_symbol.tsv"),
  "HighCHD_DEGup_all_symbol"
)

write_gene_set(
  deg_down$Gene.symbol,
  file.path(program_dirs$DEGdown, "gene_sets", "LowCHD_DEGdown_all_symbol.tsv"),
  "LowCHD_DEGdown_all_symbol"
)

# 输出 DEG top N
for (n in deg_top_n) {
  write_gene_set(
    slice_head(deg_up, n = n)$Gene.symbol,
    file.path(
      program_dirs$DEGup,
      "gene_sets",
      paste0("HighCHD_DEGup_top", n, "_symbol.tsv")
    ),
    paste0("HighCHD_DEGup_top", n, "_symbol")
  )
  
  write_gene_set(
    slice_head(deg_down, n = n)$Gene.symbol,
    file.path(
      program_dirs$DEGdown,
      "gene_sets",
      paste0("LowCHD_DEGdown_top", n, "_symbol.tsv")
    ),
    paste0("LowCHD_DEGdown_top", n, "_symbol")
  )
}

#============================================================
# 5. 读取 Table_S8：CHDpos / CHDneg WGCNA modules
#============================================================

s8_sheet <- find_sheet(xlsx_file, target_s8)

wgcna_raw <- read_excel_with_header_row(
  xlsx_file = xlsx_file,
  sheet = s8_sheet,
  header_keyword = "Gene"
)

required_wgcna_cols <- c("Gene", "Module", "MM_R", "MM_pvalue")
missing_wgcna_cols <- setdiff(required_wgcna_cols, colnames(wgcna_raw))

if (length(missing_wgcna_cols) > 0) {
  stop(
    "Table_S8 缺少列：",
    paste(missing_wgcna_cols, collapse = ", "),
    "\n当前列名为：",
    paste(colnames(wgcna_raw), collapse = ", ")
  )
}

wgcna_df0 <- wgcna_raw %>%
  mutate(
    Gene = as.character(Gene),
    Module = tolower(str_trim(as.character(Module))),
    MM_R = as.numeric(MM_R),
    MM_pvalue = as.numeric(MM_pvalue),
    abs_MM_R = abs(MM_R)
  ) %>%
  filter(!is.na(Gene), Gene != "") %>%
  rename(Ensembl_ID = Gene)

wgcna_df_mapped <- add_symbol_mapping(
  df = wgcna_df0,
  id_col = "Ensembl_ID",
  id_map = id_map,
  original_symbol_col = NULL
)

wgcna_mapping_summary <- make_mapping_summary(
  df_raw = wgcna_df0,
  df_mapped = wgcna_df_mapped,
  source_table = "Table_S8_WGCNA"
)

wgcna_df_symbol <- deduplicate_by_symbol(
  df = wgcna_df_mapped,
  score_col = "abs_MM_R"
) %>%
  select(-any_of("Gene.symbol")) %>%
  rename(
    Gene.symbol = Gene.symbol.final
  )

wgcna_darkgreen <- wgcna_df_symbol %>%
  filter(Module == wgcna_chd_positive_module) %>%
  arrange(desc(abs_MM_R))

wgcna_magenta <- wgcna_df_symbol %>%
  filter(Module == wgcna_chd_negative_module) %>%
  arrange(desc(abs_MM_R))

# 保存清洗表
write.csv(
  wgcna_df_mapped,
  file = file.path(program_dirs$WGCNAmagenta, "tables", "Table_S8_WGCNA_mapped_release115.csv"),
  row.names = FALSE
)

write.csv(
  wgcna_df_mapped,
  file = file.path(program_dirs$WGCNAdarkgreen, "tables", "Table_S8_WGCNA_mapped_release115.csv"),
  row.names = FALSE
)

write.csv(
  wgcna_magenta,
  file.path(program_dirs$WGCNAmagenta, "tables", "CHDneg_WGCNAmagenta_ranked_by_absMM_symbol.csv"),
  row.names = FALSE
)

write.csv(
  wgcna_darkgreen,
  file.path(program_dirs$WGCNAdarkgreen, "tables", "CHDpos_WGCNAdarkgreen_ranked_by_absMM_symbol.csv"),
  row.names = FALSE
)

# 输出 WGCNA all
write_gene_set(
  wgcna_darkgreen$Gene.symbol,
  file.path(
    program_dirs$WGCNAdarkgreen,
    "gene_sets",
    "CHDpos_WGCNAdarkgreen_all_symbol.tsv"
  ),
  "CHDpos_WGCNAdarkgreen_all_symbol"
)

write_gene_set(
  wgcna_magenta$Gene.symbol,
  file.path(
    program_dirs$WGCNAmagenta,
    "gene_sets",
    "CHDneg_WGCNAmagenta_all_symbol.tsv"
  ),
  "CHDneg_WGCNAmagenta_all_symbol"
)

# 输出 WGCNA top N
for (n in wgcna_top_n) {
  write_gene_set(
    slice_head(wgcna_darkgreen, n = n)$Gene.symbol,
    file.path(
      program_dirs$WGCNAdarkgreen,
      "gene_sets",
      paste0("CHDpos_WGCNAdarkgreen_top", n, "_by_absMM_symbol.tsv")
    ),
    paste0("CHDpos_WGCNAdarkgreen_top", n, "_by_absMM_symbol")
  )
  
  write_gene_set(
    slice_head(wgcna_magenta, n = n)$Gene.symbol,
    file.path(
      program_dirs$WGCNAmagenta,
      "gene_sets",
      paste0("CHDneg_WGCNAmagenta_top", n, "_by_absMM_symbol.tsv")
    ),
    paste0("CHDneg_WGCNAmagenta_top", n, "_by_absMM_symbol")
  )
}

#============================================================
# 6. single gene gene set
#============================================================

single_gene_tbl <- tibble(
  program_name = paste0("single_", single_genes),
  rank = 1,
  gene = single_genes
)

for (g in single_genes) {
  write_gene_set(
    g,
    file.path(program_dirs$singlegene, "gene_sets", paste0("single_", g, ".tsv")),
    paste0("single_", g)
  )
}

write.csv(
  single_gene_tbl,
  file.path(program_dirs$singlegene, "tables", "single_gene_list.csv"),
  row.names = FALSE
)

#============================================================
# 7. 保存 mapping summary
#============================================================

mapping_summary <- bind_rows(
  deg_mapping_summary,
  wgcna_mapping_summary
)

write.csv(
  mapping_summary,
  file.path(shared_dir, "id_mapping_summary_release115.csv"),
  row.names = FALSE
)

message("ID mapping summary:")
print(mapping_summary)

#============================================================
# 8. 保存 program summary
#============================================================

program_summary <- bind_rows(
  tibble(
    program_folder = "DEGup",
    program_name = "HighCHD_DEGup",
    biological_direction = "High-CHD up",
    source_table = "Table_S6",
    ranking_metric = "abs(log2FC) * log10P_value",
    n_all_symbol_genes = nrow(deg_up),
    recommended_main_gene_set = "HighCHD_DEGup_top50_symbol.tsv"
  ),
  tibble(
    program_folder = "DEGdown",
    program_name = "LowCHD_DEGdown",
    biological_direction = "Low-CHD up",
    source_table = "Table_S6",
    ranking_metric = "abs(log2FC) * log10P_value",
    n_all_symbol_genes = nrow(deg_down),
    recommended_main_gene_set = "LowCHD_DEGdown_top50_symbol.tsv"
  ),
  tibble(
    program_folder = "WGCNAdarkgreen",
    program_name = "CHDpos_WGCNAdarkgreen",
    biological_direction = "CHD-positive WGCNA module",
    source_table = "Table_S8",
    ranking_metric = "abs(MM_R)",
    n_all_symbol_genes = nrow(wgcna_darkgreen),
    recommended_main_gene_set = "CHDpos_WGCNAdarkgreen_top50_by_absMM_symbol.tsv"
  ),
  tibble(
    program_folder = "WGCNAmagenta",
    program_name = "CHDneg_WGCNAmagenta",
    biological_direction = "CHD-negative WGCNA module",
    source_table = "Table_S8",
    ranking_metric = "abs(MM_R)",
    n_all_symbol_genes = nrow(wgcna_magenta),
    recommended_main_gene_set = "CHDneg_WGCNAmagenta_top50_by_absMM_symbol.tsv"
  ),
  tibble(
    program_folder = "singlegene",
    program_name = "single_gene_candidates",
    biological_direction = "candidate genes",
    source_table = "manual",
    ranking_metric = "not applicable",
    n_all_symbol_genes = length(single_genes),
    recommended_main_gene_set = "single_GJA1.tsv / single_GPRC5D.tsv / single_ATP6V1B1.tsv"
  )
)

write.csv(
  program_summary,
  file.path(shared_dir, "program_definition_summary.csv"),
  row.names = FALSE
)

message("Program definition summary:")
print(program_summary)

#============================================================
# 9. 保存所有 gene set 索引表
#============================================================

gene_set_files <- list.files(
  progress_dir,
  pattern = "\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

gene_set_index <- tibble(
  gene_set_file = gene_set_files,
  program_folder = basename(dirname(dirname(gene_set_files))),
  gene_set_name = tools::file_path_sans_ext(basename(gene_set_files))
) %>%
  arrange(program_folder, gene_set_name)

write.csv(
  gene_set_index,
  file.path(shared_dir, "all_fixed_gene_set_index.csv"),
  row.names = FALSE
)

message("完成：fixed gene sets 已从 Table_S6 / Table_S8 / single gene list 生成。")
message("Gene set index:")
print(gene_set_index)

#============================================================
# 10. 控制台简要输出
#============================================================

message("============================================================")
message("Finished 01_make_fixed_gene_sets_from_TableS6_TableS8.R")
message("Output directory: ", progress_dir)
message("ID map used: ", id_map_file)
message("HighCHD DEGup symbols: ", nrow(deg_up))
message("LowCHD DEGdown symbols: ", nrow(deg_down))
message("CHDpos darkgreen WGCNA symbols: ", nrow(wgcna_darkgreen))
message("CHDneg magenta WGCNA symbols: ", nrow(wgcna_magenta))
message("Main: top50; top100: sensitivity. DEG gene sets:")
message("  - DEGup/gene_sets/HighCHD_DEGup_top50_symbol.tsv")
message("  - DEGdown/gene_sets/LowCHD_DEGdown_top50_symbol.tsv")
message("Recommended main WGCNA gene sets:")
message("  - WGCNAdarkgreen/gene_sets/CHDpos_WGCNAdarkgreen_top50_by_absMM_symbol.tsv")
message("  - WGCNAdarkgreen/gene_sets/CHDpos_WGCNAdarkgreen_top100_by_absMM_symbol.tsv")
message("  - WGCNAmagenta/gene_sets/CHDneg_WGCNAmagenta_top100_by_absMM_symbol.tsv")
message("============================================================")

