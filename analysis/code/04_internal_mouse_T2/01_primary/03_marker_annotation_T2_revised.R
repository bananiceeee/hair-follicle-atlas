#### T2小鼠单细胞分析：Marker筛选与人工注释准备 ####

# source("D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/00_setup_T2.R")

#### 01.加载R包 ####
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

#### 02.读取整合对象并检查 ####
seu <- readRDS(
  file.path(rds_dir, "02_T2_integrated.rds")
)

required_assays <- c("RNA", "SCT", "integrated")
missing_assays <- setdiff(required_assays, Seurat::Assays(seu))
if (length(missing_assays) > 0) {
  stop("整合对象缺少assay：", paste(missing_assays, collapse = ", "))
}

required_meta <- c("sample_id", "condition", "seurat_clusters")
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop("整合对象缺少metadata列：", paste(missing_meta, collapse = ", "))
}

if (any(grepl("^chx1[-_]", rownames(seu), ignore.case = TRUE))) {
  stop("整合对象中仍存在山羊chx1前缀基因。")
}

Seurat::DefaultAssay(seu) <- "SCT"
Seurat::Idents(seu) <- factor(
  as.character(seu$seurat_clusters),
  levels = as.character(sort(unique(as.integer(as.character(seu$seurat_clusters)))))
)

#### 03.Cluster marker分析 ####
# min.pct和logfc.threshold属于marker筛选标准，
# 在结果不足或过多时可根据marker数量和生物学可解释性调整。
# 这两个值不会改变聚类，只影响输出marker集合。

marker_min_pct <- 0.25
marker_logfc_threshold <- 0.25

seu <- Seurat::PrepSCTFindMarkers(
  seu,
  assay = "SCT",
  verbose = FALSE
)

all_markers <- Seurat::FindAllMarkers(
  object = seu,
  assay = "SCT",
  only.pos = TRUE,
  min.pct = marker_min_pct,
  logfc.threshold = marker_logfc_threshold,
  test.use = "wilcox",
  verbose = TRUE
)

if (nrow(all_markers) == 0) {
  stop("没有获得cluster marker，请检查SCT assay和筛选参数。")
}

write.csv(
  all_markers,
  file.path(result_dir, "03_all_cluster_markers.csv"),
  row.names = FALSE
)

top10_markers <- all_markers |>
  dplyr::group_by(cluster) |>
  dplyr::arrange(
    dplyr::desc(avg_log2FC),
    .by_group = TRUE
  ) |>
  dplyr::slice_head(n = 10) |>
  dplyr::ungroup()

write.csv(
  top10_markers,
  file.path(result_dir, "03_top10_markers_by_cluster.csv"),
  row.names = FALSE
)

#### 04.原始custom marker panel：保持不变 ####
# 以下custom_marker_list逐字保留自你上次分析脚本。
# 不新增、不删除、不替换marker，也不自动追加KRTAP基因。

custom_marker_list <- list(

  #----------------------
  # Epithelial broad / epidermal differentiation
  #----------------------
  Pan_epithelial = c(
    "EPCAM", "KRT5", "KRT14", "KRT15", "KRT17", "KRT19",
    "KRT7", "KRT8", "KRT18"
  ),

  Basal_keratinocytes = c(
    "KRT5", "KRT14", "TP63", "ITGA6", "ITGB4", "ITGB1",
    "COL17A1", "DST", "LAMB3", "LAMC2", "LY6D", "ACKR3", "CCL27"
  ),

  Suprabasal_keratinocytes = c(
    "KRT1", "KRT10", "IVL", "FLG", "LOR",
    "KRTDAP", "CST6", "DMKN", "DSG1", "DSC1"
  ),

  Terminal_differentiated_keratinocytes = c(
    "LOR", "FLG", "IVL", "CDSN", "KLK5", "KLK14",
    "TGM1", "TGM3", "CSTA", "CNFN"
  ),

  #----------------------
  # Hair follicle outer / upper / ductal epithelium
  #----------------------
  ORS_HFSC_like_keratinocytes = c(
    "KRT5", "KRT14", "KRT15", "KRT17", "KRT19",
    "SOX9", "LHX2", "NFATC1", "TCF3",
    "COL17A1", "LGR5", "LGR6", "DSG3", "CXCL14"
  ),

  KRT79_epithelial_cells = c(
    "KRT79", "GATA6", "KRT7", "KRT8", "KRT18", "KRT19",
    "KRT17", "KRT6A", "KRT6B", "GJB4", "GJB6", "AREG", "HES1"
  ),

  Glandular_ductal_epithelial_cells = c(
    "KRT7", "KRT8", "KRT18", "KRT19",
    "AQP5", "MUC1", "MUC15", "FOXA1"
  ),

  Sebaceous_lipid_program = c(
    "MGST1", "FABP5", "FASN", "SCD", "ELOVL6",
    "PPARG", "PLIN2", "SOAT1"
  ),

  #----------------------
  # Hair follicle proliferative / inner-layer lineages
  #----------------------
  TAC_Matrix_like_keratinocytes = c(
    "MKI67", "TOP2A", "PCNA", "UBE2C", "BIRC5",
    "AURKB", "CENPF", "HMGB2", "STMN1",
    "SHH", "LEF1", "MSX1", "MSX2", "FOXN1", "DLX3"
  ),

  IRS_cells = c(
    "GATA3", "FOXN1", "HOXC13",
    "KRT25", "KRT27", "KRT28", "KRT71", "KRT74",
    "TCHH", "CDIP1", "CDS1"
  ),

  CX_cells = c(
    "KRT31", "KRT32", "KRT33A", "KRT33B", "KRT34",
    "KRT35", "KRT36", "KRT81", "KRT83", "KRT84",
    "KRT85", "KRT86", "HOXC13", "FOXN1",
    "HEPHL1", "SELENBP1", "DSG4",
    "KRTAP11-1", "KRTAP3-1"
  ),

  ME_cells = c(
    "KRT23", "KRT75", "ALDH1A3", "FOXP1", "PRDM1"
  ),

  # Auxiliary state markers; not necessarily final labels
  Companion_layer_like = c(
    "KRT75", "KRT6A", "KRT6B", "KRT6", "KRT17", "KRT79"
  ),

  Keratinocyte_activation_stress = c(
    "KRT6A", "KRT6B", "KRT16", "KRT17",
    "S100A7", "S100A7A", "S100A8", "S100A9",
    "HSPA1A", "HSPA1B", "HSPA6", "JUN", "FOS", "AREG"
  ),

  #----------------------
  # Dermal / mesenchymal compartments
  #----------------------
  Dermal_fibroblasts = c(
    "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM",
    "DPT", "PDGFRA", "VIM", "APOD", "MFAP5", "FBLN1",
    "OGN", "ASPN", "CCDC80"
  ),

  DP_like_cells = c(
    "SOX2", "ALPL", "VCAN", "LEF1", "CORIN",
    "BMP4", "RSPO3", "WIF1", "FGF7", "FGFR1",
    "CXCL12", "RSPO1"
  ),

  DS_like_cells = c(
    "ACTA2", "TAGLN", "MYL9", "CNN1", "TPM2",
    "COL1A1", "COL1A2", "COL3A1", "POSTN"
  ),

  Pericytes_smooth_muscle_cells = c(
    "RGS5", "MCAM", "PDGFRB", "CSPG4", "NOTCH3",
    "ACTA2", "TAGLN", "MYH11", "CNN1", "ABCC9", "TBX2"
  ),

  #----------------------
  # Other skin compartments
  #----------------------
  Endothelial_cells = c(
    "PECAM1", "PLVAP", "VWF", "KDR", "CDH5",
    "FLT1", "EMCN", "MMRN2", "CD93", "ADGRL4"
  ),

  Immune_cells = c(
    "PTPRC", "LST1", "LYZ", "TYROBP",
    "C1QA", "C1QB", "C1QC", "CD74", "HLA-DRA",
    "IL7R", "CD3D", "FCER1A", "CPA3", "RGS1"
  ),

  Melanocytes = c(
    "MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10"
  ),

  Schwann_neural_cells = c(
    "SOX10", "MPZ", "PLP1", "S100B", "NGFR", "ERBB3", "STMN3"
  ),

  Adipocytes_preadipocytes = c(
    "ADIPOQ", "PLIN1", "CFD", "LPL", "FABP4",
    "DPP4", "PI16", "APOE"
  ),

  Muscle_cells = c(
    "MYOD1", "PAX7", "MYOG", "ACTA1", "MYH3", "MYH8"
  )
)

#### 05.Marker与小鼠基因名匹配 ####
strip_gene_prefix <- function(x) {
  # Remove only actual technical species prefixes. A biological hyphen in
  # Krtap11-1/Krtap3-1 must not reduce both symbols to the key "1".
  sub("^(chx1|mm39|mm10)[-_]", "", x, ignore.case = TRUE)
}

canonical_gene <- function(x) {
  toupper(
    gsub(
      "-",
      "",
      strip_gene_prefix(x)
    )
  )
}

match_markers_to_object <- function(
    markers,
    object_genes
) {
  object_key <- canonical_gene(object_genes)

  marker_map <- vapply(
    markers,
    function(gene) {
      key <- canonical_gene(gene)
      hit <- object_genes[object_key == key]
      if (length(hit) > 0) {
        hit[1]
      } else {
        NA_character_
      }
    },
    character(1)
  )

  unique(stats::na.omit(marker_map))
}

marker_match_table <- dplyr::bind_rows(
  lapply(
    names(custom_marker_list),
    function(panel_name) {
      query_genes <- custom_marker_list[[panel_name]]
      matched_genes <- vapply(
        query_genes,
        function(gene) {
          hit <- match_markers_to_object(
            gene,
            rownames(seu)
          )
          if (length(hit) > 0) hit[1] else NA_character_
        },
        character(1)
      )

      data.frame(
        marker_group = panel_name,
        marker_query = query_genes,
        matched_gene = matched_genes,
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  marker_match_table,
  file.path(result_dir, "03_custom_marker_match_table.csv"),
  row.names = FALSE
)

#### 06.输出注释诊断DotPlot ####
for (panel_name in names(custom_marker_list)) {
  features_use <- match_markers_to_object(
    custom_marker_list[[panel_name]],
    rownames(seu)
  )

  if (length(features_use) == 0) {
    warning(panel_name, "没有匹配到可绘制基因。")
    next
  }

  p <- Seurat::DotPlot(
    seu,
    features = features_use,
    group.by = "seurat_clusters",
    assay = "SCT"
  ) +
    Seurat::RotatedAxis() +
    ggplot2::ggtitle(panel_name) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.title = ggplot2::element_blank()
    )

  save_png(
    p,
    file.path(
      diagnostic_plot_dir,
      paste0(
        "11_marker_DotPlot_",
        panel_name,
        ".png"
      )
    ),
    width = max(7, length(features_use) * 0.42),
    height = 6
  )
}

#### 07.输出marker平均表达 ####
matched_features <- unique(
  stats::na.omit(
    marker_match_table$matched_gene
  )
)

if (length(matched_features) > 0) {
  avg_expr <- Seurat::AverageExpression(
    seu,
    assays = "SCT",
    features = matched_features,
    group.by = "seurat_clusters",
    slot = "data",
    verbose = FALSE
  )$SCT

  write.csv(
    as.data.frame(avg_expr) |>
      tibble::rownames_to_column("gene"),
    file.path(
      result_dir,
      "03_custom_marker_average_expression.csv"
    ),
    row.names = FALSE
  )
}

#### 07.1.输出cluster规模与样本构成 ####
cluster_summary <- seu@meta.data |>
  tibble::rownames_to_column("cell_id") |>
  dplyr::count(seurat_clusters, sample_id, condition, name = "n_cells") |>
  dplyr::group_by(seurat_clusters) |>
  dplyr::mutate(
    cluster_total = sum(n_cells),
    sample_fraction = n_cells / cluster_total
  ) |>
  dplyr::ungroup()

write.csv(
  cluster_summary,
  file.path(result_dir, "03_cluster_sample_composition.csv"),
  row.names = FALSE
)

#### 08.生成人工注释模板 ####
cluster_levels <- as.character(
  sort(unique(as.integer(as.character(seu$seurat_clusters))))
)

annotation_template <- data.frame(
  cluster = cluster_levels,
  celltype_major_final = NA_character_,
  celltype_sub_final = NA_character_,
  celltype_fine_final = NA_character_,
  hf_reference_like_final = NA_character_,
  marker_support_final = NA_character_,
  annotation_confidence_final = NA_character_,
  annotation_note_final = NA_character_,
  stringsAsFactors = FALSE
)

annotation_file <- file.path(
  result_dir,
  "03_T2_annotation_template.csv"
)

if (!file.exists(annotation_file)) {
  write.csv(
    annotation_template,
    annotation_file,
    row.names = FALSE
  )

  message(
    "已生成注释模板：",
    annotation_file
  )
} else {
  message(
    "注释模板已存在，未覆盖：",
    annotation_file
  )
}

message("Marker分析与注释准备完成。")

