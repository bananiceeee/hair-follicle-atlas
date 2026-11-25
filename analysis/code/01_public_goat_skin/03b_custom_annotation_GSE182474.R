source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#==================================================
# GSE182474
# Step03b: 自定义注释辅助分析
# 使用 UMAP/tSNE + de novo markers + 自定义 marker panel
#==================================================

# source("script/00_setup_GSE182474.R")

library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)

#========================
# 1. 读取聚类对象
#========================
seu <- readRDS("rds/02_GSE182474_seurat_clustered.rds")

DefaultAssay(seu) <- "RNA"
Idents(seu) <- seu$seurat_clusters

dir.create("results/annotation_custom", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/annotation_custom", recursive = TRUE, showWarnings = FALSE)

message("细胞数: ", ncol(seu))
message("cluster 数: ", length(unique(seu$seurat_clusters)))
print(table(seu$seurat_clusters))
print(table(seu$batch))

#========================
# 2. 重新计算每个 cluster 的 top markers
#========================
markers <- FindAllMarkers(
  object = seu,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = 0.25,
  verbose = TRUE
)

write.csv(
  markers,
  file = "results/annotation_custom/03b_GSE182474_all_markers.csv",
  row.names = FALSE
)

top20 <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 20) %>%
  ungroup()

top10 <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()

write.csv(
  top20,
  file = "results/annotation_custom/03b_GSE182474_top20_markers_by_cluster.csv",
  row.names = FALSE
)

write.csv(
  top10,
  file = "results/annotation_custom/03b_GSE182474_top10_markers_by_cluster.csv",
  row.names = FALSE
)

#========================
# 3. 去掉常见干扰基因后再输出 top markers
#========================
remove_pattern <- paste(
  c(
    "^RPL", "^RPS",
    "^MT-", "^mt-",
    "^LOC",
    "^MIR",
    "^TRNA",
    "^HIST"
  ),
  collapse = "|"
)

markers_clean <- markers %>%
  filter(!grepl(remove_pattern, gene, ignore.case = FALSE))

top20_clean <- markers_clean %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 20) %>%
  ungroup()

write.csv(
  top20_clean,
  file = "results/annotation_custom/03b_GSE182474_top20_markers_clean_by_cluster.csv",
  row.names = FALSE
)

#========================
# 4. Consensus skin/HF marker panel
#    适用于：山羊皮肤、山羊毛囊、小鼠毛囊重建模型
#========================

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
  
  # 只作为辅助判断，不一定作为最终标签
  Companion_layer_like = c(
    "KRT75", "KRT6A", "KRT6B", "KRT17"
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

custom_markers <- unique(unlist(custom_marker_list))
custom_markers_use <- intersect(custom_markers, rownames(seu))

marker_presence <- data.frame(
  marker = custom_markers,
  present = custom_markers %in% rownames(seu),
  stringsAsFactors = FALSE
)

write.csv(
  marker_presence,
  file = "results/annotation_custom/03b_GSE182474_custom_marker_presence.csv",
  row.names = FALSE
)

message("自定义 marker 总数: ", length(custom_markers))
message("对象中匹配到 marker 数: ", length(custom_markers_use))

#========================
# 5. DotPlot 总图
#========================
white_theme <- theme_bw() +
  theme(
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "white"),
    legend.background = element_rect(fill = "white", color = "white"),
    legend.key = element_rect(fill = "white", color = "white")
  )

p_dot_all <- DotPlot(
  object = seu,
  features = custom_markers_use,
  assay = "RNA"
) +
  RotatedAxis() +
  ggtitle("GSE182474 custom marker panel by cluster") +
  white_theme

paper_ggsave(
  filename = "plots/annotation_custom/03b_GSE182474_custom_markers_dotplot_all.png",
  plot = p_dot_all,
  width = 24,
  height = 8,
  dpi = 300,
  bg = "white"
)

#========================
# 6. 分组 DotPlot
#========================
for (group_name in names(custom_marker_list)) {
  
  genes_use <- intersect(custom_marker_list[[group_name]], rownames(seu))
  
  if (length(genes_use) == 0) {
    next
  }
  
  p <- DotPlot(
    object = seu,
    features = genes_use,
    assay = "RNA"
  ) +
    RotatedAxis() +
    ggtitle(paste0("GSE182474 markers: ", group_name)) +
    white_theme
  
  paper_ggsave(
    filename = paste0("plots/annotation_custom/03b_GSE182474_dotplot_", group_name, ".png"),
    plot = p,
    width = max(5, length(genes_use) * 1.1),
    height = 4.5,
    dpi = 300,
    bg = "white"
  )
}

#========================
# 7. 平均表达矩阵
#========================
avg_expr <- AverageExpression(
  object = seu,
  assays = "RNA",
  features = custom_markers_use,
  group.by = "seurat_clusters",
  slot = "data"
)

avg_mat <- avg_expr$RNA

write.csv(
  as.data.frame(avg_mat),
  file = "results/annotation_custom/03b_GSE182474_custom_marker_average_expression_by_cluster.csv"
)

#========================
# 8. 每个 cluster 中自定义 marker 的高表达排序
#========================
avg_df <- as.data.frame(avg_mat)
avg_df$gene <- rownames(avg_df)

avg_long <- tidyr::pivot_longer(
  avg_df,
  cols = -gene,
  names_to = "cluster",
  values_to = "avg_expr"
)

avg_long <- avg_long %>%
  arrange(cluster, desc(avg_expr))

write.csv(
  avg_long,
  file = "results/annotation_custom/03b_GSE182474_custom_marker_average_expression_long.csv",
  row.names = FALSE
)

#========================
# 9. 输出人工注释模板
#========================
cluster_levels <- sort(unique(as.character(seu$seurat_clusters)))

custom_annotation_template <- data.frame(
  cluster = cluster_levels,
  celltype_major_final = NA,
  celltype_sub_final = NA,
  celltype_fine_final = NA,
  hf_reference_like_final = NA,
  marker_support_final = NA,
  annotation_confidence_final = NA,
  annotation_note_final = NA,
  stringsAsFactors = FALSE
)

template_path <- "results/annotation_custom/03b_GSE182474_custom_annotation_template.csv"

# 注意：如果模板已经存在，不覆盖，避免误删你手动填过的注释
if (!file.exists(template_path)) {
  write.csv(custom_annotation_template, template_path, row.names = FALSE)
  message("已生成自定义注释模板: ", template_path)
} else {
  message("自定义注释模板已存在，不覆盖: ", template_path)
}

#========================
# 10. 保存对象
#========================
saveRDS(
  seu,
  file = "rds/03b_GSE182474_custom_annotation_input.rds"
)

message("Step03b 完成。重点查看：")
message("1) plots/annotation_custom/03b_GSE182474_custom_markers_dotplot_all.png")
message("2) results/annotation_custom/03b_GSE182474_top20_markers_clean_by_cluster.csv")
message("3) results/annotation_custom/03b_GSE182474_custom_marker_average_expression_by_cluster.csv")
message("4) results/annotation_custom/03b_GSE182474_custom_annotation_template.csv")

