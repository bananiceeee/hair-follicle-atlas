source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
#==================================================
# GSE182474
# Step04b: 读取新版自定义注释表，写回 metadata，并输出注释图与汇总结果
#
# 新版注释表表头：
# cluster | Major cell type | Cell subtype | Cell type |
# marker_support_final | annotation_confidence_final | annotation_note_final
#
# Seurat metadata 对应列：
# major_cell_type | cell_subtype | cell_type
#==================================================

# source("script/00_setup_GSE182474.R")

library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(tidyr)

#========================
# 1. 读取对象和新版自定义注释表
#========================
seu <- readRDS("rds/03b_GSE182474_custom_annotation_input.rds")

annotation_path <- "D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/goat_skin_paper_final.csv"

if (!file.exists(annotation_path)) {
  stop("未找到自定义注释表: ", annotation_path)
}

annotation_table <- read.csv(
  annotation_path,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  check.names = FALSE,
  fill = TRUE
)

# 去掉空列及可能由 Excel 产生的空白表头
annotation_table <- annotation_table[, colnames(annotation_table) != "", drop = FALSE]
annotation_table <- annotation_table[, !grepl("^X$", colnames(annotation_table)), drop = FALSE]
colnames(annotation_table) <- trimws(colnames(annotation_table))

# The adopted manual table has no confidence column. Preserve that absence as
# missing information rather than failing or inventing confidence levels.
if (!"annotation_confidence_final" %in% colnames(annotation_table)) {
  annotation_table$annotation_confidence_final <- NA_character_
  message("注释表未提供confidence：保留NA，不推断置信度。")
}

required_cols <- c(
  "cluster",
  "Major cell type",
  "Cell subtype",
  "Cell type",
  "marker_support_final",
  "annotation_confidence_final",
  "annotation_note_final"
)

missing_cols <- setdiff(required_cols, colnames(annotation_table))

if (length(missing_cols) > 0) {
  stop(
    "自定义注释表缺少以下必需列: ",
    paste(missing_cols, collapse = ", "),
    "\n当前实际列名: ",
    paste(colnames(annotation_table), collapse = " | ")
  )
}

# cluster 统一为字符，去除首尾空格
annotation_table$cluster <- trimws(as.character(annotation_table$cluster))

# 直接检查新版 Excel 表头，不转换为旧表头
if (any(is.na(annotation_table[["Major cell type"]]) |
        trimws(annotation_table[["Major cell type"]]) == "")) {
  stop("Major cell type 存在空值，请先填写完整注释表。")
}

if (any(is.na(annotation_table[["Cell subtype"]]) |
        trimws(annotation_table[["Cell subtype"]]) == "")) {
  warning("Cell subtype 存在空值。")
}

if (any(is.na(annotation_table[["Cell type"]]) |
        trimws(annotation_table[["Cell type"]]) == "")) {
  stop("Cell type 存在空值，请先填写完整最终注释。")
}

dir.create("results/annotation_custom", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/annotation_custom", recursive = TRUE, showWarnings = FALSE)
dir.create("rds", recursive = TRUE, showWarnings = FALSE)

#========================
# 2. 检查 cluster 是否匹配，并写回 metadata
#========================
seu$cluster_id <- as.character(seu$seurat_clusters)

object_clusters <- sort(unique(seu$cluster_id))
annotation_clusters <- sort(unique(annotation_table$cluster))

missing_annotation_clusters <- setdiff(object_clusters, annotation_clusters)
extra_annotation_clusters <- setdiff(annotation_clusters, object_clusters)

if (length(missing_annotation_clusters) > 0) {
  stop(
    "以下 cluster 在自定义注释表中没有对应注释: ",
    paste(missing_annotation_clusters, collapse = ", ")
  )
}

if (length(extra_annotation_clusters) > 0) {
  warning(
    "以下 cluster 在注释表中存在，但 Seurat 对象中不存在: ",
    paste(extra_annotation_clusters, collapse = ", ")
  )
}

if (anyDuplicated(annotation_table$cluster) > 0) {
  stop("注释表中存在重复 cluster，请检查。")
}

cluster_to_major <- setNames(
  annotation_table[["Major cell type"]],
  annotation_table$cluster
)
cluster_to_subtype <- setNames(
  annotation_table[["Cell subtype"]],
  annotation_table$cluster
)
cluster_to_celltype <- setNames(
  annotation_table[["Cell type"]],
  annotation_table$cluster
)
cluster_to_support <- setNames(
  annotation_table$marker_support_final,
  annotation_table$cluster
)
cluster_to_confidence <- setNames(
  annotation_table$annotation_confidence_final,
  annotation_table$cluster
)
cluster_to_note <- setNames(
  annotation_table$annotation_note_final,
  annotation_table$cluster
)

major_vec <- unname(cluster_to_major[seu$cluster_id])
subtype_vec <- unname(cluster_to_subtype[seu$cluster_id])
celltype_vec <- unname(cluster_to_celltype[seu$cluster_id])
support_vec <- unname(cluster_to_support[seu$cluster_id])
confidence_vec <- unname(cluster_to_confidence[seu$cluster_id])
note_vec <- unname(cluster_to_note[seu$cluster_id])

seu$major_cell_type <- major_vec
seu$cell_subtype <- subtype_vec
seu$cell_type <- celltype_vec
seu$marker_support_final <- support_vec
seu$annotation_confidence_final <- confidence_vec
seu$annotation_note_final <- note_vec

# 写回后再做完整性检查
if (any(is.na(seu$major_cell_type))) {
  stop("major_cell_type 写回后存在 NA，请检查 cluster 映射。")
}
if (any(is.na(seu$cell_type))) {
  stop("cell_type 写回后存在 NA，请检查 cluster 映射。")
}

#========================
# 3. 设置 factor 顺序
#========================
major_order <- c(
  "Epithelial cells",
  "Dermal cells",
  "Endothelial cells",
  "Pericytes / smooth muscle cells",
  "Immune cells",
  "Melanocytes",
  "Schwann / neural cells",
  "Adipocytes / preadipocytes",
  "Muscle cells",
  "Unknown"
)

# 这里按你的新版最终 Cell type 顺序设置；未列出的类型会自动追加在后面
celltype_order <- c(
  "IRS",
  "Suprabasal",
  "IFE-like basal",
  "ORS-like",
  "KRT79+ upper HF",
  "COL17A1+ basal",
  "TAC-like",
  "CX",
  "Terminal keratinocytes",
  "Endothelial",
  "T-cell-like",
  "Dermal fibroblasts",
  "Mast-cell-like"
)

major_levels <- unique(c(
  intersect(major_order, unique(seu$major_cell_type)),
  as.character(unique(seu$major_cell_type))
))

subtype_levels <- unique(as.character(unique(seu$cell_subtype)))

celltype_levels <- unique(c(
  intersect(celltype_order, unique(seu$cell_type)),
  as.character(unique(seu$cell_type))
))

seu$major_cell_type <- factor(seu$major_cell_type, levels = major_levels)
seu$cell_subtype <- factor(seu$cell_subtype, levels = subtype_levels)
seu$cell_type <- factor(seu$cell_type, levels = celltype_levels)

#========================
# 4. 保存注释后 metadata 和实际使用的注释表
#========================
annotated_meta <- seu@meta.data
annotated_meta$cell_id <- rownames(annotated_meta)

write.csv(
  annotated_meta,
  file = "results/annotation_custom/04_GSE182474_custom_annotated_meta.csv",
  row.names = FALSE
)

write.csv(
  annotation_table,
  file = "results/annotation_custom/04_GSE182474_final_annotation_table_used.csv",
  row.names = FALSE
)

#========================
# 5. cluster 注释汇总
#========================
cluster_annotation_summary <- annotated_meta %>%
  group_by(
    seurat_clusters,
    major_cell_type,
    cell_subtype,
    cell_type,
    annotation_confidence_final
  ) %>%
  summarise(
    n_cells = n(),
    .groups = "drop"
  ) %>%
  mutate(
    fraction_total = round(n_cells / sum(n_cells) * 100, 2)
  ) %>%
  arrange(as.numeric(as.character(seurat_clusters)))

print(cluster_annotation_summary)

write.csv(
  cluster_annotation_summary,
  file = "results/annotation_custom/04_GSE182474_custom_cluster_annotation_summary.csv",
  row.names = FALSE
)

#========================
# 6. Major cell type / Cell subtype / Cell type 汇总
#========================
major_celltype_summary <- annotated_meta %>%
  group_by(major_cell_type) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(fraction_total = round(n_cells / sum(n_cells) * 100, 2)) %>%
  arrange(desc(n_cells))

subtype_summary <- annotated_meta %>%
  group_by(major_cell_type, cell_subtype) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(fraction_total = round(n_cells / sum(n_cells) * 100, 2)) %>%
  arrange(major_cell_type, desc(n_cells))

celltype_summary <- annotated_meta %>%
  group_by(major_cell_type, cell_subtype, cell_type) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(fraction_total = round(n_cells / sum(n_cells) * 100, 2)) %>%
  arrange(major_cell_type, cell_subtype, desc(n_cells))

print(major_celltype_summary)
print(subtype_summary)
print(celltype_summary)

write.csv(
  major_celltype_summary,
  "results/annotation_custom/04_GSE182474_major_cell_type_summary.csv",
  row.names = FALSE
)
write.csv(
  subtype_summary,
  "results/annotation_custom/04_GSE182474_cell_subtype_summary.csv",
  row.names = FALSE
)
write.csv(
  celltype_summary,
  "results/annotation_custom/04_GSE182474_cell_type_summary.csv",
  row.names = FALSE
)

#========================
# 7. batch × Major cell type / Cell subtype / Cell type
#========================
batch_major_count <- annotated_meta %>%
  group_by(batch, major_cell_type) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(batch) %>%
  mutate(fraction_in_batch = round(n_cells / sum(n_cells) * 100, 2)) %>%
  ungroup() %>%
  arrange(batch, desc(n_cells))

batch_subtype_count <- annotated_meta %>%
  group_by(batch, major_cell_type, cell_subtype) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(batch) %>%
  mutate(fraction_in_batch = round(n_cells / sum(n_cells) * 100, 2)) %>%
  ungroup() %>%
  arrange(batch, major_cell_type, desc(n_cells))

batch_celltype_count <- annotated_meta %>%
  group_by(batch, major_cell_type, cell_subtype, cell_type) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(batch) %>%
  mutate(fraction_in_batch = round(n_cells / sum(n_cells) * 100, 2)) %>%
  ungroup() %>%
  arrange(batch, major_cell_type, cell_subtype, desc(n_cells))

write.csv(
  batch_major_count,
  "results/annotation_custom/04_GSE182474_custom_batch_major_cell_type_counts.csv",
  row.names = FALSE
)
write.csv(
  batch_subtype_count,
  "results/annotation_custom/04_GSE182474_custom_batch_cell_subtype_counts.csv",
  row.names = FALSE
)
write.csv(
  batch_celltype_count,
  "results/annotation_custom/04_GSE182474_custom_batch_cell_type_counts.csv",
  row.names = FALSE
)

batch_major_fraction_wide <- batch_major_count %>%
  select(batch, major_cell_type, fraction_in_batch) %>%
  pivot_wider(
    names_from = major_cell_type,
    values_from = fraction_in_batch,
    values_fill = 0
  )

batch_subtype_fraction_wide <- batch_subtype_count %>%
  select(batch, cell_subtype, fraction_in_batch) %>%
  pivot_wider(
    names_from = cell_subtype,
    values_from = fraction_in_batch,
    values_fill = 0
  )

batch_celltype_fraction_wide <- batch_celltype_count %>%
  select(batch, cell_type, fraction_in_batch) %>%
  pivot_wider(
    names_from = cell_type,
    values_from = fraction_in_batch,
    values_fill = 0
  )

write.csv(
  batch_major_fraction_wide,
  "results/annotation_custom/04_GSE182474_custom_batch_major_cell_type_fraction_wide.csv",
  row.names = FALSE
)
write.csv(
  batch_subtype_fraction_wide,
  "results/annotation_custom/04_GSE182474_custom_batch_cell_subtype_fraction_wide.csv",
  row.names = FALSE
)
write.csv(
  batch_celltype_fraction_wide,
  "results/annotation_custom/04_GSE182474_custom_batch_cell_type_fraction_wide.csv",
  row.names = FALSE
)

batch_compare <- batch_major_count %>%
  select(batch, major_cell_type, fraction_in_batch) %>%
  pivot_wider(
    names_from = batch,
    values_from = fraction_in_batch,
    values_fill = 0
  )

if (all(c("CT_LCG", "FT_LCG") %in% colnames(batch_compare))) {
  batch_compare <- batch_compare %>%
    mutate(FT_minus_CT = round(FT_LCG - CT_LCG, 2)) %>%
    arrange(desc(abs(FT_minus_CT)))
}

print(batch_compare)

write.csv(
  batch_compare,
  "results/annotation_custom/04_GSE182474_custom_CT_FT_major_cell_type_fraction_compare.csv",
  row.names = FALSE
)

#========================
# 8. 白底主题
#========================
white_theme <- theme_bw() +
  theme(
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "white"),
    legend.background = element_rect(fill = "white", color = "white"),
    legend.key = element_rect(fill = "white", color = "white")
  )

#========================
# 9. tSNE / UMAP 注释图
#========================
p_tsne_cluster <- DimPlot(
  seu,
  reduction = "tsne",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 t-SNE by cluster") +
  white_theme

p_tsne_major <- DimPlot(
  seu,
  reduction = "tsne",
  group.by = "major_cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 t-SNE by major cell type") +
  white_theme

p_tsne_subtype <- DimPlot(
  seu,
  reduction = "tsne",
  group.by = "cell_subtype",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 t-SNE by cell subtype") +
  white_theme

p_tsne_celltype <- DimPlot(
  seu,
  reduction = "tsne",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 t-SNE by cell type") +
  white_theme

p_tsne_batch <- DimPlot(seu, reduction = "tsne", group.by = "batch") +
  ggtitle("GSE182474 t-SNE by batch") +
  white_theme

paper_ggsave("plots/annotation_custom/04_GSE182474_custom_tSNE_by_cluster.png", p_tsne_cluster, width = 8, height = 6, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_tSNE_by_major_cell_type.png", p_tsne_major, width = 10, height = 7, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_tSNE_by_cell_subtype.png", p_tsne_subtype, width = 11, height = 7, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_tSNE_by_cell_type.png", p_tsne_celltype, width = 11, height = 7, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_tSNE_by_batch.png", p_tsne_batch, width = 8, height = 6, dpi = 300, bg = "white")

p_umap_major <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "major_cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 UMAP by major cell type") +
  white_theme

p_umap_subtype <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "cell_subtype",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 UMAP by cell subtype") +
  white_theme

p_umap_celltype <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("GSE182474 UMAP by cell type") +
  white_theme

paper_ggsave("plots/annotation_custom/04_GSE182474_custom_UMAP_by_major_cell_type.png", p_umap_major, width = 10, height = 7, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_UMAP_by_cell_subtype.png", p_umap_subtype, width = 11, height = 7, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_UMAP_by_cell_type.png", p_umap_celltype, width = 11, height = 7, dpi = 300, bg = "white")

#========================
# 10. 最终展示用 DotPlot
# 放在 04：因为这里已经有 cell_type，可以按最终亚群展示
# 说明：
#   1) paper_marker_panel：正文候选版本，优先选择当前数据中实际表达清楚的 marker
#   2) supp_marker_panel：补充材料版本，保留更多辅助判断 marker
#   3) 诊断用完整 panel 仍放在 03b，不建议直接用于正文
#========================

#------------------------
# 10.1 正文候选 DotPlot marker
#------------------------
paper_marker_panel <- c(
  # Basal keratinocytes
  # cluster 2/5 中 KRT14、COL17A1 表达较清楚；
  # KRT5 也高，但过于泛 basal，正文版暂不放。
  "KRT14", "COL17A1",

  # Suprabasal keratinocytes
  # cluster 1 中 KRT10、KRTDAP 表达较稳定；
  # IVL 理论上经典，但当前图中不如 KRTDAP 直观。
  "KRT10", "KRTDAP",

  # Terminal differentiated keratinocytes
  # cluster 8 中 LOR、CDSN 表达集中；
  # KLK5/KLK14/CSTA/CNFN 可放补充图。
  "LOR", "CDSN",

  # ORS / HFSC-like keratinocytes
  # cluster 3 中 KRT19、SOX9、CXCL14 支持 ORS/HFSC-like；
  # SOX9 是经典 marker，但不是绝对特异，需和 KRT19/CXCL14 组合解释。
  # KRT15 和 LGR5 放补充图，不放正文主图。
  "KRT19", "SOX9", "CXCL14",

  # KRT79+ epithelial cells
  # cluster 4 中 KRT79、GJB4、AREG 表达较清楚；
  # GATA6 有生物学意义，但当前表达不如 GJB4/AREG 直观，放补充图。
  "KRT79", "GJB4", "AREG",

  # TAC/Matrix-like keratinocytes
  # cluster 6 中 MKI67、TOP2A、BIRC5 非常集中；
  # SHH/LEF1/MSX2/FOXN1 不够集中，因此正文只展示 TAC/cycling 证据。
  "MKI67", "TOP2A", "BIRC5",

  # IRS cells
  # cluster 0 中 GATA3、KRT25、KRT27 支持 IRS；
  # TCHH 可放补充图。
  "GATA3", "KRT25", "KRT27",

  # CX cells / hair shaft cortex-cuticle
  # cluster 7 中 KRT35、KRT36、HEPHL1 表达清楚；
  # KRT84/SELENBP1/KRTAP11-1 可放补充图。
  "KRT35", "KRT36", "HEPHL1",

  # Dermal fibroblasts
  # cluster 11 中 COL1A1、DCN 表达清楚；
  # RSPO3 用于提示毛囊相关 dermal/DP-like 信号，但主标签仍为 Dermal fibroblasts。
  "COL1A1", "DCN", "RSPO3",

  # Endothelial cells
  # cluster 9 中 PECAM1、VWF 表达清楚。
  "PECAM1", "VWF",

  # Immune cells
  # cluster 10/12 分别带有 T-like 与 mast-like 信号；
  # 正文只展示 PTPRC 泛免疫和 CPA3 mast-like 信号，最终不细分免疫亚群。
  "PTPRC", "CPA3"
)

paper_marker_panel_use <- intersect(paper_marker_panel, rownames(seu))

paper_marker_presence <- data.frame(
  marker = paper_marker_panel,
  present = paper_marker_panel %in% rownames(seu),
  stringsAsFactors = FALSE
)

write.csv(
  paper_marker_presence,
  "results/annotation_custom/04_GSE182474_paper_dotplot_marker_presence.csv",
  row.names = FALSE
)

missing_paper_markers <- setdiff(paper_marker_panel, paper_marker_panel_use)
if (length(missing_paper_markers) > 0) {
  warning(
    "以下 paper_marker_panel 基因不在对象中，将跳过: ",
    paste(missing_paper_markers, collapse = ", ")
  )
}

if (length(paper_marker_panel_use) > 0) {
  p_dot_paper_subtype <- DotPlot(
    object = seu,
    features = paper_marker_panel_use,
    assay = "RNA",
    group.by = "cell_type"
  ) +
    RotatedAxis() +
    ggtitle("GSE182474 final cell type markers") +
    white_theme +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(hjust = 0.5)
    )

  paper_ggsave(
    "plots/annotation_custom/04_GSE182474_paper_celltype_marker_dotplot.png",
    p_dot_paper_subtype,
    width = 15,
    height = 5.8,
    dpi = 300,
    bg = "white"
  )

  paper_ggsave(
    "plots/annotation_custom/04_GSE182474_paper_celltype_marker_dotplot.pdf",
    p_dot_paper_subtype,
    width = 15,
    height = 5.8,
    bg = "white"
  )
}

#------------------------
# 10.2 补充材料 DotPlot marker
#------------------------
supp_marker_panel <- c(
  # Basal / suprabasal / terminal differentiated keratinocytes
  "KRT5", "KRT14", "TP63", "COL17A1", "LY6D", "CCL27",
  "KRT1", "KRT10", "IVL", "KRTDAP", "DSG1", "DSC1",
  "LOR", "CDSN", "KLK5", "KLK14", "CSTA", "CNFN",

  # ORS / HFSC-like, KRT79+ epithelial, glandular/ductal, activation state
  "KRT15", "KRT19", "SOX9", "LGR5", "CXCL14",
  "KRT79", "GATA6", "KRT7", "KRT8", "GJB4", "AREG", "HES1",
  "HSPA6", "JUN", "FOS",

  # TAC/Matrix-like
  "MKI67", "TOP2A", "BIRC5", "AURKB", "CENPF",
  "SHH", "LEF1", "MSX2", "FOXN1",

  # IRS / CX / ME check
  "GATA3", "KRT25", "KRT27", "TCHH",
  "KRT35", "KRT36", "KRT84", "HEPHL1", "SELENBP1", "KRTAP11-1",
  "KRT23", "PRDM1",

  # Dermal / endothelial / immune
  "COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "RSPO3", "ACTA2", "TAGLN",
  "PECAM1", "VWF", "PLVAP", "CDH5",
  "PTPRC", "CD3D", "IL7R", "FCER1A", "CPA3"
)

supp_marker_panel_use <- intersect(unique(supp_marker_panel), rownames(seu))

supp_marker_presence <- data.frame(
  marker = unique(supp_marker_panel),
  present = unique(supp_marker_panel) %in% rownames(seu),
  stringsAsFactors = FALSE
)

write.csv(
  supp_marker_presence,
  "results/annotation_custom/04_GSE182474_supplementary_dotplot_marker_presence.csv",
  row.names = FALSE
)

missing_supp_markers <- setdiff(unique(supp_marker_panel), supp_marker_panel_use)
if (length(missing_supp_markers) > 0) {
  warning(
    "以下 supp_marker_panel 基因不在对象中，将跳过: ",
    paste(missing_supp_markers, collapse = ", ")
  )
}

if (length(supp_marker_panel_use) > 0) {
  p_dot_supp_subtype <- DotPlot(
    object = seu,
    features = supp_marker_panel_use,
    assay = "RNA",
    group.by = "cell_type"
  ) +
    RotatedAxis() +
    ggtitle("GSE182474 supplementary cell type marker panel") +
    white_theme +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(hjust = 0.5)
    )

  paper_ggsave(
    "plots/annotation_custom/04_GSE182474_supplementary_celltype_marker_dotplot.png",
    p_dot_supp_subtype,
    width = 22,
    height = 6.5,
    dpi = 300,
    bg = "white"
  )

  paper_ggsave(
    "plots/annotation_custom/04_GSE182474_supplementary_celltype_marker_dotplot.pdf",
    p_dot_supp_subtype,
    width = 22,
    height = 6.5,
    bg = "white"
  )
}

#========================
# 11. 细胞比例柱状图
#========================
p_major_bar <- ggplot(
  major_celltype_summary,
  aes(x = reorder(major_cell_type, -n_cells), y = fraction_total)
) +
  geom_col() +
  theme_bw() +
  xlab("Major cell type") +
  ylab("Fraction of cells (%)") +
  ggtitle("GSE182474 major cell type composition") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "white")
  )

p_subtype_bar <- ggplot(
  subtype_summary,
  aes(x = reorder(cell_subtype, -n_cells), y = fraction_total)
) +
  geom_col() +
  theme_bw() +
  xlab("Cell subtype") +
  ylab("Fraction of cells (%)") +
  ggtitle("GSE182474 cell subtype composition") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "white")
  )

p_celltype_bar <- ggplot(
  celltype_summary,
  aes(x = reorder(cell_type, -n_cells), y = fraction_total)
) +
  geom_col() +
  theme_bw() +
  xlab("Cell type") +
  ylab("Fraction of cells (%)") +
  ggtitle("GSE182474 cell type composition") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "white")
  )

p_batch_bar <- ggplot(
  batch_major_count,
  aes(x = major_cell_type, y = fraction_in_batch, fill = batch)
) +
  geom_col(position = "dodge") +
  theme_bw() +
  xlab("Major cell type") +
  ylab("Fraction within batch (%)") +
  ggtitle("GSE182474 major cell type composition in CT_LCG and FT_LCG") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "white")
  )

paper_ggsave("plots/annotation_custom/04_GSE182474_major_cell_type_fraction_barplot.png", p_major_bar, width = 10, height = 5.5, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_cell_subtype_fraction_barplot.png", p_subtype_bar, width = 12, height = 5.5, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_cell_type_fraction_barplot.png", p_celltype_bar, width = 12, height = 5.5, dpi = 300, bg = "white")
paper_ggsave("plots/annotation_custom/04_GSE182474_custom_batch_major_cell_type_fraction_barplot.png", p_batch_bar, width = 11, height = 5.5, dpi = 300, bg = "white")

#========================
# 12. 保存最终自定义注释对象
#========================
saveRDS(seu, file = "rds/04_GSE182474_custom_annotated_final.rds")

message("Step04b custom annotation 完成。")
message("最终自定义注释对象: rds/04_GSE182474_custom_annotated_final.rds")
message("新版 metadata 列: major_cell_type, cell_subtype, cell_type")
message("主要结果表:")
message("1) results/annotation_custom/04_GSE182474_custom_cluster_annotation_summary.csv")
message("2) results/annotation_custom/04_GSE182474_major_cell_type_summary.csv")
message("3) results/annotation_custom/04_GSE182474_cell_subtype_summary.csv")
message("4) results/annotation_custom/04_GSE182474_cell_type_summary.csv")
message("5) results/annotation_custom/04_GSE182474_custom_batch_major_cell_type_counts.csv")
message("主要图:")
message("1) plots/annotation_custom/04_GSE182474_custom_UMAP_by_major_cell_type.png")
message("2) plots/annotation_custom/04_GSE182474_custom_UMAP_by_cell_subtype.png")
message("3) plots/annotation_custom/04_GSE182474_custom_UMAP_by_cell_type.png")
message("4) plots/annotation_custom/04_GSE182474_paper_celltype_marker_dotplot.png")
message("5) plots/annotation_custom/04_GSE182474_custom_batch_major_cell_type_fraction_barplot.png")

