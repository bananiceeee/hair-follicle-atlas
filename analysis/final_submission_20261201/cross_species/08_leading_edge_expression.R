args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- args[1]
out <- args[2]
invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

archive <- file.path(root, "AROH_thesis_archive")
prior <- dirname(out)
read_csv <- function(path) read.csv(path, check.names = FALSE, na.strings = "")
save_csv <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE, na = "")
gsea <- read_csv(file.path(prior, "tables/GSEA_fgseaMultilevel_all.csv"))
hit <- subset(gsea, top_n == 50 & prefix == "ATP6V1B1_All" & cell_type == "ORS B2")
stopifnot(nrow(hit) == 1L, hit$effective_members == 20L)
genes <- strsplit(hit$leading_edge, ";", fixed = TRUE)[[1]]
orthologs <- read_csv(file.path(prior, "tables/gene_set_member_orthology.csv"))
pairs <- subset(orthologs, top_n == 50 & prefix == "ATP6V1B1_All" & mouse_symbol %in% genes)
pairs <- pairs[match(genes, pairs$mouse_symbol), ]
stopifnot(length(genes) == 11L, identical(genes, pairs$mouse_symbol),
          all(pairs$status == "one_to_one"), !anyDuplicated(pairs$goat_input_gene))

goat_path <- "01.data/public/SingleCell_Skin/rds/04_GSE182474_custom_annotated_final.rds"
goat <- readRDS(file.path(root, goat_path))
goat_meta <- goat[[]]
goat_map <- read_csv(file.path(archive, "inputs/manual_annotations/goat_skin_paper_final.csv"))
cluster <- as.character(goat_meta$seurat_clusters)
goat_label <- goat_map[["Cell type"]][match(cluster, goat_map$cluster)]
goat_levels <- c("IRS", "CX", "ORS", "TAC/Matrix-like", "Basal IFE",
                 "Suprabasal IFE", "DS", "Endothelial", "T-cell-like", "Mast cells")
stopifnot(nrow(goat_meta) == 13051L, !anyNA(goat_label), setequal(goat_levels, goat_label),
          sum(goat_label == "ORS") == 3336L,
          setequal(unique(cluster[goat_label == "ORS"]), c("3", "4", "8")))
goat_layer <- LayerData(goat, assay = "RNA", layer = "data")
goat_projection <- "02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin"
goat_match <- read_csv(file.path(root, goat_projection, "results/goat_skin_gene_mapping_full.csv"))
goat_match <- subset(goat_match, program_id == "ATP6V1B1_All_top50")
goat_match <- goat_match[match(pairs$goat_input_gene, goat_match$query_gene), ]
stopifnot(identical(goat_match$query_gene, pairs$goat_input_gene))
pairs$goat_RNA_feature <- goat_match$matched_gene
pairs$goat_RNA_feature[goat_match$match_type == "missing"] <- NA_character_
goat_features <- c(na.omit(pairs$goat_RNA_feature), "KRT79")
stopifnot(all(goat_features %in% rownames(goat_layer)),
          !any(pairs$goat_ensembl_id[is.na(pairs$goat_RNA_feature)] %in% rownames(goat_layer)))
goat_expr <- as.matrix(goat_layer[goat_features, rownames(goat_meta)])
rm(goat, goat_layer)
invisible(gc())

# Confirm the plotted genes have identical values in the saved scoring object.
goat_scored <- readRDS(file.path(root, goat_projection, "rds/goat_skin_with_AddModuleScore.rds"))
scored_layer <- LayerData(goat_scored, assay = "RNA", layer = "data")
stopifnot(setequal(colnames(goat_expr), colnames(scored_layer)),
          identical(goat_expr, as.matrix(scored_layer[rownames(goat_expr), colnames(goat_expr)])))
rm(goat_scored, scored_layer)
invisible(gc())

mouse_path <- "01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds"
mouse <- readRDS(file.path(root, mouse_path))
mouse_meta <- mouse[[]]
mouse_label <- as.character(mouse_meta$hf_subtype_label)
mouse_label[tolower(mouse_label) %in% c("unknow", "unknown")] <- "Unknown"
mouse_levels <- c("ORS B1", "ORS B2", "ORS SB/HFSC", "uHF", "uCP",
                  "mCP", "S100a8+CP", "IRS/CX", "SG", "Unknown")
stopifnot(nrow(mouse_meta) == 6026L, setequal(mouse_levels, mouse_label))
mouse_layer <- LayerData(mouse, assay = "RNA", layer = "data")
stopifnot(all(genes %in% rownames(mouse_layer)))
mouse_expr <- as.matrix(mouse_layer[genes, rownames(mouse_meta)])

summarize_expression <- function(expr, labels, levels, species) {
  stopifnot(all(is.finite(expr[!is.na(expr)])), all(expr >= 0, na.rm = TRUE),
            ncol(expr) == length(labels))
  do.call(rbind, lapply(levels, function(group) {
    values <- expr[, which(labels == group), drop = FALSE]
    stopifnot(ncol(values) > 0L)
    detected <- rowSums(values > 0)
    data.frame(species = species, group = group, gene = rownames(values),
               mouse_symbol = genes, feature_available = !is.na(detected),
               n_cells = ncol(values), n_detected = detected,
               pct_detected = 100 * detected / ncol(values),
               mean_log_normalized = rowMeans(values),
               mean_linear_normalized = rowMeans(expm1(values)))
  }))
}

scale_for_plot <- function(x) {
  x$expression_z <- ave(log1p(x$mean_linear_normalized), x$mouse_symbol,
                        FUN = function(v) {
                          if (all(is.na(v))) return(v)
                          if (sd(v) == 0) return(rep(0, length(v)))
                          as.numeric(scale(v))
                        })
  x
}

goat_members <- goat_expr[match(pairs$goat_RNA_feature, rownames(goat_expr)), , drop = FALSE]
rownames(goat_members) <- pairs$goat_input_gene
goat_groups <- scale_for_plot(summarize_expression(goat_members, goat_label, goat_levels, "Goat"))
mouse_groups <- scale_for_plot(summarize_expression(mouse_expr, mouse_label, mouse_levels, "Mouse"))
atlas <- rbind(goat_groups, mouse_groups)
stopifnot(nrow(atlas) == 220L, all(atlas$pct_detected >= 0 & atlas$pct_detected <= 100, na.rm = TRUE))
save_csv(atlas, "atlas_expression.csv")

ors_clusters <- paste0("c", cluster)
ors_levels <- c("c3", "c4", "c8")
goat_ors <- scale_for_plot(summarize_expression(goat_members, ors_clusters, ors_levels, "Goat"))
save_csv(goat_ors, "goat_ORS_cluster_expression.csv")
krt79 <- goat_expr["KRT79", ] > 0
krt79_group <- paste0(ors_clusters, ifelse(krt79, " KRT79 detected", " KRT79 undetected"))
goat_states <- as.vector(t(outer(ors_levels, c(" KRT79 detected", " KRT79 undetected"), paste0)))
save_csv(summarize_expression(goat_members, krt79_group, goat_states, "Goat"),
         "goat_ORS_KRT79_detection_strata.csv")

de <- read_csv(file.path(archive, paste0("results/mouse_T2/analysis/05b_pseudobulk_DESeq2_HF_subtypes/",
                                        "05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv")))
de <- subset(de, celltype == "ORS B2")
de <- de[match(genes, de$gene), ]
stopifnot(identical(de$gene, genes), all(de$lfc_definition == "log2(M/X)"))
de$original_significant <- !is.na(de$padj) & de$padj < 0.05 & abs(de$log2FoldChange) >= 0.5
stopifnot(setequal(de$gene[de$original_significant], c("Spink5", "Iffo2")))
save_csv(cbind(pairs[c("goat_input_gene", "goat_RNA_feature", "goat_ensembl_id",
                      "mouse_ensembl_id", "orthology_confidence")], de),
         "mouse_ORS_B2_existing_DESeq2.csv")

sample <- sub("^M-", "H", as.character(mouse_meta$sample_id))
sample <- sub("^X-", "L", sample)
b2_sample <- ifelse(mouse_label == "ORS B2", sample, NA_character_)
sample_levels <- c("L1", "H1", "L2", "H2", "L3", "H3")
save_csv(summarize_expression(mouse_expr, b2_sample, sample_levels, "Mouse"),
         "mouse_ORS_B2_sample_expression.csv")

dotplot <- function(data, groups, gene_order, title, x_title = NULL) {
  data$group <- factor(data$group, levels = rev(groups))
  data$gene <- factor(data$gene, levels = gene_order)
  missing <- unique(as.character(data$gene[!data$feature_available]))
  ggplot(data, aes(gene, group)) +
    geom_point(data = subset(data, feature_available), aes(size = pct_detected, colour = expression_z)) +
    scale_x_discrete(drop = FALSE, labels = function(x) ifelse(x %in% missing, paste0(x, "*"), x)) +
    scale_size_area(name = "Cells detected (%)", max_size = 3.7, limits = c(0, 100),
                    breaks = c(10, 25, 50, 75, 100)) +
    scale_colour_gradient2(name = "Mean expression\n(within-gene z)", low = "#386990",
                           mid = "#E9E7E2", high = "#AE382C", limits = c(-2, 2),
                           oob = scales::squish, guide = guide_colourbar(display = "rectangles")) +
    labs(x = x_title, y = NULL, title = title,
         caption = if (length(missing)) "* Feature unavailable in goat RNA matrix") +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(size = 11, face = "bold"),
          axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1,
                                     face = "italic", colour = "black"),
          axis.text.y = element_text(colour = "black"),
          panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.24),
          axis.ticks = element_blank(), legend.key.width = grid::unit(4, "mm"))
}

main <- dotplot(goat_groups, goat_levels, pairs$goat_input_gene, "Goat") +
  dotplot(mouse_groups, mouse_levels, genes, "Mouse") +
  plot_layout(guides = "collect") & theme(legend.position = "right")
ggsave(file.path(out, "ATP6V1B1_leading_edge_Goat_Mouse_DotPlot.pdf"), main,
       width = 224, height = 103, units = "mm", device = cairo_pdf, bg = "white")
clusters_plot <- dotplot(goat_ors, ors_levels, pairs$goat_input_gene, "Goat ORS clusters") +
  theme(legend.position = "right", legend.key.height = grid::unit(3.3, "mm")) +
  guides(colour = guide_colourbar(display = "rectangles", barheight = grid::unit(18, "mm")))
ggsave(file.path(out, "ATP6V1B1_leading_edge_Goat_ORS_clusters_DotPlot.pdf"), clusters_plot,
       width = 133, height = 67, units = "mm", device = cairo_pdf, bg = "white")
cat("Verified goat normalized expression against the scored RDS for", length(goat_features),
    "available features, including KRT79.\n")
cat("Atlas summaries:", nrow(atlas), "rows. Both atlas gene orders follow the ORS B2 leading edge.\n")
