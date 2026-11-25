# Plot-only entry. Run from line 1; no Seurat or DESeq2 fitting required.
# ===== SECTION 08: Compact HF volcano panels, read existing results only. =====
# Select this section to the end for plot-only execution.
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
library(ggplot2)
hf_volcano_input <- paste0(
  "D:/Desktop/water/AROH_thesis_archive/results/mouse_T2/analysis/",
  "05b_pseudobulk_DESeq2_HF_subtypes/05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv"
)
hf_volcano_data <- read.csv(hf_volcano_input)
stopifnot(all(c("celltype", "log2FoldChange", "padj", "direction", "gene") %in% names(hf_volcano_data)))
hf_volcano_data <- hf_volcano_data[
  is.finite(hf_volcano_data$log2FoldChange) &
    is.finite(hf_volcano_data$padj), ]
hf_volcano_data$minus_log10_padj <- -log10(pmax(hf_volcano_data$padj, .Machine$double.xmin))
hf_volcano_data$plot_class <- factor(
  ifelse(hf_volcano_data$direction %in% c("M_up", "X_up"),
         hf_volcano_data$direction, "Not significant"),
  levels = c("X_up", "Not significant", "M_up"))
hf_volcano_data$celltype <- factor(
  hf_volcano_data$celltype, levels = unique(hf_volcano_data$celltype))
# Use the frozen significance calls and rank within each subtype.
significant <- hf_volcano_data[hf_volcano_data$plot_class != "Not significant", ]
significant <- significant[order(significant$padj, -abs(significant$log2FoldChange),
                                 significant$gene), ]
significant <- significant[!duplicated(significant[c("celltype", "gene")]), ]
top_genes <- do.call(rbind, lapply(split(significant, significant$celltype), head, n = 5L))
# Draw nonsignificant points first.
hf_volcano_data <- hf_volcano_data[
  order(hf_volcano_data$plot_class != "Not significant"), ]
hf_volcano_plot <- ggplot(hf_volcano_data,
                         aes(log2FoldChange, minus_log10_padj, color = plot_class)) +
  geom_point(size = 0.92, alpha = 0.85) +
  scale_x_continuous(breaks = c(-4, 0, 4), expand = expansion(mult = 0.13)) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = 2, linewidth = 0.25, color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.25, color = "grey45") +
  ggrepel::geom_text_repel(data = top_genes, aes(label = gene), size = 6 / 2.845,
    seed = 24, max.overlaps = Inf, max.iter = 20000, max.time = 2,
    box.padding = 0.29, point.padding = 0.19, min.segment.length = 0,
    segment.size = 0.24, show.legend = FALSE) +
  scale_color_manual(values = c("X_up" = "#355C9A", "Not significant" = "#AAAAAA",
                                "M_up" = "#D94C3D"),
    labels = c(X_up = "L-up", M_up = "H-up", "Not significant" = "Not significant"), drop = FALSE) +
  facet_wrap(vars(celltype), ncol = min(3, nlevels(hf_volcano_data$celltype))) +
  labs(x = expression(log[2](H/L)), y = expression(-log[10]~"adjusted P value"), color = NULL) +
  theme_bw(base_size = 7) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", linewidth = 0.72),
        panel.spacing = grid::unit(1.2, "mm"),
        strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 6),
        plot.margin = margin(5, 5, 5, 5),
        legend.position = "bottom", legend.text = element_text(size = 6))
hf_volcano_output <- "D:/Desktop/water/AROH_thesis_archive/figures/Fig5/main"
dir.create(hf_volcano_output, recursive = TRUE, showWarnings = FALSE)
paper_ggsave(file.path(hf_volcano_output, "HF_subtype_DEG_compact_M_vs_X.pdf"),
             hf_volcano_plot, width = 175,
             height = 55 * ceiling(nlevels(hf_volcano_data$celltype) / 3) + 15,
             units = "mm", bg = "white")

