# Run after 02_HF_secondary/05_augur_HF.R; no model fitting here.
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/hf_downstream_contract.R")
library(ggplot2)
root <- paper_hf_root
input_dir <- file.path(root, "results/mouse_T2/analysis/06b_augur_HF_subtypes_current_annotation")
paper_hf_require_current(input_dir)
z <- read.csv(file.path(input_dir, "06b_augur_HF_auc.csv"), stringsAsFactors = FALSE)
stopifnot(all(c("cell_type", "auc") %in% names(z)), all(is.finite(z$auc)),
          all(z$auc >= 0 & z$auc <= 1), !anyDuplicated(z$cell_type),
          all(c("ORS B1", "ORS B2") %in% z$cell_type), !"ORS B" %in% z$cell_type)
palette <- read.csv(file.path(root, "inputs/manual_annotations/T2_HF_celltype_colors.csv"),
                    stringsAsFactors = FALSE)
# Explicit column names are checked below; no palette recycling.
stopifnot(all(c("cell_type", "color") %in% names(palette)))
cols <- setNames(palette$color, palette$cell_type)
if (!all(z$cell_type %in% names(cols))) stop("HF palette does not cover Augur labels")
z$cell_type <- factor(z$cell_type, levels = z$cell_type[order(z$auc)])
p <- ggplot(z, aes(auc, cell_type, fill = cell_type)) +
  geom_col(width = 0.65) + scale_fill_manual(values = cols, guide = "none") +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey50", linewidth = 0.3) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Augur AUC (H vs L)", y = NULL) + theme_classic(base_size = 7) +
  theme(axis.text = element_text(size = 7))
paper_ggsave(file.path(root, "figures/Fig5/main/secondary_Augur_AUC.pdf"), p,
             width = 95, height = max(65, 4.5 * nrow(z) + 15), units = "mm")
p_blue <- suppressMessages(p + scale_fill_manual(
  values = setNames(rep("#426990", nlevels(z$cell_type)), levels(z$cell_type)),
  guide = "none"))
paper_ggsave(file.path(root, "figures/Fig5/supplement/08_Augur_overview/secondary_Augur_AUC_current_blue.pdf"),
  p_blue, width = 95, height = max(65, 4.5 * nrow(z) + 15), units = "mm")
write.csv(z, file.path(root, "figures/Fig5/source_data/secondary_Augur_AUC_current.csv"), row.names = FALSE)
