# Refresh only the two selected publication UMAPs; no analysis or expression scoring.
root <- "D:/Desktop/water/AROH_thesis_archive"
source(file.path(root, "code/00_shared/annotation_plot_contract.R"))
source(file.path(root, "code/00_shared/publication_plot_style.R"))
suppressPackageStartupMessages(library(Seurat))
input <- "D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds"
primary <- paper_apply_annotation(readRDS(file.path(input, "04_T2_annotated_final.rds")), "mouse_primary")
primary_colors <- c("Suprabasal IFE"="#A6CEE3", "Immune"="#1F78B4",
  "Basal IFE"="#B2DF8A", "ORS"="#33A02C", "Terminal IFE"="#FDBF6F",
  "ORS/HFSC_like"="#E31A1C", "uHF"="#FF7F00", "CP"="#9C6BB5",
  "Cycling basal"="#FB9A99", "FIB"="#B15928", "Mixed"="#CAB2D6", "IRS/CX"="#FFFF99")
write_pair <- function(plot, stem, width, height) {
  paper_ggsave(paste0(stem, ".pdf"), plot, width=width, height=height, units="mm", bg="white")
  paper_ggsave(paste0(stem, ".png"), plot, width=width, height=height, units="mm", dpi=600, bg="white")
}
p <- paper_atlas_umap(primary, "hf_reference_like_final", primary_colors, point_size=0.64)
write_pair(p, file.path(root, "figures/Fig4/main/06_UMAP_hf_reference_like_final"), 145, 113)
rm(primary, p); gc()
secondary <- paper_apply_annotation(readRDS(file.path(input, "04c_T2_HF_related_annotated.rds")), "mouse_secondary")
palette <- read.csv(file.path(root, "inputs/manual_annotations/T2_HF_celltype_colors.csv"))
colors <- setNames(palette$color, palette$cell_type)
reduction <- if ("hf_umap" %in% names(secondary@reductions)) "hf_umap" else "umap"
stopifnot(setequal(unique(as.character(secondary$hf_subtype_label)), names(colors)))
p <- paper_atlas_umap(secondary, "hf_subtype_label", colors, split_by="condition",
                      reduction=reduction, point_size=0.80)
write_pair(p, file.path(root, "figures/Fig5/main/01_X_M_lineage_UMAP"), 175, 102)
message("Refreshed Fig4 B and Fig5 A; PDF + PNG. No RDS modified.")
