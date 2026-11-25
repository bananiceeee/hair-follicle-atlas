# Export the exact named palette used by the secondary Seurat annotation plot.
# Base R only: no Seurat object loading or single-cell analysis.
archive <- "D:/Desktop/water/AROH_thesis_archive"
tab <- read.csv(file.path(archive, "inputs/manual_annotations/T2_HF_secondary.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
tab <- tab[order(as.integer(tab$hf_subcluster)), ]
label <- rep("", nrow(tab))
for (column in c("hf_subtype_label", "hf_subtype_final", "hf_lineage_final")) {
  candidate <- trimws(as.character(tab[[column]]))
  candidate[is.na(candidate)] <- ""
  use <- label == "" & candidate != ""
  label[use] <- candidate[use]
}
if (any(label == "")) stop("Missing secondary annotation label")
labels <- unique(label)
palette_path <- file.path(archive, "inputs/manual_annotations/T2_HF_celltype_colors.csv")
palette <- read.csv(palette_path, stringsAsFactors = FALSE)
if (!setequal(palette$cell_type, labels) || anyDuplicated(palette$cell_type) ||
    any(!grepl("^#[0-9A-Fa-f]{6}$", palette$color))) {
  stop("The publication palette must have one valid color for each secondary annotation label")
}
palette <- palette[match(labels, palette$cell_type), ]
write.csv(palette, file.path(archive, "inputs/manual_annotations/T2_HF_celltype_colors.csv"), row.names = FALSE)
print(palette, row.names = FALSE)
