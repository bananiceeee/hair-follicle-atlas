# Run after 02_HF_secondary/06_cellchat_HF.R. Frozen current results only.
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/hf_downstream_contract.R")
if (!requireNamespace("CellChat", quietly = TRUE)) stop("CellChat is required for network plotting")
library(ggplot2)
root <- paper_hf_root
input_root <- file.path(root, "results/mouse_T2/analysis/07b_cellchat_HF_subtypes_current_annotation")
paper_hf_require_current(input_root)
output <- file.path(root, "figures/Fig5/supplement/03_CellChat/HF")
palette <- read.csv(file.path(root, "inputs/manual_annotations/T2_HF_celltype_colors.csv"),
                    stringsAsFactors = FALSE)
stopifnot(all(c("cell_type", "color") %in% names(palette)))
cols <- setNames(palette$color, palette$cell_type)
condition_labels <- c(M = "H (high density)", X = "L (low density)")
objects <- setNames(lapply(c("M", "X"), function(g)
  readRDS(file.path(input_root, paste0("07b_T2_HF_cellchat_", g, ".rds")))), c("M", "X"))
for (cc in objects) {
  labs <- rownames(cc@net$count)
  if (!all(c("ORS B1", "ORS B2") %in% labs) || "ORS B" %in% labs)
    stop("CellChat object lacks current separate ORS B1/B2")
  if (!all(labs %in% names(cols))) stop("HF palette lacks CellChat node labels")
}
stopifnot(identical(rownames(objects$M@net$count), rownames(objects$X@net$count)))
save_network <- function(draw, stem) {
  stem <- paste0(stem, getOption("aroh.plot_suffix", ""))
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  for (format in c("pdf", "png")) {
    if (format == "pdf") grDevices::cairo_pdf(paste0(stem, ".pdf"),
       width = 110/25.4, height = 100/25.4, pointsize = 7)
    else grDevices::png(paste0(stem, ".png"), width = 110, height = 100,
                         units = "mm", res = 600, pointsize = 7)
    tryCatch(draw(), finally = grDevices::dev.off())
  }
}
max_size <- max(vapply(objects, function(cc) max(table(cc@idents)), numeric(1)))
for (measure in c("count", "weight")) {
  max_edge <- max(vapply(objects, function(cc) max(cc@net[[measure]]), numeric(1)))
  for (condition in c("M", "X")) {
    cc <- objects[[condition]]
    adjacency <- cc@net[[measure]]
    weights <- as.numeric(table(cc@idents)[rownames(adjacency)])
    title <- paste(condition_labels[[condition]],
                   if (measure == "count") "interaction count" else "interaction weight")
    draw <- function() CellChat::netVisual_circle(adjacency, vertex.weight = weights,
      color.use = cols[rownames(adjacency)], vertex.weight.max = max_size,
      edge.weight.max = max(max_edge, .Machine$double.eps), weight.scale = TRUE,
      vertex.label.cex = 0.8, label.edge = FALSE, title.name = title)
    save_network(draw, file.path(output, paste0(condition, "_", measure, "_network")))
  }
}
z <- read.csv(file.path(input_root, "07b_cellchat_network_summary_M_X.csv"))
for (measure in c("count", "weight")) {
  col <- paste0("interaction_", measure)
  total <- aggregate(z[[col]], list(condition = z$condition), sum)
  names(total)[2] <- "value"
  total$density <- factor(c(M = "H", X = "L")[total$condition], levels = c("L", "H"))
  p <- ggplot(total, aes(density, value, fill = density)) + geom_col(width = .6) +
    scale_fill_manual(values = c(L = "#537FAB", H = "#C86666"), guide = "none") +
    labs(x = "Hair density", y = if (measure == "count") "Predicted interaction count" else "Summed interaction weight") +
    theme_classic(base_size = 7)
  paper_ggsave(file.path(output, paste0("M_X_", measure, "_comparison.pdf")), p,
               width = 85, height = 75, units = "mm")
}
write.csv(z, file.path(root, "figures/Fig5/source_data/CellChat_network_current.csv"), row.names = FALSE)
