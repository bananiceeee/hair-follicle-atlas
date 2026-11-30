# Expression of goat outer follicle panel markers in the frozen mouse HF atlas.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply mouse RDS, figure directory, and source-data directory.")
suppressPackageStartupMessages(library(Matrix))
object <- readRDS(args[1])
rna <- attr(object, "assays")[["RNA"]]
counts <- attr(rna, "counts")
metadata <- attr(object, "meta.data")
stopifnot(inherits(counts, "sparseMatrix"), ncol(counts) == 6026L,
          identical(colnames(counts), rownames(metadata)))
cell_type <- as.character(metadata$hf_subtype_label)
cell_type[cell_type == "unknow"] <- "Unknown"
group_order <- c("ORS B1", "ORS B2", "ORS SB/HFSC", "uHF", "uCP", "mCP",
                 "S100a8+CP", "IRS/CX", "Unknown", "SG")
stopifnot(setequal(cell_type, group_order))
# Seven markers actually detected in the published-figure goat ORS panel,
# followed by three markers in the mouse secondary ORS annotation panel.
markers <- c("Krt19", "Krt79", "Barx2", "Sox9", "Krt6a", "Cst6", "S100a8",
             "Krt5", "Il11ra1", "Serpinb2")
match_rows <- lapply(markers, function(gene) which(tolower(rownames(counts)) == tolower(gene)))
stopifnot(all(lengths(match_rows) == 1L))
indices <- unlist(match_rows)
totals <- Matrix::colSums(counts)
stopifnot(all(totals > 0))
selected <- as.matrix(counts[indices, , drop = FALSE])
normalized <- sweep(selected, 2, totals, "/") * 10000
n_goat <- 7L
summaries <- do.call(rbind, lapply(group_order, function(group) {
  use <- cell_type == group
  data.frame(cell_type = group, gene = rownames(counts)[indices], n_cells = sum(use),
    panel = rep(c("Goat ORS/CP panel", "Mouse ORS panel"), c(n_goat, 3L)),
    percent_expressed = rowMeans(selected[, use, drop = FALSE] > 0) * 100,
    mean_normalized_expression = rowMeans(normalized[, use, drop = FALSE]))
}))
summaries$scaled_expression <- ave(log1p(summaries$mean_normalized_expression),
  summaries$gene, FUN = function(x) if (sd(x) > 0) as.numeric(scale(x)) else x * 0)
out_stem <- "goat_ORS_CP_markers_in_mouse_HF"
for (folder in args[2:3]) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
write.table(summaries, file.path(args[3], paste0(out_stem, ".tsv")),
  row.names = FALSE, sep = "	", quote = FALSE)
palette <- colorRampPalette(c("#4575B4", "#F7F7E8", "#B30839"))(101)
cols <- function(z) palette[1L + round((pmax(-2.5, pmin(2.5, z)) + 2.5) * 20)]
draw <- function() {
  par(family = "sans", mar = c(4.0, 8.0, 2.9, 9.8), xpd = NA, mgp = c(1.6, 0.35, 0))
  plot.new()
  plot.window(xlim = c(0.5, 10.5), ylim = c(0.5, 10.5), xaxs = "i", yaxs = "i")
  grid_at <- seq(0.5, 10.5)
  segments(0.5, grid_at, 10.5, grid_at, col = "#E4E4E4", lwd = 0.6)
  segments(grid_at, 0.5, grid_at, 10.5, col = "#E4E4E4", lwd = 0.6)
  segments(7.5, 0.5, 7.5, 10.5, col = "#666666", lwd = 1)
  x <- match(tolower(summaries$gene), tolower(markers))
  y <- 11L - match(summaries$cell_type, group_order)
  points(x, y, pch = 16, col = cols(summaries$scaled_expression),
         cex = 2.15 * sqrt(summaries$percent_expressed / 100))
  axis(1, at = seq_along(markers), labels = FALSE, tck = -0.014)
  text(seq_along(markers)+0.05, 0.18, markers, srt = 55, adj = 1, cex = 0.88, font = 3)
  axis(2, at = 10:1, labels = group_order, las = 1, tick = FALSE, cex.axis = 0.87)
  box()
  text(c(4, 9), 11.0, c("Goat ORS/CP panel", "Mouse ORS panel"), font = 2, cex = 0.92)
  lx <- 11.05
  text(lx, 9.95, "Scaled expression", adj = 0, cex = 0.85)
  colors_x <- seq(lx, lx + 2.35, length.out = 102)
  rect(head(colors_x, -1), 8.95, tail(colors_x, -1), 9.5, col = palette, border = NA)
  text(seq(lx, lx+2.35, length.out = 3), 8.6, c("-2.5", "0", "2.5"), cex = 0.73)
  text(lx, 7.1, "Cells expressing (%)", adj = 0, cex = 0.85)
  levels <- c(25, 50, 75, 100)
  points(rep(lx+0.26, 4), 6:3, pch = 16, cex = 2.15*sqrt(levels/100))
  text(lx+0.65, 6:3, levels, adj = 0, cex = 0.78)
}
grDevices::cairo_pdf(file.path(args[2], paste0(out_stem, ".pdf")), width=7.0, height=4.2)
draw()
invisible(dev.off())
grDevices::png(file.path(args[2], paste0(out_stem, ".png")), width=7.0, height=4.2,
              units="in", res=600, type="cairo")
draw()
invisible(dev.off())
print(summaries[order(match(tolower(summaries$gene), tolower(markers)),
                      -summaries$mean_normalized_expression), c("gene", "cell_type", "percent_expressed", "mean_normalized_expression")],
      row.names = FALSE)
