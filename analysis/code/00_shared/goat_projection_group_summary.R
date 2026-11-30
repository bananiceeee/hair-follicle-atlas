# Summarize saved single-cell module scores under the current goat annotation.
goat_projection_group_summary <- function(meta, selected, annotation) {
  clusters <- as.character(meta$seurat_clusters)
  idx <- match(clusters, as.character(annotation$cluster))
  stopifnot(!anyDuplicated(annotation$cluster), !anyNA(idx),
            all(selected$score_name %in% names(meta)))
  group <- annotation[["Cell type"]][idx]
  stopifnot(!anyNA(group))
  groups <- split(seq_len(nrow(meta)), group)
  do.call(rbind, lapply(seq_len(nrow(selected)), function(i) {
    program <- selected[i, ]
    scores <- meta[[program$score_name]]
    stopifnot(all(is.finite(scores)))
    thresholds <- quantile(scores, c(.75, .90), names = FALSE)
    stats <- do.call(rbind, lapply(groups, function(indices) {
      values <- scores[indices]
      data.frame(n_cells = length(values), mean_score = mean(values),
        median_score = median(values), pct_top25 = mean(values >= thresholds[1]) * 100,
        pct_top10 = mean(values >= thresholds[2]) * 100)
    }))
    keys <- c("dataset", "program_id", "program_class", "program_direction", "seed_gene",
              "context", "top_n", "score_name", "prefix", "label")
    cbind(data.frame(group = names(groups), group_col = "cell_type"),
          program[rep(1L, length(groups)), keys, drop = FALSE], stats)
  }))
}
