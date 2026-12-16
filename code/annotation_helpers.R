# Helpers used by the clustering and microenvironment analyses to attach
# biological labels to unsupervised clusters.
#
# Why this file exists
# --------------------
# Louvain numbers its clusters by decreasing size. Two clusters of similar size
# can therefore exchange their numbers between two runs of the very same code -
# a different package version, or a handful of cells crossing the boundary, is
# enough. A label vector keyed on those numbers, such as
#   c("3" = "Oligodendrocytes", "4" = "Tumour NPC-like")
# then mislabels both clusters silently: no error, no warning, and every
# downstream result inherits the swap.
#
# Labels are therefore matched to clusters through marker expression, so the
# annotation follows the biology rather than the numbering.

# Mean expression of a set of genes in each cluster, z-scored across clusters so
# that every gene contributes on the same scale. This is the quantity a DotPlot
# displays as colour.
cluster_marker_zscores <- function(object, cluster_ids, genes, assay = "RNA") {
  expr <- GetAssayData(object, assay = assay, layer = "data")
  cluster_ids <- as.character(cluster_ids)
  cluster_levels <- as.character(sort(as.integer(unique(cluster_ids))))

  stopifnot(all(genes %in% rownames(expr)))
  stopifnot(length(cluster_ids) == ncol(expr))

  average_expression <- sapply(cluster_levels, function(cl) {
    Matrix::rowMeans(expr[genes, cluster_ids == cl, drop = FALSE])
  })

  # scale() works on columns, so transpose to scale each gene across clusters
  z <- t(scale(t(average_expression)))

  # A gene with no variance across clusters carries no information
  z[is.na(z)] <- 0
  z
}

# Score every (cluster, population) pair, then match populations to clusters
# one-to-one, strongest pair first. Clusters still unmatched once every
# population has been used receive `unmatched_label`.
match_labels_to_clusters <- function(object, cluster_ids, marker_list,
                                     unmatched_label = "Unclear",
                                     assay = "RNA") {
  # Keep only the markers measured by the Flex probe panel
  marker_list <- lapply(marker_list, intersect, rownames(object))
  stopifnot(all(lengths(marker_list) > 0))

  z <- cluster_marker_zscores(object, cluster_ids,
                              unique(unlist(marker_list)), assay = assay)

  # rows = clusters, columns = candidate populations
  scores <- sapply(marker_list, function(genes) {
    colMeans(z[genes, , drop = FALSE])
  })
  scores <- matrix(scores, nrow = ncol(z),
                   dimnames = list(colnames(z), names(marker_list)))

  stopifnot(nrow(scores) >= ncol(scores))

  assignment <- setNames(rep(NA_character_, nrow(scores)), rownames(scores))
  remaining <- scores

  while (nrow(remaining) > 0 && ncol(remaining) > 0) {
    best <- which(remaining == max(remaining), arr.ind = TRUE)[1, ]
    assignment[rownames(remaining)[best[["row"]]]] <-
      colnames(remaining)[best[["col"]]]
    remaining <- remaining[-best[["row"]], -best[["col"]], drop = FALSE]
  }

  assignment[is.na(assignment)] <- unmatched_label

  # Every population must have been matched exactly once, to a cluster that is
  # genuinely enriched for its own markers. These checks stop the render rather
  # than let a wrong annotation propagate.
  matched <- assignment[assignment != unmatched_label]
  stopifnot(setequal(matched, names(marker_list)))
  stopifnot(!anyDuplicated(matched))
  stopifnot(all(mapply(function(cl, lab) scores[cl, lab] > 0,
                       names(matched), matched)))

  list(assignment = assignment, scores = scores)
}
