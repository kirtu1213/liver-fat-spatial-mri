# Direction-specific pathway over-representation and preranked enrichment.

over_representation <- function(query_genes, measured_background, gene_sets,
                                min_size = 5L, max_size = 500L) {
  background <- unique(intersect(measured_background, unlist(gene_sets, use.names = FALSE)))
  query <- unique(intersect(query_genes, background))
  rows <- lapply(names(gene_sets), function(term) {
    members <- unique(intersect(gene_sets[[term]], background))
    if (length(members) < min_size || length(members) > max_size) return(NULL)
    overlap <- intersect(query, members)
    p <- stats::phyper(
      q = length(overlap) - 1L,
      m = length(members),
      n = length(background) - length(members),
      k = length(query),
      lower.tail = FALSE
    )
    data.frame(term = term, query_n = length(query), set_n = length(members),
               overlap_n = length(overlap), p = p,
               overlap_genes = paste(sort(overlap), collapse = ";"))
  })
  result <- do.call(rbind, rows)
  if (is.null(result)) return(data.frame())
  result$fdr <- stats::p.adjust(result$p, method = "BH")
  result[order(result$fdr, result$p), ]
}

preranked_enrichment <- function(statistic, pathways, min_size = 10L, max_size = 500L) {
  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("Install the Bioconductor package 'fgsea' to run preranked enrichment")
  }
  statistic <- sort(statistic[is.finite(statistic)], decreasing = TRUE)
  result <- fgsea::fgseaMultilevel(
    pathways = pathways, stats = statistic,
    minSize = min_size, maxSize = max_size
  )
  result$padj <- stats::p.adjust(result$pval, method = "BH")
  result
}
