#' @title Basic Data Pre-processing
#'
#' @description Performs initial tasks on the data, like
#' log-transform, finding highly-variable genes
#' and dimensionality reduction using PCA and UMAPs.
#'
#'
#' @param sce A single-cell experiment(SCE) object
#'
#' @param n_hvgs Number of highly variable genes to extract
#'
#' @return A processed SCE object
#'
#' @export

AnalyzeData <- function(sce, n_hvgs) {
  if (!("logcounts" %in% names(assays(sce)))) {
    set.seed(50)
    clust <- quickCluster(sce)
    sce <- computeSumFactors(sce, cluster = clust, min.mean = 0.1)
    sce <- logNormCounts(sce)
  }

  n_genes <- length(rownames(sce))
  if (n_hvgs < n_genes) {
    if (!("hvgs" %in% names(rowData(sce)))) {
      dec <- modelGeneVar(sce)
      top_HVGs <- getTopHVGs(dec, n = n_hvgs)
      genes <- rownames(sce)
      hvgs <- genes %in% top_HVGs
      SummarizedExperiment::rowData(sce) <- DataFrame(genes = genes, hvgs = hvgs)
    } else {
      genes <- rownames(sce)
      hvgs <- rowData(sce)$hvgs
      top_HVGs <- genes[hvgs]
    }
  } else {
    top_HVGs <- rownames(sce)
  }


  if (!("UMAP" %in% SingleCellExperiment::reducedDimNames(sce))) {
    sce <- fixedPCA(sce, subset.row = top_HVGs)
    sce <- runUMAP(sce, dimred = "PCA")
  }

  return(sce)
}
