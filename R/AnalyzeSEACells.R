#' @title Basic Data Pre-processing
#'
#' @description Reads cell-type specific anndata objects
#' and then merges them into SEACell representation for the
#' entire data set. And also creates an SCE object for it.
#'
#'
#' @param path Path to the directory containing the cell-type specific files
#'
#' @param n_hvgs Number of highly variable genes to extract
#'
#' @return A processed SCE object for the SEACells representation
#'
#' @export
AnalyzeSEACells <- function(path, n_hvgs) {
  seacells <- MergeBalancedSEACellSamples(path)
  expr <- seacells$expr
  seacell.type <- c(seacells$ctype)
  seacell.id <- colnames(expr)
  genes <- rownames(expr)

  print(sprintf("Updated Dimension: %d x %d", dim(expr)[1], dim(expr)[2]))

  seacells_sce <- SingleCellExperiment::SingleCellExperiment(list(counts = expr),
                                       colData = S4Vectors::DataFrame(celltype = seacell.type, cellid = seacell.id),
                                       rowData = S4Vectors::DataFrame(genes = genes)
  )

  return(seacells_sce)
}
