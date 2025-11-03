#' Title Plots the distribution of the SEACells over the original data distribution
#'
#' @param sce The SCE object for the original data
#' @param path Path to the directory containing the balanced SEACells
#'
#' @return NULL
#'
#'
#' @export
#'
plot_seacells_distribution <- function(sce, path) {
  dir <- sprintf("%s/BalancedSampling", path)
  ids <- colnames(sce)

  tab <- table(sce$celltype)
  seacell_indicator <- matrix(FALSE, nrow = length(ids), ncol = 1)
  n_celltypes <- length(tab)
  for (i in 1:n_celltypes) {
    map <- map_SEACell_to_Cells(ids, i, dir)
    indx <- as.numeric(map[, 3])
    seacell_indicator[indx] <- TRUE
  }
  sce$seacell <- seacell_indicator

  hvg.fname <- sprintf("%s/HVG_UMAP.txt", path)
  umap_comps <- as.matrix(read.table(file = hvg.fname, sep = "\t", header = FALSE))
  pcs <- umap_comps
  colnames(pcs) <- cbind("PC1", "PC2")
  ggplot() +
    geom_point(data = as.data.frame(pcs), aes(x = PC1, y = PC2), colour = "grey", size = 2, alpha = 0.8) +
    geom_point(data = as.data.frame(pcs)[sce$seacell == TRUE, ], aes(x = PC1, y = PC2), colour = "red", size = 2, alpha = 0.4)
  ggsave(sprintf("%s/HVG_UMAP_SEACell_Distribution.jpeg", dir), width = 12, height = 10)
}
