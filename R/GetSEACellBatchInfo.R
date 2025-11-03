#' Title Function to map the batch variables from the single-cell to
#' metacell resolution
#'
#' @param batch batch variable for the single-cells
#' @param path Path to directory containing the Cell-type specific metacells
#' @param n_batch Number of batch variable
#' @param umap UMAP coordinates for the original data distribution
#'
#' @return batch varibles for the metacell resolution
#' @export
GetSEACellBatchInfo <- function(batch, path, n_batch, umap) {
  files <- list.files(path, pattern = "\\SEACell_Map.txt$")

  for (i in 1:length(files)) {
    fname <- sprintf("%s/Ctype%d_SEACell_Map.txt", path, i)
    map <- as.matrix(read.table(fname, sep = "\t", header = TRUE))
    indx <- as.numeric(map[, 3])

    if (n_batch > 1) {
      ctype.scell.batch <- batch[indx, ]
    } else {
      ctype.scell.batch <- batch[indx]
    }

    if (i == 1) {
      scell.batch <- ctype.scell.batch
    } else {
      if (n_batch > 1) {
        scell.batch <- rbind(scell.batch, ctype.scell.batch)
      } else {
        scell.batch <- c(scell.batch, ctype.scell.batch)
      }
    }
  }
  fname <- sprintf("%s/SEACells_Batch_Info.txt", path)
  write.table(scell.batch, file = fname, sep = "\t", row.names = FALSE, col.names = FALSE)

  #colnames(umap) <- cbind("PC1", "PC2")

  #if (n_batch > 1) {
  #  for (j in 1:n_batch) {
  #    fname <- sprintf("%s/HVG_UMAP1_BATCH%d.jpeg", path, j)
  #    plot(umap, scell.batch[, j], fname, "Unadjusted")
  #  }
  #} else {
  #  fname <- sprintf("%s/HVG_UMAP1_BATCH.jpeg", path)
  #  plot(umap, scell.batch, fname, "Unadjusted")
  #}

  return(scell.batch)
}
