#' Balanced Sampling
#'
#' @param sce A single-cell experiment object for the original transcriptomic profile
#' @param n_hvgs Number of highly variable genes under consideration
#' @param path Output directory
#'
#'
#' @return NULL
#'
balanced_sampling <- function(sce, n_hvgs, path) {
  granularity <- 0.05
  n_cells <- length(sce$celltype)
  n_seacells <- round(granularity * n_cells)

  celltypes <- names(sort(table(sce$celltype), decreasing = TRUE))
  nctype <- length(celltypes)
  for (i in 1:nctype) {
    index <- which(sce$celltype == celltypes[i])
    sub_sce <- sce[, index]

    cell_freq <- length(sce$celltype[index])
    cell_ratio <- cell_freq / n_cells
    if (cell_ratio > granularity) {
      quo <- floor(cell_freq / 10000)
      if (quo > 0) {
        upper_bound <- granularity * (quo * 10000)
      } else {
        upper_bound <- granularity * 10000
      }
      seacell_count <- min(upper_bound, round(cell_ratio * n_seacells))
    } else {
      cell_ratio <- granularity
      seacell_count <- min(round(cell_ratio * n_seacells), cell_freq)
    }
    print(sprintf("#Cells: %d   #SEACells: %d", cell_freq, seacell_count))

    if ((cell_freq - seacell_count) > 10) {
      fname <- sprintf("%s/Subset.h5ad", path)
      writeH5AD(sub_sce, file = fname)

	reticulate::py_require("SEACells")
	reticulate::py_require("scanpy")
	reticulate::py_require("pandas")
      reticulate::source_python(system.file("py/seacells.py", package = "BaMSVA"), envir = globalenv())
      run_seacells(path, n_hvgs, seacell_count, i)

    } else {
      # if all cells are being preserved, expression files are same,
      # model file is a diagonal matrix of 1s and map is 1-to-1.
      seacell_count <- cell_freq
      scellid <- sprintf("SEACell-%d", 1:seacell_count)
      map <- cbind(
        rep(celltypes[i], seacell_count),
        scellid,
        rep(1, seacell_count)
      )
      colnames(map) <- c("celltype", "SEACell", "count")
      fname <- sprintf("%s/BalancedSampling/CType%d_Map.csv", path, i)
      write.table(map, fname,
                  sep = ",", row.names = FALSE,
                  col.names = TRUE, quote = FALSE
      )

      expr <- as.matrix(counts(sub_sce))
      rownames(expr) <- rownames(sub_sce)
      colnames(expr) <- scellid
      fname <- sprintf("%s/BalancedSampling/CType%d_ExprFile.txt", path, i)
      write.table(expr, fname,
                  sep = "\t",
                  row.names = TRUE, col.names = NA, quote = FALSE
      )

      model <- diag(1, seacell_count)
      model <- rbind(scellid, model)
      gids <- c("index", colnames(sce))
      model <- cbind(gids, model)
      fname <- sprintf("%s/BalancedSampling/CType%d_Model_A.txt", path, i)
      write.table(model, fname,
                  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
      )
    }
  }
}


