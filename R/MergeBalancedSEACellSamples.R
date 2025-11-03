#' Title Function to merge the cell-type specific metacells to form the
#' metacell representation of entire data.
#'
#' @param path Path to directory containing the Cell-type specific metacells
#'
#' @return list of the merged expression matrix and cell types

MergeBalancedSEACellSamples <- function(path) {
  files <- list.files(path, pattern = "\\_Map.csv$")

  for (i in 1:length(files)) {
    fname <- sprintf("%s/CType%d_ExprFile.txt", path, i)
    mc_expr <- as.matrix(data.table::fread(file = fname, sep = "\t", header = T))

    genes <- mc_expr[, 1]
    seacells <- colnames(mc_expr)[2:dim(mc_expr)[2]]
    seacell.id <- sprintf("CType%d.%s", i, seacells)
    expr <- mc_expr[, 2:dim(mc_expr)[2]]
    mc_expr <- matrix(as.numeric(expr), nrow = dim(expr)[1], ncol = dim(expr)[2])
    rownames(mc_expr) <- genes
    colnames(mc_expr) <- seacell.id

    fname <- sprintf("%s/CType%d_Map.csv", path, i)
    mat <- as.matrix(utils::read.table(file = fname, sep = ",", header = T))

    seacells <- as.matrix(stringr::str_replace_all(seacells, "\\.", "-"),
                          nrow = length(seacells),
                          ncol = 1
    )
    colnames(seacells) <- "SEACell"

    if (i == 1) {
      merged_expr <- mc_expr
      celltype <- mat[, 1]
    } else {
      merged_expr <- merge(merged_expr, mc_expr, by = "row.names", all = TRUE)
      rownames(merged_expr) <- merged_expr[, 1]
      merged_expr <- merged_expr[, 2:dim(merged_expr)[2]]
      celltype <- c(celltype, t(mat[, 1]))
    }
  }

  celltype <- as.matrix(celltype, nrow = length(celltype), ncol = 1)
  merged_expr[is.na(merged_expr)] <- 0

  # Merged Expression Profiles are of type list, converting them to matrix
  genes <- rownames(merged_expr)
  cellid <- colnames(merged_expr)
  merged_expr <- matrix(as.numeric(unlist(merged_expr)),
                        nrow = dim(merged_expr)[1],
                        ncol = dim(merged_expr)[2]
  )
  rownames(merged_expr) <- genes
  colnames(merged_expr) <- cellid

  return(list(expr = merged_expr, ctype = celltype))
}
