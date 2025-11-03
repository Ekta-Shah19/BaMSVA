#' Title Function to map the SEACells/metacells to individual single-cells
#'
#' @param cids cell ids of single-cells
#' @param index Index of the cell type being mapped
#' @param path Path to directory containing all files
#'
#' @return An index file that maps metacells to Single-cells

map_SEACell_to_Cells <- function(cids, index, path) {
  fname <- sprintf("%s/CType%d_Model_A.txt", path, index)
  model_A <- as.matrix(fread(file = fname, sep = "\t", header = FALSE))
  seacell.id <- model_A[1, 2:dim(model_A)[2]]
  cell.id <- model_A[2:dim(model_A)[1], 1]

  model.A <- model_A[2:dim(model_A)[1], 2:dim(model_A)[2]]
  model_A <- matrix(as.numeric(model.A), nrow = dim(model.A)[1], ncol = dim(model.A)[2])
  rownames(model_A) <- cell.id
  colnames(model_A) <- seacell.id
  cell_seacell_map <- matrix("STR", nrow = length(seacell.id), ncol = 3)

  for (i in 1:length(seacell.id)) {
    subset_indx <- which.max(model_A[, i])
    indx <- which(cids == cell.id[subset_indx])
    cell_seacell_map[i, 1] <- seacell.id[i]
    cell_seacell_map[i, 2] <- cids[indx]
    cell_seacell_map[i, 3] <- indx
  }

  fname <- sprintf("%s/Ctype%d_SEACell_Map.txt", path, index)
  write.table(cell_seacell_map, fname, sep = "\t", row.names = FALSE, col.names = TRUE)

  return(cell_seacell_map)
}
