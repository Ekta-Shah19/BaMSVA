#' Title R_to_Py_Test
#'
#' @description The function creates a plot in Python
#'
#'
#' @param fname Read an H5AD file as input for which it generates
#' the UMAP plots
#' @param opdir Output directory to which it saves the plots
#'
#' @param imgdim1 width of the file to which plot is saved
#' @param imgdim2 length of the file to which plot is saved
#'
#' @return text from python
#' @export
#'
plot_h5ad <- function(fname, opdir, imgdim1, imgdim2){
  reticulate::py_require("scanpy")
  reticulate::py_require("pandas")
  reticulate::source_python(system.file("py/plotpy.py", package = "BaMSVA"), envir = globalenv())
  result <- plotpy(fname, opdir, imgdim1, imgdim2)
  return(0)
}
