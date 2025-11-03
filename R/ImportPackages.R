#' @import SummarizedExperiment
#' @import SingleCellExperiment
#' @import scran
#' @import BiocParallel
#' @import ggplot2
#' @import RSpectra
#' @import Rcpp
#' @import sva
#' @importFrom scater runUMAP
#' @importFrom scuttle logNormCounts
#' @importFrom S4Vectors DataFrame
#' @importFrom zellkonverter writeH5AD readH5AD
#' @importFrom data.table fread fwrite
#' @importFrom utils read.table write.table
#' @importFrom stats model.matrix qnorm density smooth.spline predict var dnorm pf cor

# Load python packages
.onLoad <- function(libname, pkgname) {
  reticulate::configure_environment(pkgname)
	reticulate::py_require("scanpy")
	reticulate::py_require("pandas")
	reticulate::py_require("ipywidgets")
	reticulate::py_require("jupyter")
	reticulate::py_require("SEACells")
}
#
