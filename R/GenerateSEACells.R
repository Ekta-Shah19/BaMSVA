#' Generate SEACells
#' Takes the original expression profile as input and transforms the data
#' from single-cell resolution to metacell resolution.
#' It first checks if previous metacell expression profiles exists.
#' If yes, then read the pre-saved files, else
#' performing balanced sampling of metacells.
#'
#' @param sce Single Cell Experiment object in the original data resolution
#' @param path Path to save the metacell profiles
#' @param n_hvgs #Highly variable genes to take into consideration
#'
#' @return Expression profile in metacell resolution
#'
#' @export
#'
GenerateSEACells <- function(sce, path, n_hvgs) {
  mc.dir <- sprintf("%s/BalancedSampling", path)
  if(!dir.exists(mc.dir)){
    dir.create(mc.dir)
  }
  print(mc.dir)

  fname <- sprintf("%s/Metacells.h5ad", mc.dir)
  if (file.exists(fname)) {
    print("Pre-existing SEACell Expression Profiles Found")
    sce_seacells <- readH5AD(fname)
  } else {
    print("Executing SEACells Algorithms")

    balanced_sampling(sce, n_hvgs, path)
    sce_seacells <- AnalyzeSEACells(mc.dir, n_hvgs)
  }
  sce_seacells <- AnalyzeData(sce_seacells, n_hvgs)

  return(sce_seacells)
}
