#' Title Modified version of SVA
#'
#' @param dat Data matrix
#' @param mod Model matrix
#' @param mod0 Null matrix
#' @param n.sv Number of SVs
#'
#' @return list with estimated SVs
my_sva <- function(dat, mod, mod0 = NULL, n.sv = NULL) {
  if (!is.null(n.sv) && n.sv == 0) {
    warning("Returning zero surrogate variables as requested")
    return(list(
      sv = matrix(nrow = ncol(dat), ncol = 0),
      pprob.gam = rep(0, nrow(dat)), pprob.b = NULL, n.sv = 0
    ))
  }
  if (is.null(n.sv)) {
    n.sv <- bamsva_num_sv(dat, mod)
  }
  if (n.sv > 0) {
    cat(paste("Number of significant surrogate variables is: ", n.sv, "\n"))
    return(my_twostepsva_build(dat = dat, mod = mod, n.sv = n.sv))
  } else {
    cat("No significant surrogate variables\n")
    return(list(
      sv = matrix(nrow = ncol(dat), ncol = 0),
      pprob.gam = rep(0, nrow(dat)), pprob.b = NULL, n.sv = 0
    ))
  }
}
