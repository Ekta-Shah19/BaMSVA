#' Title Estimates the number of surrogate variables
#'
#' @description It estimates the number of surrogate variables in the data
#' based on the eigengap heuristic. Note that this is a modification from the
#' original heuristic used in the SVA package, which is much more time consuming.
#' Also, the approach for computing the H matrix is changed. Here the RCPPEigen package is
#' used for faster matrix multiplication. Also svd() is replaced by svds(), to compute only
#' the k largest eigenvectors, while performing eigendecomposition of the matrix.
#'
#' @param dat Expression File
#' @param mod Model matrix
#'
#' @return number of SVs
bamsva_num_sv <- function(dat, mod) {
  n <- ncol(dat)
  m <- nrow(dat)
  H <- eigenMatMult(mod, solve(t(mod) %*% mod) %*% t(mod))
  res <- dat - t(eigenMatMult(H, t(dat)))
  ndims = min(round(dim(dat) * 0.25), 200)
  uu <- svds(res, ndims, nu = 0, nv = 0)

  sv <- uu$d[which(uu$d > 0.0001)]
  ndf <- min(m, n) - ceiling(sum(diag(H)))
  egap <- rep(1, ndf)
  for (i in 2:ndf) {
    egap[i - 1] <- sv[i - 1] - sv[i]
  }

  low_egap_indx <- which(egap < 1.00)

  # Searching for a continous stretch of low eigengap index
  for (i in 1:length(low_egap_indx)) {
    indx1 <- low_egap_indx[i]
    indx3 <- low_egap_indx[i + 2]
    if (indx3 - indx1 == 2) {
      break
    }
  }
  n_sv <- indx1

  return(n_sv)
}
