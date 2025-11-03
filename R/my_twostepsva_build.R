#' Title Computes the surrogate variables
#'
#' @details This is again a slightly updated version of the original approach.
#' There are two primary modifications - (1) To reduce matrix multiplication costs,
#' the RCppEigen package is used in different steps, and (2) svds() is used instead of svd().
#' Also, a slightly updated version of f.pvalue is used here.
#'
#' @param dat Expression profiles
#' @param mod model matrix
#' @param n.sv number of surrogate variables being estimated
#'
#' @return Estimated SVs
my_twostepsva_build <- function(dat, mod, n.sv) {
  n <- ncol(dat)
  m <- nrow(dat)
  H <- eigenMatMult(mod, solve(t(mod) %*% mod) %*% t(mod))
  res <- dat - t(eigenMatMult(H, t(dat)))
  uu <- svds(res, k = n.sv, nu = 0, nv = n.sv)
  ndf <- n - ceiling(sum(diag(H)))
  dstat <- uu$d[1:ndf]^2 / sum(uu$d[1:ndf]^2)
  res.sv <- uu$v[, 1:n.sv, drop = FALSE]
  use_var <- matrix(rep(FALSE, n.sv * m), ncol = n.sv)
  pp <- matrix(rep(FALSE, n.sv * m), ncol = n.sv)
  for (i in 1:n.sv) {
    mod <- cbind(rep(1, n), res.sv[, i])
    mod0 <- cbind(rep(1, n))
    pp[, i] <- f.pvalue_new(dat, mod, mod0)
    use_var[, i] <- edge.lfdr(pp[, i]) < 0.1
  }

  for (i in ncol(use_var):1) {
    #This IF condition has been modified slightly.
    #The original code had (sum(use.var[, i]) < n), which was fair if using bulk expression data.
    #However, for single-cell data this constraint isn't fair.
    #So, in BaM-SVA it is modified such that an estimated SV is considered insignificant only if
    #the proportion of genes significantly associated to the SV is less than 2% of the set.
    if (sum(use_var[, i]) < round(0.02 * m)) {
      use_var <- as.matrix(use_var[, -i])
      n.sv <- n.sv - 1
      if (n.sv <= 0) {
        break
      }
    }
  }
  print(sprintf("Estimating %d SVs from the data",n.sv))
  if (n.sv > 0) {
    sv <- matrix(0, nrow = n, ncol = n.sv)
    # dat <- t(scale(t(dat), scale = FALSE))
    for (i in 1:n.sv) {
      uu <- svds(res[use_var[, i], ], n.sv, nu = 0, nv = n.sv)
      maxcor <- 0
      for (j in 1:n.sv) {
        if (abs(cor(uu$v[, j], res.sv[, i])) > maxcor) {
          maxcor <- abs(cor(uu$v[, j], res.sv[, i]))
          sv[, i] <- uu$v[, j]
          index <- j
        }
      }
    }
    pprob.gam <- use_var %*% rep(1, n.sv) > 0
    retval <- list(
      sv = sv, pprob.gam = pprob.gam, pprob.b = NULL,
      n.sv = n.sv
    )
    return(retval)
  } else {
    sv <- rep(0, n)
    ind <- rep(0, m)
    n.sv <- 0
    retval <- list(
      sv = sv, pprob.gam = rep(0, m), pprob.b = NULL,
      n.sv = n.sv
    )
    return(retval)
  }
}
