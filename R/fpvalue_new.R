#' Title Compute f statistic p-values
#'
#' @param dat Data matrix
#' @param mod Model matrix
#' @param mod0 Null model matrix
#'
#' @return f statistic p-values
f.pvalue_new <- function (dat, mod, mod0)
{
  n <- dim(dat)[2]
  m <- dim(dat)[1]
  df1 <- dim(mod)[2]
  df0 <- dim(mod0)[2]
  p <- rep(0, m)
  Id <- diag(n)
  #resid <- dat %*% (Id - mod %*% solve(t(mod) %*% mod) %*% t(mod))
  resid <- eigenMatMult(dat, (Id - eigenMatMult(mod, solve(t(mod) %*% mod) %*% t(mod))))
  rss1 <- rowSums(resid * resid)
  rm(resid)
  #resid0 <- dat %*% (Id - mod0 %*% solve(t(mod0) %*% mod0) %*% t(mod0))
  resid0 <- eigenMatMult(dat, (Id - eigenMatMult(mod0, solve(t(mod0) %*% mod0) %*% t(mod0))))
  rss0 <- rowSums(resid0 * resid0)
  rm(resid0)
  fstats <- ((rss0 - rss1)/(df1 - df0))/(rss1/(n - df1))
  p <- 1 - pf(fstats, df1 = (df1 - df0), df2 = (n - df1))
  return(p)
}
