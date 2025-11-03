#' Title Remove Zero row entries from SEACells SCE object
#'
#' @param sce SCE object for the learned metacells
#'
#' @return sce SCE object with zero rows, if any, removed
#' @export
removeZeroRowsSEACells <- function(sce) {
  rsum <- rowSums(logcounts(sce))
  nz_row <- rsum >= summary(rsum)[2]
  sce <- sce[nz_row, ]

  return(sce)
}

#' Title Eliminate the Celltypes that have a low frequency of occurrence
#'
#' @param sce SCE object
#' @export
eliminateLowFreqCells <- function(sce) {
  cell.freq <- table(sce$cell.type)
  uniq.ctype <- rownames(cell.freq)

  lowfreq.discard <- matrix(FALSE, nrow = length(sce$cell.type), ncol = 1)
  if (sum(cell.freq <= 20) > 0) {
    lowfreq.ctype <- uniq.ctype[which(cell.freq <= 20)] # Return names of celltype that having less than 15 occurrences
    print(sprintf("Celltypes having low frequency of occurrence: %s", lowfreq.ctype))

    if (length(lowfreq.ctype) > 0) {
      for (i in 1:length(lowfreq.ctype)) {
        indx <- which(sce$cell.type == lowfreq.ctype[i])
        lowfreq.discard[indx] <- TRUE
      }
    }
    print(sprintf("Discarding %d Cells", sum(lowfreq.discard)))
  }
  sce$lowfreqdiscard <- lowfreq.discard

  return(sce)
}

#' Title Eliminate the genes whose exhibit limited to low expression profiles
#'
#' @param sce Single Cell Experiment object for the data under consideration
#'
removeZeroRows <- function(sce) {
  thres <- round(0.01 * dim(counts(sce))[2])
  print(thres)
  nz_row <- (rowSums(counts(sce) > 0) >= thres)
  print(sprintf("Removing %d rows", sum(!nz_row)))
  sce <- sce[nz_row, ]

  return(sce)
}


#' Title Normalize cell counts
#'
#' @param max_count The maximum count that is expected
#' @param expr Expression Profiles

normalize_cell_counts <- function(expr, max_count) {
  ncells <- dim(expr)[2]
  ngenes <- dim(expr)[1]

  expr1 <- sweep(expr, 2, colSums(expr), `/`) * max_count

  return(expr1)
}


#' Title Adjust data for batch effects using a linear approach
#'
#' @param counts Logcount matrix
#' @param sv The surrogate variables for which the data is adjusted
#' @param group Vector / factor for condition of interest
#'
#' @return adjusted_data A probe x sample count matrix, adjusted for batch effects.

adjust_data <- function(counts, sv, group) {
  mod1 <- model.matrix(~ as.factor(group))
  mod2 <- cbind(mod1, sv)
  Hat <- solve(t(mod2) %*% mod2) %*% t(mod2)
  beta <- (Hat %*% t(counts))
  adjusted_data <- counts - t(as.matrix(mod2[, -c(1:ncol(mod1))]) %*% beta[-c(1:ncol(mod1)), ])

  return(adjusted_data)
}
