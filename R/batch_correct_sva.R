#' Title Estimates batch variables using SVA and data adjustment
#'
#' @param sce Single-cell experiment object on the SEACells resolution
#' @param path Output directory
#'
#' @return Corrected expression profile
#' @export
#'
batch_correct_sva <- function(sce, path) {
  genes <- rownames(sce)
  hvgs <- rowData(sce)$hvgs
  n_hvgs <- sum(hvgs)

  lghvg.expr <- logcounts(sce)[hvgs, ]
  op.dir <- sprintf("%s/BatchCorrected", path)

  if (!dir.exists(op.dir)) {
    dir.create(op.dir)
  }
  op.dir1 <- sprintf("%s/SVA-2Step", op.dir)
  if (!dir.exists(op.dir1)) {
    dir.create(op.dir1)
  }

  mod <- model.matrix(~ as.factor(sce$celltype))
  mod0 <- cbind(mod[, 1])

  n_sv <- bamsva_num_sv(lghvg.expr, mod)
  print(sprintf("#Surrogate Variables: %d", n_sv))


  svobj <- my_sva(lghvg.expr, mod, mod0, n_sv)
  sva_adj_data <- adjust_data(lghvg.expr, svobj$sv, sce$celltype)
  corr.sce <- SingleCellExperiment(list(logcounts = sva_adj_data),
                                   colData = DataFrame(celltype = sce$celltype, cellid = sce$cellid, sv = svobj$sv),
                                   rowData = DataFrame(genes = genes[hvgs])
  )
  print(corr.sce)

  return(corr.sce)
}
